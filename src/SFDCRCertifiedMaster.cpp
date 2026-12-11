#include "SFDCRBRelaxationSolver.h"
#include <algorithm>
#include <cmath>
#include <queue>

namespace SMSpp_di_unipi_it {

SFDCRBRelaxationSolver::MasterResult SFDCRBRelaxationSolver::run_certified_master(
 int ceiling,int & budget,int & rounds)
{
 using Clock=std::chrono::steady_clock;
 const auto started=Clock::now();
 const auto model_revision=f_certificate_model_revision;
 auto & Q=v_bound_intervals;
 const bool adaptive=f_reopt_strategy==2;
 auto cmp=[](const BoundInterval & a,const BoundInterval & b) {
  return a.lb==b.lb?a.a>b.a:a.lb>b.lb;
 };
 bool heap_dirty=true,root_dirty=false;
 auto heap=[&]() {
  if(!adaptive || heap_dirty)std::make_heap(Q.begin(),Q.end(),cmp);
  else if(root_dirty) {
   std::size_t u=0;
   while(2*u+1<Q.size()) {
    std::size_t v=2*u+1;if(v+1<Q.size() && cmp(Q[v],Q[v+1]))++v;
    if(!cmp(Q[u],Q[v]))break;
    std::swap(Q[u],Q[v]);u=v;
   }
   ++f_profile.heap_updates;
  }
  heap_dirty=root_dirty=false;
 };
 begin_point_master();f_bound_only=false;invalidate_solution_cache();
 const auto blk=static_cast<SingleFlowDCRBlock *>(f_Block);
 const double mtu=blk->get_MTU();
 const double lo=std::max({f_flow.rate,f_flow.burst/f_flow.deadline,mtu/f_flow.deadline});
 double hi=lo;for(const auto & e:v_links)hi=std::max(hi,e.capacity);
 // Widest-path capacity is an exact connectivity upper endpoint for r_min.
 // It uses comparisons/minima only: no numerical rounding can remove a path.
 if(adaptive) {
  std::vector<std::vector<int>> out(v_nodes.size());
  for(std::size_t a=0;a<v_links.size();++a)out[v_links[a].startnode].push_back(int(a));
  std::vector<double> width(v_nodes.size(),0);
  std::priority_queue<std::pair<double,int>> work;
  width[f_flow.sourcenode]=Inf<double>();work.emplace(Inf<double>(),f_flow.sourcenode);
  while(!work.empty()) {
   checkDeadline();const auto [w,u]=work.top();work.pop();if(w!=width[u])continue;
   if(u==f_flow.sinknode)break;
   for(int a:out[u]) {const auto & e=v_links[a];const double next=std::min(w,e.capacity);
    if(next>width[e.endnode]) {width[e.endnode]=next;work.emplace(next,e.endnode);}}
  }
  hi=width[f_flow.sinknode];
  if(hi<lo) {f_infeasible=true;return {kInfeasible,"master_capacity_domain_empty"};}
  // Restrict inherited pieces, preserving every lower certificate. Parent
  // samples remain invalid after restrictions; exact undo owns its snapshot.
  for(auto & piece:Q)if(piece.b>hi) {
   piece.b=hi;piece.arg=std::clamp(piece.arg,piece.a,std::max(piece.a,hi));
   if(piece.sample && piece.sample->rmin>hi)piece.sample.reset();
  }
  Q.erase(std::remove_if(Q.begin(),Q.end(),[&](const auto & p){return p.a>hi;}),Q.end());
 }
 std::shared_ptr<const BenBound::BranchPaths> best_dual;
 auto remember_dual=[&](const auto & sample) {
  if(sample && std::isfinite(sample->dual_upper) &&
     (!best_dual || sample->dual_upper<best_dual->dual_upper))best_dual=sample;
 };
 if(adaptive)for(const auto & piece:Q)remember_dual(piece.sample);
 std::vector<std::vector<int>> polished;
 auto polish_path=[&](const std::vector<int> & path) {
  if(!path_is_valid(path) || std::find(polished.begin(),polished.end(),path)!=polished.end())return;
  polished.push_back(path);
  std::vector<bool> routing(v_links.size());for(int a:path)routing[a]=true;
  if(f_terminal && std::isfinite(f_terminal_cost)) {
   bool same=true;for(std::size_t a=0;a<routing.size();++a)
    if(routing[a]!=(f_terminal_x[a]>0)) {same=false;break;}
   if(same)return;
  }
  const bool had=f_terminal;const double cost=f_terminal_cost;
  auto x=f_terminal_x,r=f_terminal_r;
  struct RestoreBound {
   double & bound;bool & infeasible;double old;bool old_infeasible;
   ~RestoreBound(){bound=old;infeasible=old_infeasible;}
  } restore{f_cert,f_infeasible,f_cert,f_infeasible};
  f_cert=-SMSpp_di_unipi_it::Inf<double>();f_infeasible=false;
  auto retain_best=[&]() {
   if(!std::isfinite(f_terminal_cost))f_terminal=false;
   if(had && std::isfinite(cost) && (!f_terminal || cost<f_terminal_cost)) {
    f_terminal=true;f_terminal_cost=cost;f_terminal_x=std::move(x);f_terminal_r=std::move(r);
   }
   invalidate_solution_cache();
  };
  try {solve_fixed_routing(routing);}
  catch(...) {retain_best();throw;}
  retain_best();
 };
 auto target=[&]() {
  double result=f_UpCutOff;const double ub=get_ub();
  if(std::isfinite(ub))result=std::min(result,ub-std::max(f_AbsAcc,f_RelAcc*std::max(1.0,std::abs(ub))));
  return result;
 };
 auto envelope=[&](BoundInterval & piece) {
  double arg=piece.a+(piece.b-piece.a)/2;
  const double bound=DCRAffineMaster::minimum(piece.cuts,piece.a,piece.b,&arg);
  piece.lb=std::max(piece.lb,bound);piece.arg=arg;
  if(&piece==&Q.front())root_dirty=true;else heap_dirty=true;
 };
 auto publish=[&]() {
  heap();f_cert=std::max(f_cert,Q.front().lb);
  f_za=Q.front().a;f_zstar=Q.front().arg;
  publish_point_master(internal_bound(f_cert),f_zstar);
 };
 auto add_cut=[&](BoundInterval & piece,double z,double multiplier) {
  if(BenBound::getNumGeneratedCuts()>=budget)return false;
  auto cut=DCRAffineMaster::build(piece.a,piece.b,z,multiplier,f_flow,mtu,
                                 v_links,v_nodes,getDeadline(),original_bound(0));
  if(!cut)return false;
  for(auto p=piece.cuts;p;p=p->parent) {
   const auto & c=p->cut;
   if(c.lo==cut->lo && c.hi==cut->hi && c.anchor==cut->anchor &&
      c.value==cut->value && c.slope==cut->slope)return false;
  }
  piece.cuts=DCRAffineMaster::append(piece.cuts,*cut);
  ++f_profile.affine_cuts;count_certified_cut();envelope(piece);return true;
 };
 auto probe=[&](BoundInterval & piece,double candidate) {
  if(piece.sample && piece.sample->rmin==candidate) {
   ++f_profile.reused_samples;restore_point_sample(*piece.sample);
  } else {
   checkDeadline();evaluate_branch_candidate(candidate,internal_bound(f_cert));
   invalidate_solution_cache();++f_profile.probes;++f_profile.master_steps;
   if(BenBound::getStat()==BenBound::Uncertified)return false;
   piece.sample=std::make_shared<const BenBound::BranchPaths>(branch_result());
  }
  if(adaptive)remember_dual(piece.sample);
  const auto & pair=*piece.sample;
  if(pair.available) {polish_path(pair.plus);polish_path(pair.minus);}
  else polish_solution();
  add_cut(piece,candidate,pair.multiplier);
  return true;
 };
 int round_before=BenBound::getNumGeneratedCuts();
 auto log_round=[&]() {
  if(f_log)*f_log<<"[cut_round] run="<<f_compute_id<<" round="<<rounds
   <<" budget="<<budget<<" cuts_added="<<BenBound::getNumGeneratedCuts()-round_before
   <<" cuts_total="<<BenBound::getNumGeneratedCuts()<<" completed=1"<<std::endl;
  round_before=BenBound::getNumGeneratedCuts();
 };
 auto done=[&](int status,const char * reason) {
  if(f_model_revision.load(std::memory_order_relaxed)!=model_revision) {
   status=kLowPrecision;reason="model_changed_during_master";
   f_infeasible=false;f_instance_fresh=false;
  }
  // A probe cut can certify every leaf after the last check of the loop.
  if((status==kOK || status==kStopIter) && !Q.empty() &&
     Q.front().lb==SMSpp_di_unipi_it::Inf<double>()) {
   status=kInfeasible;reason="master_infeasible";f_infeasible=true;
  }
  if(adaptive && best_dual)for(auto & piece:Q)
   if(piece.a<=best_dual->rmin && best_dual->rmin<=piece.b) {piece.sample=best_dual;break;}
  if(adaptive)for(auto & piece:Q)if(piece.lb>=target() && std::isfinite(target())) {
   piece.fathomed=true;piece.fathomed_cutoff=target();
  }
  log_round();return MasterResult{status,reason};
 };
 if(Q.empty())Q.push_back(certify_interval(lo,hi,{},BenBound::getNumGeneratedCuts()<budget));
 publish();
 const double initial_target=target();
 for(auto & piece:Q)if(piece.fathomed) {
  if(piece.lb>=initial_target)++f_profile.retained_fathomed;
  else {piece.fathomed=false;++f_profile.reactivated;}
 }
 // Heuristics use only real paths and the original convex rate problem.
 // Their path-specific lower bounds are restored away by polish_path.
 if(Q.front().lb<target() && !std::isfinite(get_ub())) {
  if(Q.front().route)polish_path(*Q.front().route);
  if(!std::isfinite(get_ub())) {
   if(const auto candidate=feasible_master_rate(lo,hi)) {
    auto it=std::find_if(Q.begin(),Q.end(),[&](const auto & p){return p.a<=*candidate && *candidate<=p.b;});
    if(it!=Q.end() && !probe(*it,*candidate))return done(kLowPrecision,"uncertified_point_oracle");
   }
  }
 }
 double previous_bound=f_cert;int stalled=0;
 double flagged_target=Inf<double>();
 const DCRDeadline * parent_deadline=getDeadline();
 const double elapsed=std::chrono::duration<double>(Clock::now()-started).count();
 DCRDeadline tranche(f_refine_time>0?std::max(0.0,f_refine_time-elapsed):Inf<double>(),parent_deadline);
 struct RestoreDeadline {
  BenBound & master;DCRLagrangianSolver & interval;const DCRDeadline * previous;
  ~RestoreDeadline(){master.setDeadline(previous);interval.setDeadline(previous);}
 } restore_deadline{*this,f_interval_solver,parent_deadline};
 if(f_refine_time>0)setDeadline(&tranche);
 try {
 for(unsigned iteration=0;iteration<4096;++iteration) {
  checkDeadline();publish();const double cutoff=target();
  const double current_ub=get_ub();
  if(std::isfinite(current_ub) && f_cert>current_ub+
     std::max(f_AbsAcc,f_RelAcc*std::max(1.0,std::abs(current_ub))))
   return done(kError,"contradictory_bounds");
  if(!adaptive || cutoff!=flagged_target)for(auto & piece:Q) {
   if(piece.fathomed && piece.lb<cutoff) {piece.fathomed=false;++f_profile.reactivated;}
   if(piece.lb>=cutoff && (std::isfinite(cutoff) || piece.lb==SMSpp_di_unipi_it::Inf<double>())) {
    piece.fathomed=true;piece.fathomed_cutoff=cutoff;
   }
  }
  flagged_target=cutoff;
  if(Q.front().lb>=cutoff && std::isfinite(cutoff))Q.front().fathomed=true;
  if(Q.front().lb==SMSpp_di_unipi_it::Inf<double>()) {f_infeasible=true;return done(kInfeasible,"master_infeasible");}
  if(std::isfinite(f_UpCutOff) && f_cert>=f_UpCutOff)return done(kCutOff,"master_cutoff");
  if(std::isfinite(cutoff) && f_cert>=cutoff)return done(kOK,"master_gap_closed");
  auto & piece=Q.front();
  if(piece.stale) {
   auto refreshed=certify_interval(piece.a,piece.b,piece.cuts,BenBound::getNumGeneratedCuts()<budget);
   refreshed.lb=std::max(refreshed.lb,piece.lb);
   piece=std::move(refreshed);root_dirty=true;++f_profile.interval_refreshes;
   if(piece.route)polish_path(*piece.route);
   continue;
  }
  const double candidate=std::clamp(piece.arg,piece.a,piece.b);
  const double probed_a=piece.a,probed_b=piece.b;
  const int cuts_before=BenBound::getNumGeneratedCuts();
  if(!probe(piece,candidate))return done(kLowPrecision,"uncertified_point_oracle");
  const auto sample=piece.sample;
  publish();
  const double ub=get_ub();
  const double scale=std::isfinite(ub)?std::abs(ub):(std::isfinite(f_cert)?std::abs(f_cert):1.0);
  const double tol=std::max(f_AbsAcc,f_RelAcc*std::max(1.0,scale));
  if(std::isfinite(target()) && f_cert>=target())continue;
  bool pair_ready=false;
  if(sample && sample->available && sample->plus!=sample->minus) {
   v_branch_plus=sample->plus;v_branch_minus=sample->minus;
   pair_ready=has_usable_path_pair();
  }
  if(adaptive && best_dual && best_dual->available &&
     original_bound(best_dual->dual_upper)-f_cert<=tol) {
   if(select_branch_pair(*best_dual)) {restore_point_sample(*best_dual);return done(kOK,"master_dual_gap_closed");}
  }
  const bool dual_gap_closed=sample && std::isfinite(f_cert) &&
                            original_bound(sample->dual_upper)-f_cert<=tol;
  const bool at_minimum=sample && std::abs(sample->rmin-Q.front().arg)<=
   64*std::numeric_limits<double>::epsilon()*std::max(1.0,std::abs(Q.front().arg));
  if(pair_ready && (dual_gap_closed || (BenBound::getNumGeneratedCuts()>=budget && at_minimum))) {
   restore_point_sample(*sample);return done(kOK,"master_gap_open");
  }
  // A new cut may have moved the minimum to another piece. At a cut
  // limit, query that minimum once before deciding whether a pair exists.
  if(pair_ready && BenBound::getNumGeneratedCuts()>=budget && !at_minimum)continue;
  if(BenBound::getNumGeneratedCuts()>=budget && budget<ceiling) {
   log_round();const int previous=budget;
   budget=budget>ceiling/2?ceiling:std::min(ceiling,2*budget);
   ++rounds;BenBound::setMaxCuts(budget);
   if(f_log)*f_log<<"[adaptive_cuts] run="<<f_compute_id<<" from="<<previous
    <<" to="<<budget<<" cuts="<<BenBound::getNumGeneratedCuts()<<" ceiling="<<ceiling
    <<" reason=missing_path_pair"<<std::endl;
   continue;
  }
  if(!adaptive) {
   if(f_cert>previous_bound+1e-12*std::max(1.0,std::abs(previous_bound)))stalled=0;
   previous_bound=f_cert;
  }
  const bool time_left=f_refine_time==0 ||
   std::chrono::duration<double>(Clock::now()-started).count()<f_refine_time;
  if(!time_left || (f_refine_stall>0 && stalled>=f_refine_stall))break;
  // A new point cut can move the minimizer without splitting Q. Otherwise
  // bisect the weakest interval, replacing it only after BOTH bounds exist.
  if(BenBound::getNumGeneratedCuts()>cuts_before &&
     (Q.front().a!=probed_a || Q.front().b!=probed_b || Q.front().arg!=candidate))continue;
  if(f_node_refine_splits>=f_refine_splits)break;
  const auto top=Q.front();double mid=top.a+(top.b-top.a)/2;
  if(adaptive) {
   const double margin=(top.b-top.a)*.1;
   if(candidate>top.a+margin && candidate<top.b-margin)mid=candidate;
   // Capacity discontinuities are exact useful boundaries. Keep balanced
   // pieces so an endpoint sequence cannot stall the partition.
   const double preferred=mid;double nearest=Inf<double>();
   for(const auto & e:v_links)if(e.capacity>top.a+margin && e.capacity<top.b-margin &&
      std::abs(e.capacity-preferred)<nearest) {nearest=std::abs(e.capacity-preferred);mid=e.capacity;}
  }
  if(!(mid>top.a && mid<top.b))break;
  auto left=certify_interval(top.a,mid,top.cuts,BenBound::getNumGeneratedCuts()<budget);
  auto right=certify_interval(mid,top.b,top.cuts,BenBound::getNumGeneratedCuts()<budget);
  if(left.lb==-SMSpp_di_unipi_it::Inf<double>() || right.lb==-SMSpp_di_unipi_it::Inf<double>() || std::isnan(left.lb) || std::isnan(right.lb))break;
  left.lb=std::max(left.lb,top.lb);right.lb=std::max(right.lb,top.lb);
  if(top.sample) {
   const double z=top.sample->rmin;
   if(z<=mid)left.sample=top.sample;
   if(z>=mid)right.sample=top.sample;
  }
  Q.reserve(Q.size()+1);std::pop_heap(Q.begin(),Q.end(),cmp);Q.pop_back();
  Q.push_back(std::move(left));std::push_heap(Q.begin(),Q.end(),cmp);
  Q.push_back(std::move(right));std::push_heap(Q.begin(),Q.end(),cmp);
  ++f_node_refine_splits;++f_profile.refine_splits;
  const double progress=adaptive?tol:1e-12*std::max(1.0,std::abs(previous_bound));
  if(Q.front().lb>previous_bound+progress) {stalled=0;previous_bound=Q.front().lb;}
  else {++stalled;if(!adaptive)previous_bound=Q.front().lb;}
  if(Q.front().route)polish_path(*Q.front().route);
 }
 } catch(const DCRDeadline::Expired &) {
  // A local tranche ending cannot invalidate completed cuts or discard
  // either half of a covering interval. The node deadline still propagates.
  if(parent_deadline)parent_deadline->check();
  if(f_log)*f_log<<"[master_tranche_end] run="<<f_compute_id<<" leaves="<<Q.size()
                <<" cuts="<<BenBound::getNumGeneratedCuts()<<std::endl;
 }
 publish();
 if(std::isfinite(f_UpCutOff) && f_cert>=f_UpCutOff)return done(kCutOff,"master_cutoff");
 if(std::isfinite(target()) && f_cert>=target())return done(kOK,"master_gap_closed");
 // Effort limits never certify optimality. The same two outgoing-arc
 // closures cover every simple path when a dual pair is not available.
 v_branch_plus=v_graph_plus;v_branch_minus=v_graph_minus;f_topological_pair=true;
 if(!has_usable_path_pair())return done(kStopIter,"unresolved_without_closing_disjunction");
 return done(kOK,"master_topological_pair");
}
}
