#include "DCRLagrangianSolver.h"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace {
struct Plane {
 double a,b,origin;
 DCRLagrangianSolver::CachedPath path;
};
struct Model {
 bool bounded=false;
 double point=0,upper=0;
 int positive=-1,negative=-1;
};

// Maximize the LOWER envelope of fixed-path/fixed-rate majorants on
// lambda >= 0. Sorting slopes builds its active hull in O(k log k).
// Only this model's maximum is an upper bound; an arbitrary trial value
// of the envelope (e.g. at a safeguarded midpoint) is not one.
Model cache_model(const std::vector<Plane> & planes)
{
 if(planes.empty()) return {};
 std::vector<int> order(planes.size());std::iota(order.begin(),order.end(),0);
 std::sort(order.begin(),order.end(),[&](int i,int j) {
  return planes[i].b==planes[j].b?planes[i].a<planes[j].a:planes[i].b>planes[j].b;
 });
 std::vector<int> hull;std::vector<long double> begin;
 for(int i:order) {
  if(!hull.empty() && planes[hull.back()].b==planes[i].b) continue;
  long double crossing=-std::numeric_limits<long double>::infinity();
  while(!hull.empty()) {
   const auto & p=planes[hull.back()];
   crossing=(static_cast<long double>(planes[i].a)-p.a)/
            (static_cast<long double>(p.b)-planes[i].b);
   if(crossing>begin.back()) break;
   hull.pop_back();begin.pop_back();
  }
  if(hull.empty())crossing=-std::numeric_limits<long double>::infinity();
  hull.push_back(i);begin.push_back(crossing);
 }
 Model result;
 for(std::size_t k=0;k<hull.size();++k) {
  if(k+1<hull.size() && begin[k+1]<=0)continue;
  const auto & p=planes[hull[k]];
  if(p.b>0)continue;
  const long double point=std::max(0.0L,begin[k]);
  if(!std::isfinite(point) || point>std::numeric_limits<double>::max())return {};
  result.bounded=true;result.point=double(point);result.negative=hull[k];
  if(k>0 && planes[hull[k-1]].b>0)result.positive=hull[k-1];
  const long double value=static_cast<long double>(p.a)+point*p.b;
  long double scale=std::max({1.0L,std::abs(value),std::abs(static_cast<long double>(p.a)),
                             std::abs(point*p.b)});
  if(result.positive>=0)scale=std::max(scale,std::abs(static_cast<long double>(planes[result.positive].a)));
  result.upper=std::nextafter(double(value+64*std::numeric_limits<double>::epsilon()*
                                     (planes.size()+1)*scale),std::numeric_limits<double>::infinity());
  if(!std::isfinite(result.upper))return {};
  return result;
 }
 return result; // positive rightmost slope: no bounded model yet
}
}

void DCRLagrangianSolver::remember_trial(bool positive)
{
 const auto & path=positive?pPair:mPair;
 for(const auto & p:warmPts) {
  const auto & old=positive?p.p:p.m;
  if((positive?p.hasP:p.hasM) && old.arcs==path.arcs && old.rates==path.rates)return;
 }
 WarmPoint w;w.z=rmin;w.lambda=lambda;w.intermediate=true;
 if(positive) {w.hasP=true;w.p=path;}else {w.hasM=true;w.m=path;}
 const auto intermediate=std::count_if(warmPts.begin(),warmPts.end(),[](const auto & p){return p.intermediate;});
 if(intermediate>=maxWarmPts/4 || warmPts.size()>=maxWarmPts) {
  const auto oldest=std::find_if(warmPts.begin(),warmPts.end(),[](const auto & p){return p.intermediate && !p.tree;});
  if(oldest!=warmPts.end())warmPts.erase(oldest);
  else {
   const auto unprotected=std::find_if(warmPts.begin(),warmPts.end(),[](const auto & p){return !p.tree;});
   warmPts.erase(unprotected==warmPts.end()?warmPts.begin():unprotected);
  }
 }
 warmPts.push_back(std::move(w));++restart_stats.intermediate_cuts;
}

const DCRLagrangianSolver::WarmPoint * DCRLagrangianSolver::nearest_restart() const
{
 const WarmPoint * best=nullptr;double score=Inf<double>();
 for(const auto & point:warmPts) {
  if(!point.tree) continue;
  const double next=std::abs(point.z-rmin)/std::max(1.0,std::abs(rmin))+
                    std::abs(point.lambda-lambda)/std::max(1.0,std::abs(lambda));
  if(next<score) {score=next;best=&point;}
 }
 return best;
}

std::optional<double> DCRLagrangianSolver::feasibleRateCandidate(double lo,double hi) const
{
 if(!(lo>0) || !(hi>=lo) || !std::isfinite(hi) || Flow.burst<0)return {};
 std::vector<double> endpoints{lo,hi};
 for(int a=0;a<numLinks;++a) {
  const double cap=std::min(ModCaps[a],Links[a].capacity);
  if(cap>=lo && cap<=hi)endpoints.push_back(cap);
 }
 std::sort(endpoints.begin(),endpoints.end());
 endpoints.erase(std::unique(endpoints.begin(),endpoints.end()),endpoints.end());
 double start=lo;
 for(double end:endpoints) {
  checkDeadline();if(start>end)continue;
  std::vector<SPT::SPTLink> links;
  for(int a=0;a<numLinks;++a) {
   const auto & e=Links[a];const double cap=std::min(ModCaps[a],e.capacity);
   if(cap<start)continue;
   links.push_back({e.startnode,e.endnode,MTU/cap+MTU/e.speed+e.delay+Nodes[e.startnode].delay,0});
  }
  SPT delay;delay.setDeadline(getDeadline());
  delay.LoadProblem(numNodes,int(links.size()),links,Flow.sourcenode,Flow.sinknode);delay.Solve();
  if(delay.getStatus()==SPT::Error)return {};
  if(delay.getStatus()==SPT::OK) {
   long double fixed=0;for(int a:delay.getPath())fixed+=links[a].cost;
   const long double slack=static_cast<long double>(Flow.deadline)-fixed;
   if(slack>0 || (slack==0 && Flow.burst==0)) {
    const long double required=Flow.burst>0?static_cast<long double>(Flow.burst)/slack:start;
    const long double left=std::max(static_cast<long double>(start),required);
    if(left<=end) {
     // Between successive capacities the reduced graph is constant and
     // delay feasibility is burst/z + shortest_delay_at_capacity <= D.
     // Prefer the interior of its feasible part to avoid a singular
     // multiplier at the exact boundary. Capacity endpoints remain legal.
     const double candidate=std::clamp(double(left+(static_cast<long double>(end)-left)/2),start,end);
     return candidate;
    }
   }
  }
  start=std::nextafter(end,Inf<double>());
 }
 return {};
}

void DCRLagrangianSolver::solve_reoptimized()
{
 checkDeadline();if(solvedflag && inizialflag && lagstat==OK) return;
 ++restart_stats.solves;num_ite=0;labels_pending=false;
 branchP.clear();branchM.clear();hasPPair=hasMPair=false;
 HeurVal=Inf<double>();HeurRSOLS.assign(numLinks,0);RSOLS.assign(numLinks,0);
 solvedflag=0;inizialflag=0;lagstat=Error;
 setReducedGraph();lambda=0;setSPTcosts();
 spt.LoadProblem(numNodes,cardRedGraph,Linksp,Flow.sourcenode,Flow.sinknode);
 spt.setDeadline(getDeadline());
 bool have_positive=false,have_negative=false;
 bool evaluated_zero=false;unsigned confirmations=0;
 auto evaluate=[&](double value) {
  checkDeadline();lambda=value;setSPTcosts();spt.updCosts(Linksp);
  if(!solveSPT()) return false;
  const auto path=spt.getPath();long double alpha=0,beta=Flow.burst/rmin-Flow.deadline;
  for(int a:path) {
   const auto & link=RedGraLinks[a];const double rate=Linksp[a].rstar;
   alpha+=static_cast<long double>(link.cost)*rate+link.fixed;
   beta+=static_cast<long double>(MTU)/rate+static_cast<long double>(MTU)/link.speed+
         link.delay+Nodes[link.startnode].delay;
  }
  if(!std::isfinite(alpha) || !std::isfinite(beta)) {lagstat=Error;return false;}
  const double a=double(alpha),b=double(beta);
  optBeta=b;ObjVal=double(alpha+static_cast<long double>(lambda)*beta);
  UpdCut(a,b,lambda);capturePair(b>=0);
  remember_trial(b>=0);
  if(value==0)evaluated_zero=true;
  if(b>0) have_positive=true;
  else {
   have_negative=true;
   if(b==0) {mCut={0,a};mLambda=lambda;mPair=pPair;hasMPair=hasPPair;branchM=branchP;branchRatesM=branchRatesP;}
   keepFeasible(path,int(path.size()),a,b);
  }
  RSOLS.assign(numLinks,0);
  for(int j:path) RSOLS[RedGraPos[j]]=Linksp[j].rstar;
  numHops=int(path.size());++num_ite;labels_pending=true;
  return true;
 };
 getLimitVal();
 // Reprice and validate every fixed rate vector. Cached lines majorize
 // the current dual even when their generating multipliers are no longer
 // valid gradient brackets. Never use cached gradients as fresh ones.
 std::vector<Plane> planes;
 // Reprice the best surviving route at the CURRENT cheapest arc rates.
 // This supplies a fresh positive-slope majorant after an r_min change,
 // without an SPT at zero. Its fixed rates are valid; its value is not a
 // dual lower bound. If that route is already feasible, zero is a cheap
 // promising trial and is verified by an actual oracle before returning.
 const std::vector<int> * cheapest=nullptr;double cheapest_value=Inf<double>();
 for(const auto & path:sp_cutoff_routes) {
  double cost=0;for(int a:path)cost+=Linksp[a].cost;
  if(cost<cheapest_value) {cheapest=&path;cheapest_value=cost;}
 }
 if(cheapest) {
  Plane floor{0,Flow.burst/rmin-Flow.deadline,0,{}};
  long double alpha=0,beta=Flow.burst/rmin-Flow.deadline;
  for(int a:*cheapest) {
   const auto & e=RedGraLinks[a];const double rate=Linksp[a].rstar;
   floor.path.arcs.push_back(RedGraPos[a]);floor.path.rates.push_back(rate);
   alpha+=static_cast<long double>(e.cost)*rate+e.fixed;
   beta+=static_cast<long double>(MTU)/rate+static_cast<long double>(MTU)/e.speed+
         e.delay+Nodes[e.startnode].delay;
  }
  floor.a=double(alpha);floor.b=double(beta);planes.push_back(std::move(floor));
  ++restart_stats.floor_majorants;
  if(beta<=0) {
   if(!evaluate(0))return;
   if(optBeta<=0) {InterVal=ObjVal;lagstat=OK;solvedflag=inizialflag=1;recordWarm();return;}
  }
 }
 double parent_lambda=-1,scale_hint=-1,nearest=Inf<double>();
 for(const auto & point:warmPts) {
  if(point.tree && point.z==rmin)parent_lambda=point.lambda;
  if(point.lambda>0) {
   const double distance=std::abs(point.z-rmin);
   if(distance<nearest || (distance==nearest && !point.intermediate)) {
    nearest=distance;scale_hint=point.lambda;
   }
  }
  for(const auto * path:{&point.p,&point.m}) {
   double a,b;
   if(!evalPair(*path,a,b)) {++restart_stats.filtered;continue;}
   planes.push_back({a,b,point.lambda,*path});
   if(b<=0 && a<HeurVal) {
    HeurVal=a;HeurRSOLS.assign(numLinks,0);
    for(std::size_t k=0;k<path->arcs.size();++k)HeurRSOLS[path->arcs[k]]=path->rates[k];
   }
  }
 }
 if(!planes.empty()) {
  ++restart_stats.restarts;
  auto install=[&](const Plane & p,bool positive) {
   if(positive) {pCut={p.b,p.a};pLambda=p.origin;pPair=p.path;hasPPair=true;}
   else {mCut={p.b,p.a};mLambda=p.origin;mPair=p.path;hasMPair=true;}
   if(collectBranchPaths) {
    (positive?branchP:branchM)=p.path.arcs;
    (positive?branchRatesP:branchRatesM)=p.path.rates;
   }
  };
  const auto initial=cache_model(planes);
  if(initial.positive>=0)install(planes[initial.positive],true);
  if(initial.negative>=0)install(planes[initial.negative],false);
  // A missing sign is replaced by a REAL oracle call in that direction.
  // Cached generating multipliers never act as gradient brackets.
  if(!hasPPair)for(const auto & p:planes)if(p.b>=0) {install(p,true);break;}
  if(!hasMPair)for(const auto & p:planes)if(p.b<=0) {install(p,false);break;}
  double next=parent_lambda>0?parent_lambda:-1,previous=-1;
  double positive_at=-1,negative_at=Inf<double>();
  for(unsigned pass=0;pass<30;++pass) {
   ++restart_stats.cache_models;
   double maximizer=0;
   double model_upper=pass==0 && initial.bounded?initial.upper:Inf<double>();
   if(hasPPair && hasMPair && pCut.m>mCut.m) {
    const long double x=std::max(0.0L,(static_cast<long double>(mCut.q)-pCut.q)/
                                    (static_cast<long double>(pCut.m)-mCut.m));
    maximizer=double(x);
    const long double upper=std::min(static_cast<long double>(pCut.q)+x*pCut.m,
                                    static_cast<long double>(mCut.q)+x*mCut.m);
    const long double scale=std::max({1.0L,std::abs(upper),std::abs(static_cast<long double>(pCut.q)),
                                     std::abs(static_cast<long double>(mCut.q)),std::abs(x*pCut.m),std::abs(x*mCut.m)});
    const double enclosed=std::nextafter(double(upper+128*std::numeric_limits<double>::epsilon()*scale),Inf<double>());
    if(std::isfinite(enclosed))model_upper=std::min(model_upper,enclosed);
   } else if(hasMPair) {
    model_upper=std::min(model_upper,std::nextafter(mCut.q,Inf<double>()));
   } else maximizer=pass==0 && scale_hint>0?scale_hint:std::max(1.0,2*lambda);
   if(next<0)next=maximizer;
   if(next==previous || (positive_at>=0 && negative_at<Inf<double>() &&
                        (next<positive_at || next>negative_at))) {
    if(positive_at<0 || negative_at==Inf<double>())break;
    next=positive_at+(negative_at-positive_at)/2;
   }
   if(!std::isfinite(next) || next==previous)break;
   previous=next;
   if(!evaluate(next))return;
   if(pass==0) {if(optBeta>0)++restart_stats.up;else ++restart_stats.down;}
   if(optBeta>0)positive_at=std::max(positive_at,lambda);
   else negative_at=std::min(negative_at,lambda);
   if(optBeta>0 && ObjVal>LimitVal+128*std::numeric_limits<double>::epsilon()*
      (numNodes+numLinks+1)*std::max(1.0,std::abs(LimitVal))) {lagstat=Infeasible;return;}
   if(optBeta==0 || (lambda==0 && optBeta<0)) {
    InterVal=ObjVal;lagstat=OK;solvedflag=inizialflag=1;
    if(!evaluated_zero)++restart_stats.without_zero;
    recordWarm();return;
   }
   if(model_upper<Inf<double>() && (lambda>0 || optBeta<=0)) {
    InterVal=model_upper;
    if(InterVal-ObjVal<=eps*std::max(1.0,std::abs(InterVal))) {
     if(confirmations<dual_confirmations && positive_at>=0 && negative_at<Inf<double>() &&
        std::abs(optBeta)>eps*std::max(1.0,Flow.deadline) &&
        negative_at-positive_at>eps*std::max({1.0,std::abs(positive_at),std::abs(negative_at)})) {
      next=positive_at+(negative_at-positive_at)/2;
      ++confirmations;++restart_stats.dual_confirmations;continue;
     }
     lagstat=OK;solvedflag=inizialflag=1;
     if(!evaluated_zero)++restart_stats.without_zero;
     recordWarm();return;
    }
   }
   next=-1;
  }
  ++restart_stats.warm_fallbacks;
  have_positive=have_negative=false;hasPPair=hasMPair=false;
  branchP.clear();branchM.clear();
 }
 if(!evaluate(0)) return;
 if(optBeta<=0) {
  InterVal=ObjVal;solvedflag=inizialflag=1;lagstat=OK;recordWarm();return;
 }
 // Cached path/rate lines are MAJORANTS, never dual certificates. Recheck
 // every path against current closures/capacities/r_min and correct its
 // delay slope for the current flow (including interval-relaxed bursts).
 double hint=-1,best_upper=Inf<double>();
 for(const auto & point:warmPts) {
  if(hint<0 && point.lambda>0) hint=point.lambda;
  for(const auto * path:{&point.p,&point.m}) {
   double a,b;
   if(!evalPair(*path,a,b)) {++restart_stats.filtered;continue;}
   if(b<0) {
    const double trial=(a-pCut.q)/(pCut.m-b);
    if(trial>0 && std::isfinite(trial)) {
     const double upper=pCut.q+pCut.m*trial;
     if(upper<best_upper) {best_upper=upper;hint=trial;}
    }
   }
  }
 }
 // At unchanged r_min first evaluate the parent's actual multiplier.
 // This is the one place its exact SPT labels can be repaired, and the
 // freshly observed slope determines which side of that multiplier to use.
 const WarmPoint * same=nullptr;
 for(const auto & point:warmPts) if(point.z==rmin && point.lambda>0)
  if(!same || point.tree) same=&point;
 if(same) hint=same->lambda;
 if(hint>0 && std::isfinite(hint)) {
  ++restart_stats.restarts;
  if(!evaluate(hint)) return;
  if(optBeta>0) ++restart_stats.up;else ++restart_stats.down;
 }
 double trial=have_positive?std::max(1.0,2*pLambda):1.0;
 while(!have_negative) {
  if(!std::isfinite(trial)) {lagstat=Error;return;}
  if(!evaluate(trial)) return;
  if(ObjVal>LimitVal) {lagstat=Infeasible;return;}
  trial*=2;
 }
 if(optBeta!=0) {
  double previous=-1;unsigned stagnant=0;bool midpoint=false;
  for(unsigned iteration=0;iteration<4096;++iteration) {
   checkDeadline();
   const long double denominator=static_cast<long double>(pCut.m)-mCut.m;
   if(!(denominator>0)) {lagstat=Error;return;}
   const long double crossing=(static_cast<long double>(mCut.q)-pCut.q)/denominator;
   const double lo=std::min(pLambda,mLambda),hi=std::max(pLambda,mLambda);
   const long double maximizer=std::clamp(crossing,static_cast<long double>(lo),static_cast<long double>(hi));
   const long double upper=std::min(static_cast<long double>(pCut.q)+maximizer*pCut.m,
                                    static_cast<long double>(mCut.q)+maximizer*mCut.m);
   // A midpoint is only a trial point, not the maximum of the majorant.
   // Keep the true model upper bound when safeguarding the trial.
   InterVal=std::nextafter(double(upper),Inf<double>());
   double next=double(crossing);
   if(midpoint || !std::isfinite(next) || next<lo || next>hi || next==previous)
    next=lo+(hi-lo)/2;
   midpoint=false;
   if(next==previous) {
    if(++stagnant>2) {lagstat=Error;return;}
   } else stagnant=0;
   previous=next;
   if(!evaluate(std::max(0.0,next))) return;
   const double tolerance=eps*std::max(1.0,std::abs(InterVal));
   if(optBeta==0)break;
   if(InterVal-ObjVal<=tolerance) {
    if(confirmations<dual_confirmations && std::abs(optBeta)>eps*std::max(1.0,Flow.deadline) &&
       hi-lo>eps*std::max({1.0,std::abs(lo),std::abs(hi)})) {
     midpoint=true;++confirmations;++restart_stats.dual_confirmations;
    } else break;
   }
   if(iteration==4095) {lagstat=Error;return;}
  }
 }
 // The final bound is a REAL oracle evaluation. A cached two-cut model is
 // only an upper stopping bound for this one-dimensional concave dual.
 lagstat=OK;solvedflag=inizialflag=1;recordWarm();
}
