#include "SPT.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <queue>
#include <unordered_map>

// Build the ID translation once per immutable parent/current topology pair.
// A changed-cost solve only rechecks costs; it does not allocate hash maps.
bool SPT::prepare_repair_mapping()
{
 if(!warm_state || warm_state->nodes!=numNodes || warm_state->source!=s ||
    warm_state->sink!=t || (!arc_ids.empty() && arc_ids.size()!=Links.size()))return false;
 const auto & old=*warm_state;
 if(old.arc_ids.size()!=old.links.size())return false;
 if(mapped_state!=warm_state) {
  std::unordered_map<int,int> previous;
  for(std::size_t a=0;a<old.arc_ids.size();++a)
   if(!previous.emplace(old.arc_ids[a],int(a)).second)return false;
  current_of_old.assign(old.links.size(),-1);old_of_current.assign(numLinks,-1);
  for(int a=0;a<numLinks;++a) {
   const auto it=previous.find(arc_ids.empty()?a:arc_ids[a]);
   if(it==previous.end())return false;
   if(current_of_old[it->second]>=0)return false;
   current_of_old[it->second]=a;old_of_current[a]=it->second;
  }
  mapped_state=warm_state;mapping_checked=false;
 }
 if(!mapping_checked) {
  mapping_checked=true;mapping_valid=true;
  for(int a=0;a<numLinks;++a) {
   const auto & before=old.links[old_of_current[a]];const auto & now=Links[a];
   if(before.startnode!=now.startnode || before.endnode!=now.endnode || before.cost!=now.cost) {
    mapping_valid=false;break;
   }
  }
 }
 return mapping_valid;
}

bool SPT::repair_from(const State & old,bool reversed,TreeState & result,
                      std::vector<int> & path,std::size_t & affected,bool allow_cutoff)
{
 const auto & tree=reversed?old.backward:old.forward;
 if(old.arc_ids.size()!=old.links.size() || !tree.exact || tree.distance.size()!=std::size_t(numNodes) ||
    tree.predecessor.size()!=std::size_t(numNodes)) return false;
 if(warm_state.get()!=&old || !prepare_repair_mapping())return false;
 const int root=reversed?t:s,target=reversed?s:t;
 const double inf=Inf<double>();
 if(tree.children.size()!=std::size_t(numNodes))return false;
 const auto & children=tree.children;
 std::vector<unsigned char> bad(numNodes,0);
 std::queue<int> queue;
 for(int v=0;v<numNodes;++v) {
  const int a=tree.predecessor[v];
  if(a<0) continue;
  if(a>=int(old.links.size())) return false;
  const auto & e=old.links[a];
  if((reversed?e.startnode:e.endnode)!=v) return false;
  if(current_of_old[a]<0) {bad[v]=1;queue.push(v);}
 }
 while(!queue.empty()) {
  checkDeadline();const int u=queue.front();queue.pop();
  for(int v:children[u]) if(!bad[v]) {bad[v]=1;queue.push(v);}
 }
 affected=std::count(bad.begin(),bad.end(),1);
 result=tree;
 for(int v=0;v<numNodes;++v) {
  if(bad[v]) {result.distance[v]=inf;result.predecessor[v]=-1;}
  else if(result.predecessor[v]>=0)
   result.predecessor[v]=current_of_old[result.predecessor[v]];
 }
 auto recover=[&](std::vector<int> & recovered) {
  std::vector<unsigned char> seen(numNodes,0);recovered.clear();
  for(int v=target;v!=root;) {
   if(v<0 || v>=numNodes || seen[v])return false;
   seen[v]=1;const int a=result.predecessor[v];
   if(a<0 || a>=numLinks)return false;
   recovered.push_back(a);v=reversed?Links[a].endnode:Links[a].startnode;
  }
  if(!reversed)std::reverse(recovered.begin(),recovered.end());
  return true;
 };
 // If the target's old tree path survives it is still shortest. Labels
 // elsewhere may be stale; expose them only after a full lazy repair.
 if(allow_cutoff && !bad[target] && recover(path)) {
  result.exact=affected==0;
  if(!result.exact)++reopt_stats.partial_repairs;
  return true;
 }
 std::vector<int> incumbent;
 long double upper=std::numeric_limits<long double>::infinity();
 if(allow_cutoff) {
  auto candidate=cutoff_path.empty()?detour_path():cutoff_path;
  int vertex=s;std::vector<unsigned char> seen(numNodes,0);long double cost=0;
  for(int a:candidate) {
   if(a<0 || a>=numLinks || Links[a].startnode!=vertex || seen[vertex]) {candidate.clear();break;}
   seen[vertex]=1;cost+=Links[a].cost;vertex=Links[a].endnode;
  }
  if(!candidate.empty() && vertex==t && !seen[t] && std::isfinite(cost)) {
   incumbent=std::move(candidate);upper=cost;
  }
 }
 const auto & opposite=reversed?old.forward:old.backward;
 const bool guided=allow_cutoff && !incumbent.empty() && opposite.exact &&
                   opposite.distance.size()==std::size_t(numNodes);
 bool incomplete=false;
 const auto & out=reversed?adjIn:adjOut;
 using Item=std::pair<double,int>;
 std::priority_queue<Item,std::vector<Item>,std::greater<Item>> heap;
 std::vector<double> delta(numNodes,inf);
 std::vector<unsigned char> settled(numNodes,0);
 for(int v=0;v<numNodes;++v) if(!bad[v]) delta[v]=0;
 // Only arcs entering affected vertices can seed the repair.
 for(int v=0;v<numNodes;++v)if(bad[v])for(int a:(reversed?adjOut[v]:adjIn[v])) {
  const auto & e=Links[a];const int u=reversed?e.endnode:e.startnode;
  if(bad[u] || tree.distance[u]==inf)continue;
  if(tree.distance[v]==inf)return false;
  const double reduced=(tree.distance[u]+e.cost)-tree.distance[v];
  if(!std::isfinite(reduced) || reduced<0)return false;
  if(reduced<delta[v]) {delta[v]=reduced;result.predecessor[v]=a;heap.emplace(reduced,v);}
 }
 while(!heap.empty()) {
  checkDeadline();const auto [value,u]=heap.top();heap.pop();
  if(settled[u] || value!=delta[u]) continue;
  settled[u]=1;
  if(allow_cutoff && u==target) {
   if(!recover(path))return false;
   long double value=0;for(int a:path)value+=Links[a].cost;
   if(!incumbent.empty() && upper<value)path=incumbent;
   // Settling target solves s--t, but not every affected vertex.
   result.exact=false;++reopt_stats.partial_repairs;return true;
  }
  if(guided && opposite.distance[u]!=inf) {
   const long double bound=static_cast<long double>(tree.distance[u])+value+opposite.distance[u];
   const long double scale=std::max({1.0L,std::abs(upper),std::abs(static_cast<long double>(tree.distance[u])),
                                    std::abs(static_cast<long double>(value)),std::abs(static_cast<long double>(opposite.distance[u]))});
   const long double reserve=128*std::numeric_limits<double>::epsilon()*(numNodes+numLinks+1)*scale;
   if(bound-reserve>=upper) {incomplete=true;++reopt_stats.repair_pruned;continue;}
  }
  for(int a:out[u]) {
   const auto & e=Links[a];const int v=reversed?e.startnode:e.endnode;
   if(!bad[v] || settled[v]) continue;
   const double reduced=(tree.distance[u]+e.cost)-tree.distance[v];
   if(!std::isfinite(reduced) || reduced<0) return false;
   const double candidate=value+reduced;
   if(candidate<delta[v]) {
    delta[v]=candidate;result.predecessor[v]=a;heap.emplace(candidate,v);
   }
  }
 }
 if(incomplete && !incumbent.empty()) {
  path=std::move(incumbent);result.exact=false;++reopt_stats.partial_repairs;return true;
 }
 for(int v=0;v<numNodes;++v) if(bad[v] && delta[v]!=inf)
  result.distance[v]=tree.distance[v]+delta[v];
 if(result.distance[root]!=0 || result.distance[target]==inf) return false;
 // Outside the affected set the old exact inequalities are unchanged.
 // Check only arcs incident to changed labels before exposing a full tree.
 for(int x=0;x<numNodes;++x)if(bad[x])for(const auto * list:{&adjOut[x],&adjIn[x]})for(int a:*list) {
  const auto & e=Links[a];const int u=reversed?e.endnode:e.startnode,v=reversed?e.startnode:e.endnode;
  if(result.distance[u]!=inf && result.distance[u]+e.cost<result.distance[v])return false;
 }
 std::vector<unsigned char> seen(numNodes,0);path.clear();
 for(int v=target;v!=root;) {
  if(v<0 || v>=numNodes || seen[v]) return false;
  seen[v]=1;const int a=result.predecessor[v];
  if(a<0 || a>=numLinks) return false;
  path.push_back(a);v=reversed?Links[a].endnode:Links[a].startnode;
 }
 if(!reversed) std::reverse(path.begin(),path.end());
 result.exact=true;return true;
}

bool SPT::try_repair()
{
 if(!warm_state || warm_state->nodes!=numNodes || warm_state->source!=s ||
    warm_state->sink!=t || (!arc_ids.empty() && arc_ids.size()!=Links.size())) return false;
 const auto & state=*warm_state;
 if(!prepare_repair_mapping())return false;
 // Count affected tree vertices cheaply; repair the smaller orientation.
 auto count=[&](const TreeState & tree,bool reverse) {
  if(!tree.exact || tree.predecessor.size()!=std::size_t(numNodes) ||
     tree.distance.size()!=std::size_t(numNodes) || state.arc_ids.size()!=state.links.size())
   return std::size_t(-1);
  if(tree.children.size()!=std::size_t(numNodes))return std::size_t(-1);
  const auto & children=tree.children;
  std::vector<unsigned char> bad(numNodes,0);std::queue<int> q;
  for(int v=0;v<numNodes;++v) {
   const int a=tree.predecessor[v];if(a<0) continue;
   if(a>=int(state.links.size())) return std::size_t(-1);
   if(current_of_old[a]<0) {bad[v]=1;q.push(v);}
  }
  while(!q.empty()) {const int u=q.front();q.pop();for(int v:children[u])
   if(!bad[v]) {bad[v]=1;q.push(v);}}
  return std::size_t(std::count(bad.begin(),bad.end(),1));
 };
 const bool reverse=count(state.backward,true)<count(state.forward,false);
 TreeState tree;std::vector<int> path;std::size_t affected=0;
 if(!repair_from(state,reverse,tree,path,affected,true)) {++reopt_stats.rejected;return false;}
 Sol=std::move(path);nhops=int(Sol.size());stat=OK;
 if(reverse) {backward_tree=std::move(tree);++reopt_stats.backward_repairs;}
 else {DualSol=std::move(tree.distance);predecessor_arc=std::move(tree.predecessor);
       forward_exact=tree.exact;++reopt_stats.forward_repairs;}
 reopt_stats.affected_nodes+=affected;return true;
}

void SPT::ensure_forward_labels()
{
 if(stat!=OK || forward_exact) return;
 TreeState tree;std::vector<int> path;std::size_t affected=0;
 if(warm_state && repair_from(*warm_state,false,tree,path,affected)) {
  DualSol=std::move(tree.distance);predecessor_arc=std::move(tree.predecessor);
  forward_exact=true;return;
 }
 // Public getLabel() promises ALL forward distances, including vertices
 // not needed by a reverse repair. Compute them lazily without changing
 // the path/rate witness already consumed by the caller.
 SPT cold;cold.setDeadline(getDeadline());cold.LoadProblem(numNodes,numLinks,Links,s,t);cold.Solve();
 ++reopt_stats.tree_builds;
 if(cold.stat!=OK) {stat=cold.stat;return;}
 DualSol=std::move(cold.DualSol);predecessor_arc=std::move(cold.predecessor_arc);forward_exact=true;
}

std::shared_ptr<const SPT::State> SPT::getState(bool backward)
{
 if(stat!=OK) return {};
 auto state=std::make_shared<State>();state->nodes=numNodes;state->source=s;state->sink=t;
 state->links=Links;state->arc_ids=arc_ids;
 if(state->arc_ids.empty()) {state->arc_ids.resize(numLinks);std::iota(state->arc_ids.begin(),state->arc_ids.end(),0);}
 if(forward_exact) state->forward={DualSol,predecessor_arc,true};
 if(backward && !backward_tree.exact) {
  auto links=Links;for(auto & e:links) std::swap(e.startnode,e.endnode);
  SPT cold;cold.setDeadline(getDeadline());cold.LoadProblem(numNodes,numLinks,links,t,s);cold.Solve();
  ++reopt_stats.tree_builds;
  if(cold.stat==OK) backward_tree={std::move(cold.DualSol),std::move(cold.predecessor_arc),true};
 }
 state->backward=backward_tree;
 for(bool reverse:{false,true}) {
  auto & tree=reverse?state->backward:state->forward;
  if(!tree.exact)continue;
  tree.children.assign(numNodes,{});
  for(int v=0;v<numNodes;++v)if(tree.predecessor[v]>=0) {
   const auto & e=Links[tree.predecessor[v]];
   tree.children[reverse?e.endnode:e.startnode].push_back(v);
  }
 }
 return state;
}

double SPT::getDistance() const
{
 if(stat!=OK) return Inf<double>();
 double value=0;for(int a:Sol) value+=Links[a].cost;return value;
}

bool SPT::try_cutoff()
{
 if(cutoff_path.empty()) cutoff_path=detour_path();
 if(cutoff_path.empty()) return false;
 double upper=0;int vertex=s;std::vector<unsigned char> seen(numNodes,0);
 for(int a:cutoff_path) {
  if(a<0 || a>=numLinks || Links[a].startnode!=vertex || seen[vertex]) return false;
  seen[vertex]=1;upper+=Links[a].cost;vertex=Links[a].endnode;
 }
 if(vertex!=t || seen[t] || !std::isfinite(upper)) return false;
 for(const auto & e:Links) if(e.cost<0) return false;
 if(bidirectional)return try_bidirectional();
 const double inf=Inf<double>();std::vector<double> h(numNodes,0);
 // Old backward distances can bound new costs after a multiplier change
 // only when the graph gained no arcs. Scaling by the minimum cost ratio
 // preserves every arc inequality; no unchanged-cost assumption is made.
 if(warm_state && warm_state->backward.exact && warm_state->nodes==numNodes &&
    warm_state->source==s && warm_state->sink==t &&
    warm_state->arc_ids.size()==warm_state->links.size() &&
    warm_state->backward.distance.size()==std::size_t(numNodes)) {
  std::unordered_map<int,int> old;
  for(std::size_t a=0;a<warm_state->arc_ids.size();++a) old[warm_state->arc_ids[a]]=int(a);
  bool compatible=true;double ratio=inf;
  for(int a=0;a<numLinks;++a) {
   auto it=old.find(arc_ids.empty()?a:arc_ids[a]);
   if(it==old.end()) {compatible=false;break;}
   const auto & e=warm_state->links[it->second];
   if(e.startnode!=Links[a].startnode || e.endnode!=Links[a].endnode || e.cost<0) {compatible=false;break;}
   if(e.cost>0) ratio=std::min(ratio,Links[a].cost/e.cost);
  }
  if(compatible && ratio>0 && ratio<inf) {
   ratio=std::max(0.0,ratio*(1-64*std::numeric_limits<double>::epsilon()));
   for(int v=0;v<numNodes;++v) {
    const double d=warm_state->backward.distance[v];
    h[v]=d==inf?inf:std::max(0.0,std::nextafter(ratio*d,-inf));
   }
  }
 }
 using Item=std::pair<double,int>;
 std::priority_queue<Item,std::vector<Item>,std::greater<Item>> heap;
 std::vector<double> distance(numNodes,inf);std::vector<int> pred(numNodes,-1);
 distance[s]=0;heap.emplace(h[s],s);auto best=cutoff_path;
 while(!heap.empty()) {
  checkDeadline();const auto [key,u]=heap.top();heap.pop();
  if(key!=distance[u]+h[u]) continue;
  if(key>=upper) break;
  if(u==t) {
   std::vector<int> path;std::vector<unsigned char> visited(numNodes,0);
   for(int v=t;v!=s;) {
    if(v<0 || visited[v] || pred[v]<0) return false;
    visited[v]=1;path.push_back(pred[v]);v=Links[pred[v]].startnode;
   }
   best.assign(path.rbegin(),path.rend());upper=distance[t];break;
  }
  for(int a:adjOut[u]) {
   const auto & e=Links[a];const double candidate=distance[u]+e.cost;
   if(candidate<distance[e.endnode] && candidate+h[e.endnode]<upper) {
    distance[e.endnode]=candidate;pred[e.endnode]=a;
    heap.emplace(candidate+h[e.endnode],e.endnode);
   }
  }
 }
 Sol=std::move(best);nhops=int(Sol.size());stat=OK;forward_exact=false;
 ++reopt_stats.cutoffs;return true;
}

std::vector<int> SPT::detour_path()
{
 if(!warm_state || warm_state->nodes!=numNodes || warm_state->source!=s ||
    warm_state->sink!=t) return {};
 const auto & old=*warm_state;
 if(!old.forward.exact || !old.backward.exact || old.arc_ids.size()!=old.links.size() ||
    old.forward.predecessor.size()!=std::size_t(numNodes) ||
    old.backward.predecessor.size()!=std::size_t(numNodes)) return {};
 std::unordered_map<int,int> present;
 for(int a=0;a<numLinks;++a) present[arc_ids.empty()?a:arc_ids[a]]=a;
 std::vector<int> current(old.links.size(),-1);
 for(std::size_t a=0;a<old.links.size();++a) {
  const auto it=present.find(old.arc_ids[a]);
  if(it==present.end()) continue;
  const auto & e=Links[it->second];
  if(e.startnode!=old.links[a].startnode || e.endnode!=old.links[a].endnode) return {};
  current[a]=it->second;
 }
 // Reprice surviving tree pieces at the CURRENT costs. Thus the detour is
 // still a valid upper bound after changing lambda; exact labels are not
 // inferred from it. Missing arcs invalidate their whole subtree.
 auto pieces=[&](const TreeState & tree,bool reverse) {
  std::vector<std::vector<std::pair<int,int>>> children(numNodes);
  for(int v=0;v<numNodes;++v) {
   const int a=tree.predecessor[v];if(a<0 || a>=int(old.links.size()) || current[a]<0) continue;
   const auto & e=old.links[a];const int u=reverse?e.endnode:e.startnode;
   if(u<0 || u>=numNodes || (reverse?e.startnode:e.endnode)!=v) continue;
   children[u].push_back({v,current[a]});
  }
  std::vector<double> cost(numNodes,Inf<double>());const int root=reverse?t:s;
  cost[root]=0;std::queue<int> queue;queue.push(root);
  while(!queue.empty()) {
   checkDeadline();const int u=queue.front();queue.pop();
   for(const auto [v,a]:children[u]) if(cost[v]==Inf<double>()) {
    cost[v]=cost[u]+Links[a].cost;queue.push(v);
   }
  }
  return cost;
 };
 const auto prefix=pieces(old.forward,false),suffix=pieces(old.backward,true);
 std::vector<std::pair<double,int>> candidates;
 for(int a=0;a<numLinks;++a) {
  const auto & e=Links[a];
  if(prefix[e.startnode]!=Inf<double>() && suffix[e.endnode]!=Inf<double>()) {
   const double value=prefix[e.startnode]+e.cost+suffix[e.endnode];
   if(std::isfinite(value)) candidates.push_back({value,a});
  }
 }
 std::sort(candidates.begin(),candidates.end());
 for(const auto [cost,a]:candidates) {
  checkDeadline();std::vector<int> left,right;
  int u=Links[a].startnode;
  for(int k=0;u!=s && k<numNodes;++k) {
   const int before=old.forward.predecessor[u];if(before<0 || current[before]<0) break;
   const int j=current[before];left.push_back(j);u=Links[j].startnode;
  }
  if(u!=s) continue;
  int v=Links[a].endnode;
  for(int k=0;v!=t && k<numNodes;++k) {
   const int before=old.backward.predecessor[v];if(before<0 || current[before]<0) break;
   const int j=current[before];right.push_back(j);v=Links[j].endnode;
  }
  if(v!=t) continue;
  std::vector<int> path(left.rbegin(),left.rend());path.push_back(a);
  path.insert(path.end(),right.begin(),right.end());
  std::vector<unsigned char> seen(numNodes,0);u=s;bool simple=true;
  for(int j:path) {
   if(seen[u] || Links[j].startnode!=u) {simple=false;break;}
   seen[u]=1;u=Links[j].endnode;
  }
  if(simple && u==t && !seen[t]) {++reopt_stats.detours;return path;}
 }
 return {};
}

// Two simultaneous Dijkstra frontiers on nonnegative CURRENT costs. Old
// labels are not treated as exact after a multiplier change. General signed
// costs continue through the existing certified label-correcting fallback.
bool SPT::try_bidirectional()
{
 using Real=long double;const Real inf=std::numeric_limits<Real>::infinity();
 using Item=std::pair<Real,int>;
 std::priority_queue<Item,std::vector<Item>,std::greater<Item>> forward,backward;
 std::vector<Real> ds(numNodes,inf),dt(numNodes,inf);
 std::vector<int> pred(numNodes,-1),next(numNodes,-1);
 std::vector<unsigned char> fs(numNodes,0),bs(numNodes,0);
 ds[s]=0;dt[t]=0;forward.emplace(0,s);backward.emplace(0,t);
 Real upper=0;for(int a:cutoff_path)upper+=Links[a].cost;
 int meeting=-1;
 auto trim=[](auto & heap,const auto & distance,const auto & settled) {
  while(!heap.empty() && (heap.top().first!=distance[heap.top().second] || settled[heap.top().second]))heap.pop();
 };
 auto update=[&](int v) {
  if(ds[v]+dt[v]<upper) {upper=ds[v]+dt[v];meeting=v;}
 };
 bool alternate=false;
 while(true) {
  checkDeadline();trim(forward,ds,fs);trim(backward,dt,bs);
  if(forward.empty() || backward.empty())break;
  const Real lower=forward.top().first+backward.top().first;
  const Real reserve=64*std::numeric_limits<double>::epsilon()*(numNodes+numLinks+1)*std::max(Real(1),std::abs(upper));
  if(lower-reserve>=upper)break;
  const bool reverse=forward.top().first==backward.top().first?(alternate=!alternate):backward.top().first<forward.top().first;
  auto & heap=reverse?backward:forward;auto & distance=reverse?dt:ds;
  auto & settled=reverse?bs:fs;
  const auto [value,u]=heap.top();heap.pop();settled[u]=1;update(u);
  for(int a:(reverse?adjIn[u]:adjOut[u])) {
   const auto & e=Links[a];const int v=reverse?e.startnode:e.endnode;
   const Real cost=value+e.cost;
   if(!settled[v] && cost<distance[v]) {
    distance[v]=cost;(reverse?next:pred)[v]=a;heap.emplace(cost,v);update(v);
   }
  }
 }
 std::vector<int> path=cutoff_path;
 if(meeting>=0) {
  std::vector<int> walk;int vertex=meeting;
  for(int k=0;vertex!=s && k<numNodes;++k) {
   const int a=pred[vertex];if(a<0)return false;walk.push_back(a);vertex=Links[a].startnode;
  }
  if(vertex!=s)return false;std::reverse(walk.begin(),walk.end());vertex=meeting;
  for(int k=0;vertex!=t && k<numNodes;++k) {
   const int a=next[vertex];if(a<0)return false;walk.push_back(a);vertex=Links[a].endnode;
  }
  if(vertex!=t)return false;
  // Prefix and suffix may share vertices on zero-cost ties. Erase cycles;
  // nonnegative costs ensure this preserves the upper-bound certificate.
  path.clear();std::vector<int> position(numNodes,-1),vertices{s};position[s]=0;
  for(int a:walk) {
   if(Links[a].startnode!=vertices.back())return false;
   const int v=Links[a].endnode;
   if(position[v]>=0) {
    const auto keep=std::size_t(position[v]);
    while(vertices.size()>keep+1) {position[vertices.back()]=-1;vertices.pop_back();}
    path.resize(keep);
   } else {path.push_back(a);position[v]=int(vertices.size());vertices.push_back(v);}
  }
  if(vertices.back()!=t)return false;
 }
 Sol=std::move(path);nhops=int(Sol.size());stat=OK;forward_exact=false;
 ++reopt_stats.cutoffs;++reopt_stats.bidirectional_searches;return true;
}
