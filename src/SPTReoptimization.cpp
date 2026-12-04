#include "SPT.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <queue>
#include <unordered_map>

bool SPT::repair_from(const State & old,bool reversed,TreeState & result,
                      std::vector<int> & path,std::size_t & affected,bool allow_cutoff)
{
 const auto & tree=reversed?old.backward:old.forward;
 if(old.arc_ids.size()!=old.links.size() || !tree.exact || tree.distance.size()!=std::size_t(numNodes) ||
    tree.predecessor.size()!=std::size_t(numNodes)) return false;
 std::unordered_map<int,int> old_pos;
 for(std::size_t i=0;i<old.arc_ids.size();++i)
  if(!old_pos.emplace(old.arc_ids[i],int(i)).second) return false;
 std::vector<int> current_of_old(old.links.size(),-1);
 for(int a=0;a<numLinks;++a) {
  const int id=arc_ids.empty()?a:arc_ids[a];
  const auto it=old_pos.find(id);if(it==old_pos.end()) return false;
  const auto & before=old.links[it->second];const auto & now=Links[a];
  if(before.startnode!=now.startnode || before.endnode!=now.endnode ||
     before.cost!=now.cost) return false; // costs changed: labels are stale
  current_of_old[it->second]=a;
 }
 const int root=reversed?t:s,target=reversed?s:t;
 const double inf=Inf<double>();
 std::vector<std::vector<int>> children(numNodes),out(numNodes);
 std::vector<unsigned char> bad(numNodes,0);
 std::queue<int> queue;
 for(int v=0;v<numNodes;++v) {
  const int a=tree.predecessor[v];
  if(a<0) continue;
  if(a>=int(old.links.size())) return false;
  const auto & e=old.links[a];const int parent=reversed?e.endnode:e.startnode;
  if((reversed?e.startnode:e.endnode)!=v) return false;
  children[parent].push_back(v);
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
 for(int a=0;a<numLinks;++a) {
  const auto & e=Links[a];out[reversed?e.endnode:e.startnode].push_back(a);
 }
 using Item=std::pair<double,int>;
 std::priority_queue<Item,std::vector<Item>,std::greater<Item>> heap;
 std::vector<double> delta(numNodes,inf);
 std::vector<unsigned char> settled(numNodes,0);
 for(int v=0;v<numNodes;++v) if(!bad[v]) delta[v]=0;
 for(int a=0;a<numLinks;++a) {
  const auto & e=Links[a];const int u=reversed?e.endnode:e.startnode;
  const int v=reversed?e.startnode:e.endnode;
  if(tree.distance[u]==inf) continue;
  if(tree.distance[v]==inf) return false;
  const double reduced=(tree.distance[u]+e.cost)-tree.distance[v];
  if(!std::isfinite(reduced) || reduced<0) return false;
  if(!bad[u] && bad[v] && reduced<delta[v]) {
   delta[v]=reduced;result.predecessor[v]=a;heap.emplace(reduced,v);
  }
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
 // Check all difference constraints before exposing a repaired certificate.
 for(const auto & e:Links) {
  const int u=reversed?e.endnode:e.startnode,v=reversed?e.startnode:e.endnode;
  if(result.distance[u]!=inf && result.distance[u]+e.cost<result.distance[v]) return false;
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
 // Most inner solves change lambda and hence every cost. Reject that case
 // before allocating/traversing either subtree.
 if(state.arc_ids.size()!=state.links.size()) return false;
 std::unordered_map<int,int> previous;
 for(std::size_t a=0;a<state.arc_ids.size();++a) previous.emplace(state.arc_ids[a],int(a));
 for(int a=0;a<numLinks;++a) {
  const auto it=previous.find(arc_ids.empty()?a:arc_ids[a]);
  if(it==previous.end()) return false;
  const auto & e=state.links[it->second];
  if(e.startnode!=Links[a].startnode || e.endnode!=Links[a].endnode || e.cost!=Links[a].cost) return false;
 }
 // Count affected tree vertices cheaply; repair the smaller orientation.
 auto count=[&](const TreeState & tree,bool reverse) {
  if(!tree.exact || tree.predecessor.size()!=std::size_t(numNodes) ||
     tree.distance.size()!=std::size_t(numNodes) || state.arc_ids.size()!=state.links.size())
   return std::size_t(-1);
  std::unordered_map<int,int> present;
  for(int a=0;a<numLinks;++a) present[arc_ids.empty()?a:arc_ids[a]]=a;
  std::vector<std::vector<int>> children(numNodes);
  std::vector<unsigned char> bad(numNodes,0);std::queue<int> q;
  for(int v=0;v<numNodes;++v) {
   const int a=tree.predecessor[v];if(a<0) continue;
   if(a>=int(state.links.size())) return std::size_t(-1);
   const auto & e=state.links[a];children[reverse?e.endnode:e.startnode].push_back(v);
   if(!present.count(state.arc_ids[a])) {bad[v]=1;q.push(v);}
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
 state->backward=backward_tree;return state;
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
