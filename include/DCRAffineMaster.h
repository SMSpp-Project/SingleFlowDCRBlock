#ifndef DCR_AFFINE_MASTER_H
#define DCR_AFFINE_MASTER_H

#include "DCR.h"
#include "SPT.h"
#include "DCRCertificate.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <span>
#include <vector>

/// Certified affine minorants, with an explicit interval of validity.
/// The shortest-path distance with affine arc costs is concave. Its chord,
/// plus a tangent to lambda*burst/z, lies below the original fixed-lambda
/// Lagrangian on the WHOLE interval. Tangents to one selected path do not.
namespace DCRAffineMaster {
struct Cut {
 double lo=0,hi=0,anchor=0,value=0,slope=0;
 long double at(long double z) const {
  return static_cast<long double>(value)+static_cast<long double>(slope)*(z-anchor);
 }
};
struct Pool {
 Cut cut;
 std::shared_ptr<const Pool> parent;
 std::size_t count=0;
};
inline std::shared_ptr<const Pool> append(std::shared_ptr<const Pool> old,Cut cut) {
 const auto count=old?old->count+1:1;
 return std::make_shared<Pool>(Pool{cut,std::move(old),count});
}
inline double minimum(const std::vector<Cut> & cuts,double lo,double hi,double * arg=nullptr) {
 if(cuts.empty()) return -std::numeric_limits<double>::infinity();
 struct Line {long double slope,value,start,scale;};
 std::vector<Line> lines;lines.reserve(cuts.size());
 for(const auto & c:cuts)lines.push_back({c.slope,c.at(lo),0,
  std::abs(static_cast<long double>(c.value))+std::abs(static_cast<long double>(c.slope))*
  std::max(std::abs(static_cast<long double>(lo)-c.anchor),std::abs(static_cast<long double>(hi)-c.anchor))});
 std::sort(lines.begin(),lines.end(),[](const auto & a,const auto & b) {
  return a.slope==b.slope?a.value>b.value:a.slope<b.slope;
 });
 std::vector<Line> hull;hull.reserve(lines.size());
 for(auto line:lines) {
  if(!hull.empty() && line.slope==hull.back().slope)continue;
  long double crossing=-std::numeric_limits<long double>::infinity();
  while(!hull.empty()) {
   crossing=(hull.back().value-line.value)/(line.slope-hull.back().slope);
   if(crossing>hull.back().start)break;
   hull.pop_back();
  }
  line.start=hull.empty()?-std::numeric_limits<long double>::infinity():crossing;
  hull.push_back(line);
 }
 const long double width=static_cast<long double>(hi)-lo;
 long double best=std::numeric_limits<long double>::infinity(),where=0,scale=1;
 for(std::size_t i=0;i<hull.size();++i) {
  const auto & line=hull[i];
  const long double a=std::max(0.0L,line.start);
  const long double b=i+1<hull.size()?std::min(width,hull[i+1].start):width;
  if(a>b)continue;
  const long double x=line.slope>=0?a:b,value=line.value+line.slope*x;
  scale=std::max({scale,line.scale,std::abs(value)});
  if(value<best) {best=value;where=x;}
 }
 if(arg) *arg=std::clamp(double(static_cast<long double>(lo)+where),lo,hi);
 const long double reserve=128*std::numeric_limits<double>::epsilon()*(cuts.size()+1)*scale;
 return DCRCertificate::down(double(best-reserve));
}
inline double minimum(std::shared_ptr<const Pool> pool,double lo,double hi,double * arg=nullptr) {
 std::vector<Cut> cuts;
 for(auto p=pool;p;p=p->parent) if(p->cut.lo<=lo && p->cut.hi>=hi) cuts.push_back(p->cut);
 return minimum(cuts,lo,hi,arg);
}
inline std::optional<Cut> build(double lo,double hi,double z,double multiplier,
 const DCR::DCRFlow & flow,double mtu,std::span<const DCR::DCRLink> links,
 std::span<const DCR::DCRNode> nodes,const DCRDeadline * deadline=nullptr,double shift=0) {
 if(!(lo>0) || !(hi>=lo) || !(z>=lo && z<=hi) ||
    !std::isfinite(multiplier) || multiplier<0) return {};
 std::vector<SPT::SPTLink> left,right;
 long double scale=1;
 for(const auto & e:links) {
  if(e.capacity<lo) continue;
  if(!(e.speed>0) || !std::isfinite(e.capacity) || !std::isfinite(e.cost) ||
     !std::isfinite(e.fixed)) return {};
  const long double local=std::min(z,e.capacity);
  long double rate=e.capacity;
  if(e.cost>0) rate=std::clamp(std::sqrt(static_cast<long double>(multiplier)*mtu/e.cost),
                            local,static_cast<long double>(e.capacity));
  const long double slope=rate==local && e.cost>0 ?
    std::max(0.0L,static_cast<long double>(e.cost)-static_cast<long double>(multiplier)*mtu/(local*local)):0;
  const long double overhead=static_cast<long double>(mtu)/e.speed+e.delay+nodes[e.startnode].delay;
  const long double value=static_cast<long double>(e.cost)*rate+e.fixed+
                          static_cast<long double>(multiplier)*(mtu/rate+overhead);
  const long double a=value+slope*(lo-local),b=value+slope*(hi-local);
  scale=std::max({scale,std::abs(a),std::abs(b)});
  const long double reserve=64*std::numeric_limits<double>::epsilon()*std::max({1.0L,std::abs(a),std::abs(b)});
  left.push_back({e.startnode,e.endnode,DCRCertificate::down(double(a-reserve)),0});
  right.push_back({e.startnode,e.endnode,DCRCertificate::down(double(b-reserve)),0});
 }
 SPT oracle;oracle.setDeadline(deadline);
 oracle.LoadProblem(int(nodes.size()),int(left.size()),left,flow.sourcenode,flow.sinknode);oracle.Solve();
 if(oracle.getStatus()!=SPT::OK) return {};
 const long double da=oracle.getDistance();
 oracle.updCosts(right);oracle.Solve();if(oracle.getStatus()!=SPT::OK) return {};
 const long double db=oracle.getDistance();
 const long double slope=hi>lo?(db-da)/(static_cast<long double>(hi)-lo):0;
 const long double burst=static_cast<long double>(multiplier)*flow.burst;
 const long double bs=-burst/(static_cast<long double>(z)*z);
 const long double value=da+burst/z+bs*(lo-z)-static_cast<long double>(multiplier)*flow.deadline+shift;
 scale=std::max({scale,std::abs(value),std::abs(db),std::abs(burst/z),
                 std::abs(static_cast<long double>(multiplier)*flow.deadline),std::abs(static_cast<long double>(shift))});
 const long double reserve=256*std::numeric_limits<double>::epsilon()*(nodes.size()+links.size()+1)*scale;
 Cut cut{lo,hi,lo,DCRCertificate::down(double(value-reserve)),double(slope+bs)};
 if(!std::isfinite(cut.value) || !std::isfinite(cut.slope)) return {};
 // Enclose slope conversion at the far endpoint as well as value conversion.
 const long double slope_error=std::abs((slope+bs)-cut.slope)*(hi-lo);
 cut.value=DCRCertificate::down(double(static_cast<long double>(cut.value)-slope_error));
 return cut;
}
}
#endif
