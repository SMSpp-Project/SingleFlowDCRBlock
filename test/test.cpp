/*--------------------------------------------------------------------------*/
/*-------------------------- File test.cpp ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Tester of the SingleFlowDCRBlock module that needs nothing but the core
 * SMS++ library: all the instances are tiny graphs built in memory, whose
 * s-t paths are few enough to be enumerated, so that every answer of the
 * solvers of the module is compared with the one the enumeration gives.
 *
 * - SPT, on random graphs with non-negative costs and on random acyclic
 *   ones with negative costs, is compared with the shortest of the simple
 *   paths, both in the path it returns and in the label of every node.
 *
 * - DCR_SPT, with both its heuristics, is compared with the paths that meet
 *   the deadline: ERA-I says an instance is infeasible exactly when no path
 *   does with the whole capacity reserved on every arc, and whatever either
 *   heuristic returns is a path meeting the deadline, whose cost is not
 *   below the continuous optimum.
 *
 * - DCRLagrangianSolver, for a given r_min, has to give a Lagrangian value
 *   not above the optimum of the problem it relaxes and a heuristic value
 *   not below the optimum of the DCR problem on the same reduced graph.
 *
 * - BenBound, solved a second time on the instance it has loaded, with or
 *   without the cuts of the first solve, has to give a lower bound not
 *   above the optimum, and without them the very result of the first one.
 *
 * - SingleFlowDCRBlock is checked in the feasibility of given solutions,
 *   the default data of load(), the netCDF round trip, the feasibility of
 *   the instance against the enumeration, and the Modification its changes
 *   issue, which a Solver attached to it sees when it solves again, with
 *   what each says it changes [see Modification::changes()], and in the
 *   groups of the P/C cuts, which are in the abstract representation once
 *   however many times the cuts are separated.
 *
 * The edge cases are checked on their own: source equal to sink, no path at
 * all, every path violating the deadline, a deadline met with equality, ties
 * between paths, zero-cost arcs, parallel arcs and closed arcs.
 *
 * The exit code is the number of failed checks.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "SingleFlowDCRBlock.h"

#include "SFDCRBRelaxationSolver.h"
#include "BenBound.h"

#include "DCRLagrangianSolver.h"

#include "DCR_SPT.h"

#include "SPT.h"

#include "Solver.h"

#include "Configuration.h"
#include "BoxSolver.h"

#include <cmath>

#include <cstdio>

#include <functional>

#include <iostream>

#include <limits>

#include <random>

#include <sstream>

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- GLOBALS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static int failures = 0;  // number of failed checks

static const double INF = std::numeric_limits< double >::max();

using Path = std::vector< int >;  // arc indices, from source to sink

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  ++failures;
  std::cout << "FAILED: " << what << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/// true if a and b agree up to a relative tolerance

static bool near( double a , double b , double tol = 1e-9 )
{
 if( a == b )
  return( true );
 return( std::abs( a - b ) <= tol * std::max( { 1.0 , std::abs( a ) ,
                                                  std::abs( b ) } ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ THE NETWORK -------------------------------*/
/*--------------------------------------------------------------------------*/
/* A network with 0-based nodes; the speed of an arc is its capacity, as in
 * SingleFlowDCRBlock::is_feasible_instance(), so that the fixed delay of an
 * arc is MTU / cap + ldel + ndel of its tail and the one depending on the
 * reserved rate r is MTU / r, plus burst / min r for the path as a whole. */

struct Net
{
 int n = 0;
 std::vector< int > sn , en;
 std::vector< double > cap , cost , ldel;
 std::vector< double > ndel;
 double MTU = 1;
 double burst = 0;
 double deadline = 0;
 double rate = 0;
 int s = 0 , t = 0;

 int m( void ) const { return( int( sn.size() ) ); }

 void arc( int i , int j , double u , double c , double ld = 0 ) {
  sn.push_back( i ); en.push_back( j );
  cap.push_back( u ); cost.push_back( c ); ldel.push_back( ld );
  }
 };

/*--------------------------------------------------------------------------*/
/// all the simple paths from u to t whose arcs pass allowed

static void paths_dfs( const Net & g , int u , int t ,
                       const std::function< bool( int ) > & allowed ,
                       std::vector< bool > & vis , Path & cur ,
                       std::vector< Path > & out )
{
 if( u == t ) {
  out.push_back( cur );
  return;
  }
 for( int a = 0 ; a < g.m() ; ++a )
  if( ( g.sn[ a ] == u ) && ( ! vis[ g.en[ a ] ] ) && allowed( a ) ) {
   vis[ g.en[ a ] ] = true;
   cur.push_back( a );
   paths_dfs( g , g.en[ a ] , t , allowed , vis , cur , out );
   cur.pop_back();
   vis[ g.en[ a ] ] = false;
   }
 }

static std::vector< Path > all_paths( const Net & g , int s , int t ,
                                      const std::function< bool( int ) > &
                                      allowed = []( int ) { return( true ); } )
{
 std::vector< Path > out;
 std::vector< bool > vis( g.n , false );
 vis[ s ] = true;
 Path cur;
 paths_dfs( g , s , t , allowed , vis , cur , out );
 return( out );
 }

/*--------------------------------------------------------------------------*/
/// true if P is a path from s to t in g, its arcs in source-to-sink order

static bool is_path( const Net & g , const Path & P , int s , int t )
{
 int u = s;
 for( int a : P ) {
  if( ( a < 0 ) || ( a >= g.m() ) || ( g.sn[ a ] != u ) )
   return( false );
  u = g.en[ a ];
  }
 return( u == t );
 }

/*--------------------------------------------------------------------------*/
/// the delay of P, with R[ k ] the rate reserved on its k-th arc

static double path_delay( const Net & g , const Path & P ,
                          const std::vector< double > & R )
{
 double d = 0;
 double rmin = INF;
 for( size_t k = 0 ; k < P.size() ; ++k ) {
  const int a = P[ k ];
  d = g.MTU / R[ k ] + g.MTU / g.cap[ a ] + g.ndel[ g.sn[ a ] ] +
      g.ldel[ a ] + d;
  rmin = std::min( rmin , R[ k ] );
  }
 return( P.empty() ? d : d + g.burst / rmin );
 }

/*--------------------------------------------------------------------------*/
/// the minimum capacity on P (+INF for the empty path)

static double min_cap( const Net & g , const Path & P )
{
 double u = INF;
 for( int a : P )
  u = std::min( u , g.cap[ a ] );
 return( u );
 }

/*--------------------------------------------------------------------------*/
/// true if P meets the deadline with the whole capacity reserved

static bool full_feasible( const Net & g , const Path & P )
{
 if( min_cap( g , P ) < g.rate )
  return( false );
 std::vector< double > R;
 for( int a : P )
  R.push_back( g.cap[ a ] );
 return( path_delay( g , P , R ) <= g.deadline );
 }

/*--------------------------------------------------------------------------*/
/* The cheapest rates on P, every one in [ m , cap ], with the burst term
 * taken as burst / m: min sum c r s.t. sum MTU / r <= slack, which is
 * separable and convex, hence solved by bisection on the multiplier of the
 * delay constraint. +INF if not even the whole capacity meets the deadline.
 * With rates of 1 on the empty path, since it has no arc. */

static double path_opt_lb( const Net & g , const Path & P , double m )
{
 if( P.empty() )
  return( g.burst / m <= g.deadline ? 0 : INF );

 double fixed = 0;
 for( int a : P ) {
  if( g.cap[ a ] < m )
   return( INF );
  fixed += g.MTU / g.cap[ a ] + g.ndel[ g.sn[ a ] ] + g.ldel[ a ];
  }
 const double slack = g.deadline - g.burst / m - fixed;

 auto eval = [ & ]( double mu , double & cst ) {
  double dl = 0;
  cst = 0;
  for( int a : P ) {
   double r = g.cap[ a ];
   if( g.cost[ a ] > 0 )
    r = std::min( g.cap[ a ] ,
                  std::max( m , std::sqrt( mu * g.MTU / g.cost[ a ] ) ) );
   dl += g.MTU / r;
   cst += g.cost[ a ] * r;
   }
  return( dl );
  };

 double cst;
 const double dmin = eval( INF , cst );   // every rate at its capacity
 if( dmin > slack * ( 1 + 1e-12 ) )
  return( INF );
 if( dmin >= slack )                      // no slack left
  return( cst );
 if( eval( 0 , cst ) <= slack )
  return( cst );

 double lo = 0 , hi = 1;
 while( eval( hi , cst ) > slack )
  hi *= 2;
 for( int it = 0 ; it < 200 ; ++it ) {
  const double mid = ( lo + hi ) / 2;
  if( eval( mid , cst ) > slack )
   lo = mid;
  else
   hi = mid;
  }
 eval( hi , cst );
 return( cst );
 }

/*--------------------------------------------------------------------------*/
/* The cheapest rates on P, every one >= rmin, with the burst term taken as
 * burst / min r: the minimum over m in [ rmin , min cap ] of path_opt_lb(),
 * a convex function of m, which is finite on a right interval. */

static double path_opt_true( const Net & g , const Path & P , double rmin )
{
 if( P.empty() )
  return( path_opt_lb( g , P , rmin ) );
 double lo = rmin , hi = min_cap( g , P );
 if( hi < lo )
  return( INF );
 for( int it = 0 ; it < 100 ; ++it ) {
  const double m1 = lo + ( hi - lo ) / 3;
  const double m2 = hi - ( hi - lo ) / 3;
  // infeasible values lie on the left, a larger m being never worse
  const double g1 = path_opt_lb( g , P , m1 );
  if( ( g1 == INF ) || ( g1 > path_opt_lb( g , P , m2 ) ) )
   lo = m1;
  else
   hi = m2;
  }
 return( std::min( { path_opt_lb( g , P , lo ) , path_opt_lb( g , P , hi ) ,
                     path_opt_lb( g , P , min_cap( g , P ) ) } ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ THE DATA OF THE DCR SOLVERS ---------------------*/
/*--------------------------------------------------------------------------*/

struct DCRData
{
 std::vector< DCR::DCRLink > links;
 std::vector< DCR::DCRNode > nodes;
 std::vector< double > costs , caps;
 DCR::DCRFlow flow{};
 };

static void fill( DCRData & d , const Net & g )
{
 d.links.assign( g.m() , DCR::DCRLink{} );
 for( int a = 0 ; a < g.m() ; ++a ) {
  d.links[ a ].startnode = g.sn[ a ];
  d.links[ a ].endnode = g.en[ a ];
  d.links[ a ].speed = g.cap[ a ];
  d.links[ a ].capacity = g.cap[ a ];
  d.links[ a ].delay = g.ldel[ a ];
  d.links[ a ].cost = g.cost[ a ];
  }
 d.nodes.assign( g.n , DCR::DCRNode{} );
 for( int i = 0 ; i < g.n ; ++i )
  d.nodes[ i ].delay = g.ndel[ i ];
 d.costs = g.cost;
 d.caps = g.cap;
 d.flow.sourcenode = g.s;
 d.flow.sinknode = g.t;
 d.flow.burst = g.burst;
 d.flow.rate = g.rate;
 d.flow.deadline = g.deadline;
 d.flow.costs = d.costs.data();
 d.flow.caps = d.caps.data();
 }

/*--------------------------------------------------------------------------*/
/// a random network: n nodes, up to maxm arcs, parallel ones included

static Net random_net( std::mt19937 & gen , int maxn , int maxm )
{
 std::uniform_int_distribution< int > dn( 2 , maxn );
 Net g;
 g.n = dn( gen );
 std::uniform_int_distribution< int > dm( 0 , maxm );
 std::uniform_int_distribution< int > dv( 0 , g.n - 1 );
 std::uniform_int_distribution< int > dc( 0 , 5 );
 std::uniform_int_distribution< int > du( 0 , 3 );
 std::uniform_int_distribution< int > dl( 0 , 2 );
 const int m = dm( gen );
 for( int k = 0 ; k < m ; ++k ) {
  const int i = dv( gen ) , j = dv( gen );
  if( i == j )
   continue;
  g.arc( i , j , double( 1 << du( gen ) ) , dc( gen ) , 0.25 * dl( gen ) );
  }
 g.ndel.assign( g.n , 0 );
 for( int i = 0 ; i < g.n ; ++i )
  g.ndel[ i ] = 0.125 * dl( gen );
 g.s = 0;
 g.t = g.n - 1;
 std::uniform_real_distribution< double > dd( 0.5 , 6 );
 g.deadline = dd( gen );
 g.burst = dl( gen );
 g.rate = du( gen ) ? 0 : 2;
 return( g );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------------- SPT -----------------------------------*/
/*--------------------------------------------------------------------------*/
/// solves g with SPT, costs g.cost, and compares it with the enumeration

static void check_spt( const Net & g , const std::string & what )
{
 std::vector< SPT::SPTLink > links( g.m() );
 for( int a = 0 ; a < g.m() ; ++a )
  links[ a ] = { g.sn[ a ] , g.en[ a ] , g.cost[ a ] , 0 };

 SPT spt;
 spt.LoadProblem( g.n , g.m() , links , g.s , g.t );
 spt.Solve();

 // the shortest simple path to every node
 std::vector< double > best( g.n , INF );
 best[ g.s ] = 0;
 for( int v = 0 ; v < g.n ; ++v )
  if( v != g.s )
   for( const auto & P : all_paths( g , g.s , v ) ) {
    double c = 0;
    for( int a : P )
     c += g.cost[ a ];
    best[ v ] = std::min( best[ v ] , c );
    }

 if( best[ g.t ] == INF ) {
  check( spt.getStatus() == SPT::Infeasible , what + ": no path, Infeasible expected" );
  check( spt.getPath().empty() && ( spt.getNHops() == 0 ) ,
         what + ": no path, yet a path is returned" );
  return;
  }

 check( spt.getStatus() == SPT::OK , what + ": status not OK" );
 const auto P = spt.getPath();
 check( is_path( g , P , g.s , g.t ) , what + ": not an s-t path" );
 check( int( P.size() ) == spt.getNHops() , what + ": getNHops() differs" );
 double c = 0;
 for( int a : P )
  if( ( a >= 0 ) && ( a < g.m() ) )
   c += g.cost[ a ];
 check( near( c , best[ g.t ] ) , what + ": path cost " + std::to_string( c )
        + " instead of " + std::to_string( best[ g.t ] ) );

 const auto L = spt.getLabel();
 check( int( L.size() ) == g.n , what + ": wrong number of labels" );
 for( int v = 0 ; v < std::min( g.n , int( L.size() ) ) ; ++v )
  check( near( L[ v ] , best[ v ] ) , what + ": label of node " +
         std::to_string( v ) + " is " + std::to_string( L[ v ] ) +
         " instead of " + std::to_string( best[ v ] ) );
 }

/*--------------------------------------------------------------------------*/
/// random graphs with non-negative costs (cycles, parallel arcs, zero costs)
/// and random acyclic ones with negative costs

static void test_spt_random( void )
{
 std::mt19937 gen( 20260926 );
 for( int k = 0 ; k < 300 ; ++k ) {
  Net g = random_net( gen , 6 , 12 );
  check_spt( g , "SPT random #" + std::to_string( k ) );
  }

 std::uniform_int_distribution< int > dc( -5 , 5 );
 for( int k = 0 ; k < 200 ; ++k ) {
  Net g = random_net( gen , 6 , 12 );
  for( int a = 0 ; a < g.m() ; ++a ) {   // arcs from lower to higher nodes
   if( g.sn[ a ] > g.en[ a ] )
    std::swap( g.sn[ a ] , g.en[ a ] );
   g.cost[ a ] = dc( gen );
   }
  check_spt( g , "SPT acyclic, negative costs #" + std::to_string( k ) );
  }
 }

/*--------------------------------------------------------------------------*/
/// the edge cases of SPT: source equal to sink, no path, parallel arcs,
/// ties, a zero-cost cycle, and a change of the costs

static void test_spt_edges( void )
{
 // source equal to sink: the empty path
 {
  Net g;
  g.n = 3;
  g.arc( 0 , 1 , 1 , 2 ); g.arc( 1 , 2 , 1 , 3 );
  g.ndel.assign( 3 , 0 );
  g.s = g.t = 1;
  check_spt( g , "SPT source == sink" );
  }

 // no path at all, not even an arc
 {
  Net g;
  g.n = 2;
  g.ndel.assign( 2 , 0 );
  g.s = 0; g.t = 1;
  check_spt( g , "SPT no arc" );
  g.arc( 1 , 0 , 1 , 1 );  // the wrong way
  check_spt( g , "SPT arc the wrong way" );
  }

 // parallel arcs: the cheaper one, whatever its position
 {
  Net g;
  g.n = 2;
  g.arc( 0 , 1 , 1 , 5 ); g.arc( 0 , 1 , 1 , 2 ); g.arc( 0 , 1 , 1 , 7 );
  g.ndel.assign( 2 , 0 );
  g.s = 0; g.t = 1;
  check_spt( g , "SPT parallel arcs" );
  std::vector< SPT::SPTLink > links( 3 );
  for( int a = 0 ; a < 3 ; ++a )
   links[ a ] = { 0 , 1 , g.cost[ a ] , 0 };
  SPT spt;
  spt.LoadProblem( 2 , 3 , links , 0 , 1 );
  spt.Solve();
  check( spt.getPath() == Path{ 1 } , "SPT parallel arcs: not arc 1" );
  }

 // ties and a zero-cost cycle 1 -> 2 -> 1, which must not loop forever
 {
  Net g;
  g.n = 4;
  g.arc( 0 , 1 , 1 , 1 ); g.arc( 0 , 2 , 1 , 1 );
  g.arc( 1 , 3 , 1 , 2 ); g.arc( 2 , 3 , 1 , 2 );
  g.arc( 1 , 2 , 1 , 0 ); g.arc( 2 , 1 , 1 , 0 );
  g.ndel.assign( 4 , 0 );
  g.s = 0; g.t = 3;
  check_spt( g , "SPT ties and zero-cost cycle" );
  }

 // a change of the costs, then of the whole graph after a failure
 {
  std::vector< SPT::SPTLink > links = {
   { 0 , 1 , 1 , 0 } , { 1 , 2 , 1 , 0 } , { 0 , 2 , 3 , 0 } };
  SPT spt;
  spt.LoadProblem( 3 , 3 , links , 0 , 2 );
  spt.Solve();
  check( spt.getPath() == Path( { 0 , 1 } ) , "SPT before updCosts()" );
  links[ 2 ].cost = 1;
  spt.updCosts( links );
  spt.Solve();
  check( spt.getPath() == Path{ 2 } , "SPT after updCosts()" );
  check( near( spt.getLabel()[ 2 ] , 1 ) , "SPT label after updCosts()" );

  std::vector< SPT::SPTLink > back = { { 2 , 0 , 1 , 0 } };
  spt.LoadProblem( 3 , 1 , back , 0 , 2 );
  spt.Solve();
  check( spt.getStatus() == SPT::Infeasible , "SPT reloaded with no path" );
  spt.LoadProblem( 3 , 3 , links , 0 , 2 );
  spt.Solve();
  check( ( spt.getStatus() == SPT::OK ) && ( spt.getPath() == Path{ 2 } ) ,
         "SPT reloaded after a failure" );
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- DCR_SPT ---------------------------------*/
/*--------------------------------------------------------------------------*/
/* Solves g with one heuristic of DCR_SPT and checks what it returns: the
 * status of ERA-I against the enumeration, and for both a path meeting the
 * deadline at the rates returned, whose cost is the objective and is not
 * below the continuous optimum opt; returns the status. */

static DCR::DCRStatus check_dcr_spt( const Net & g , char heur , double opt ,
                                     const std::string & what )
{
 DCRData d;
 fill( d , g );
 DCR_SPT slv;
 slv.DCRloadProblem( g.n , g.m() , 1 , &d.flow , d.links.data() ,
                     d.nodes.data() , g.MTU , DCR::SRP );
 slv.DCRsetHeur( heur );
 const auto st = slv.DCRsolve();
 const std::string who = what + ", ERA-" + ( heur == '1' ? "I" : "H" );

 bool feasible = false;
 double cheapest = INF;   // cheapest path meeting the deadline at full rate
 for( const auto & P : all_paths( g , g.s , g.t ) )
  if( full_feasible( g , P ) ) {
   feasible = true;
   double c = 0;
   for( int a : P )
    c += g.cost[ a ] * g.cap[ a ];
   cheapest = std::min( cheapest , c );
   }

 if( heur == '1' )
  check( ( st == DCR::OK ) == feasible , who + ": status " +
         std::to_string( st ) + ", while a path meeting the deadline " +
         ( feasible ? "exists" : "does not exist" ) );
 else
  check( ( st != DCR::OK ) || feasible , who + ": OK with no feasible path" );

 if( st != DCR::OK )
  return( st );

 check( slv.DCRgetUBSolNPaths( 0 ) == 1 , who + ": not a single path" );
 std::vector< int > X( std::max( g.n - 1 , 1 ) );
 std::vector< double > R( std::max( g.n - 1 , 1 ) );
 const int nh = slv.DCRgetUBSolPath( 0 , 0 , X.data() , R.data() );
 // the arcs come from the sink back to the source
 Path P( X.rbegin() + ( X.size() - nh ) , X.rend() );
 std::vector< double > RP( R.rbegin() + ( R.size() - nh ) , R.rend() );
 check( is_path( g , P , g.s , g.t ) , who + ": not an s-t path" );
 if( ! is_path( g , P , g.s , g.t ) )
  return( st );

 double c = 0;
 for( size_t k = 0 ; k < P.size() ; ++k ) {
  const int a = P[ k ];
  c += g.cost[ a ] * RP[ k ];
  check( ( RP[ k ] >= g.rate ) && ( RP[ k ] <= g.cap[ a ] * ( 1 + 1e-12 ) ) ,
         who + ": rate " + std::to_string( RP[ k ] ) + " out of [ rate , "
         "cap ]" );
  if( heur == '1' )
   check( RP[ k ] == g.cap[ a ] , who + ": ERA-I rate is not the capacity" );
  else
   check( RP[ k ] == RP[ 0 ] , who + ": ERA-H rates are not all equal" );
  }
 check( path_delay( g , P , RP ) <= g.deadline * ( 1 + 1e-9 ) ,
        who + ": delay " + std::to_string( path_delay( g , P , RP ) ) +
        " over the deadline " + std::to_string( g.deadline ) );
 check( near( c , slv.DCRgetObj() ) , who + ": objective " +
        std::to_string( slv.DCRgetObj() ) + " is not the cost " +
        std::to_string( c ) + " of the path" );
 check( slv.DCRgetObj() >= opt * ( 1 - 1e-7 ) - 1e-9 , who + ": objective " +
        std::to_string( slv.DCRgetObj() ) + " below the optimum " +
        std::to_string( opt ) );
 if( heur == '1' )
  check( slv.DCRgetObj() >= cheapest * ( 1 - 1e-12 ) , who + ": objective "
         "below the cheapest path at full rate" );

 bool threw = false;
 try { slv.DCRgetPSolNPaths( 0 ); }
 catch( DCR::DCRException & ) { threw = true; }
 check( threw , who + ": DCRgetPSolNPaths() does not throw" );

 return( st );
 }

/*--------------------------------------------------------------------------*/
/// the continuous optimum of g over all its paths, rates >= g.rate

static double dcr_optimum( const Net & g )
{
 double opt = INF;
 for( const auto & P : all_paths( g , g.s , g.t ) )
  opt = std::min( opt , path_opt_true( g , P , std::max( g.rate , 1e-12 ) ) );
 return( opt );
 }

/*--------------------------------------------------------------------------*/
/// random instances, both heuristics

static void test_dcr_spt_random( void )
{
 std::mt19937 gen( 42 );
 int nok[ 2 ] = { 0 , 0 };
 for( int k = 0 ; k < 300 ; ++k ) {
  const Net g = random_net( gen , 5 , 9 );
  const double opt = dcr_optimum( g );
  const std::string what = "DCR_SPT random #" + std::to_string( k );
  const auto s1 = check_dcr_spt( g , '1' , opt , what );
  const auto s2 = check_dcr_spt( g , '2' , opt , what );
  nok[ 0 ] += ( s1 == DCR::OK );
  nok[ 1 ] += ( s2 == DCR::OK );
  check( ( s2 != DCR::OK ) || ( s1 == DCR::OK ) , what + ": ERA-H finds a "
         "path, ERA-I does not" );
  }
 // the instances are not all trivially infeasible, nor all feasible
 check( ( nok[ 0 ] > 50 ) && ( nok[ 0 ] < 250 ) && ( nok[ 1 ] > 20 ) ,
        "DCR_SPT random: " + std::to_string( nok[ 0 ] ) + " and " +
        std::to_string( nok[ 1 ] ) + " feasible out of 300" );
 }

/*--------------------------------------------------------------------------*/
/* The edge cases of DCR_SPT. The instance of reference is the path 0 -> 1
 * -> 2 with capacities 2 and MTU 1, so that each arc has a fixed delay of
 * 1 / 2 and one of 1 / 2 at full rate, and burst 1, which adds 1 / 2 at
 * full rate: 2.5 in all, a number exactly representable. */

static Net base_path( void )
{
 Net g;
 g.n = 3;
 g.arc( 0 , 1 , 2 , 1 ); g.arc( 1 , 2 , 2 , 3 );
 g.ndel.assign( 3 , 0 );
 g.s = 0; g.t = 2;
 g.burst = 1;
 g.rate = 0;
 g.deadline = 10;
 return( g );
 }

static void test_dcr_spt_edges( void )
{
 const char heurs[] = { '1' , '2' };

 // source equal to sink: the empty path, of cost 0
 {
  Net g = base_path();
  g.s = g.t = 1;
  for( char h : heurs ) {
   const auto st = check_dcr_spt( g , h , 0 , "DCR_SPT source == sink" );
   check( st == DCR::OK , "DCR_SPT source == sink: not OK" );
   }
  }

 // no path at all
 {
  Net g = base_path();
  g.sn[ 1 ] = 2; g.en[ 1 ] = 1;  // 2 -> 1 instead of 1 -> 2
  for( char h : heurs )
   check( check_dcr_spt( g , h , INF , "DCR_SPT no path" ) ==
          DCR::Infeasible , "DCR_SPT no path: not Infeasible" );
  }

 // the only path violates the deadline, even at full rate
 {
  Net g = base_path();
  g.deadline = 2.4;
  for( char h : heurs )
   check( check_dcr_spt( g , h , INF , "DCR_SPT deadline violated" ) ==
          DCR::Infeasible , "DCR_SPT deadline violated: not Infeasible" );
  }

 // the deadline is met with equality at full rate: the path is feasible,
 // with no slack left for either heuristic to reserve less
 {
  Net g = base_path();
  g.deadline = 2.5;
  const double opt = 2 * 1 + 2 * 3;
  for( char h : heurs ) {
   const auto st = check_dcr_spt( g , h , opt , "DCR_SPT deadline met "
                                  "with equality" );
   check( st == DCR::OK , std::string( "DCR_SPT deadline met with "
          "equality: ERA-" ) + ( h == '1' ? "I" : "H" ) + " says " +
          std::to_string( st ) + " instead of OK" );
   }
  }

 // a minimum rate above every capacity
 {
  Net g = base_path();
  g.rate = 3;
  for( char h : heurs )
   check( check_dcr_spt( g , h , INF , "DCR_SPT rate above capacity" ) ==
          DCR::Infeasible , "DCR_SPT rate above capacity: not Infeasible" );
  }

 // parallel arcs, a tie in the delay, and zero-cost arcs: 0 -> 1 twice with
 // the same capacity, one of cost 0 and one of cost 4, then 1 -> 2 of cost
 // 0; ERA-I prices both at full rate, and the cheaper one costs nothing
 {
  Net g;
  g.n = 3;
  g.arc( 0 , 1 , 2 , 4 ); g.arc( 0 , 1 , 2 , 0 ); g.arc( 1 , 2 , 4 , 0 );
  g.ndel.assign( 3 , 0 );
  g.s = 0; g.t = 2;
  g.burst = 1;
  g.deadline = 10;
  const double opt = dcr_optimum( g );
  check( opt == 0 , "DCR_SPT parallel arcs: optimum not 0" );
  for( char h : heurs )
   check_dcr_spt( g , h , opt , "DCR_SPT parallel arcs" );
  }

 // arcs closed with DCRcloseArcs(): the shortest-delay path 0 -> 2, of
 // capacity 8, is closed, and whatever is returned has to avoid it
 {
  Net g;
  g.n = 3;
  g.arc( 0 , 2 , 8 , 1 ); g.arc( 0 , 1 , 4 , 1 ); g.arc( 1 , 2 , 4 , 1 );
  g.ndel.assign( 3 , 0 );
  g.s = 0; g.t = 2;
  g.burst = 1;
  g.deadline = 10;
  for( char h : heurs ) {
   DCRData d;
   fill( d , g );
   DCR_SPT slv;
   slv.DCRloadProblem( 3 , 3 , 1 , &d.flow , d.links.data() ,
                       d.nodes.data() , g.MTU , DCR::SRP );
   slv.DCRsetHeur( h );
   int closed = 0;
   slv.DCRcloseArcs( &closed , 1 );
   const auto st = slv.DCRsolve();
   const std::string who = std::string( "DCR_SPT closed arc, ERA-" ) +
                           ( h == '1' ? "I" : "H" );
   check( st == DCR::OK , who + ": not OK" );
   if( st == DCR::OK ) {
    int X[ 2 ];
    double R[ 2 ];
    const int nh = slv.DCRgetUBSolPath( 0 , 0 , X , R );
    check( ( nh == 2 ) && ( X[ 0 ] == 2 ) && ( X[ 1 ] == 1 ) ,
           who + ": the path uses the closed arc" );
    check( slv.DCRgetObj() < INF , who + ": objective " +
           std::to_string( slv.DCRgetObj() ) );
    }
   }
  }

 // reloading: a feasible instance after an infeasible one on the same object
 {
  Net bad = base_path();
  bad.deadline = 1;
  Net good = base_path();
  DCRData db , dg;
  fill( db , bad );
  fill( dg , good );
  DCR_SPT slv;
  slv.DCRloadProblem( 3 , 2 , 1 , &db.flow , db.links.data() ,
                      db.nodes.data() , 1 , DCR::SRP );
  check( slv.DCRsolve() == DCR::Infeasible , "DCR_SPT reload: first" );
  slv.DCRloadProblem( 3 , 2 , 1 , &dg.flow , dg.links.data() ,
                      dg.nodes.data() , 1 , DCR::SRP );
  check( ( slv.DCRsolve() == DCR::OK ) && near( slv.DCRgetObj() , 8 ) ,
         "DCR_SPT reload: second" );
  }

 // what DCR_SPT does not support throws
 {
  Net g = base_path();
  DCRData d;
  fill( d , g );
  DCR_SPT slv;
  bool threw = false;
  try { slv.DCRloadProblem( 3 , 2 , 1 , &d.flow , d.links.data() ,
                            d.nodes.data() , 1 , DCR::WRT ); }
  catch( DCR::DCRException & ) { threw = true; }
  check( threw , "DCR_SPT WRT does not throw" );
  threw = false;
  try { slv.DCRsetHeur( '3' ); }
  catch( DCR::DCRException & ) { threw = true; }
  check( threw , "DCR_SPT heuristic 3 does not throw" );
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- DCRLagrangianSolver ---------------------------*/
/*--------------------------------------------------------------------------*/
/* Solves g with DCRLagrangianSolver for the given r_min and checks the two
 * sides: the Lagrangian value is not above the optimum of the problem it
 * relaxes (rates in [ r_min , cap ], burst / r_min), and the heuristic value
 * is the cost of the rates it returns, which meet the deadline and are not
 * below the optimum of the DCR problem on the same reduced graph (burst /
 * min r). If withupd, r_min is set by updrmin() before Solve(). Returns the
 * status. */

static DCRLagrangianSolver::LAGStatus check_lagr( const Net & g , double rmin ,
                                                  const std::string & what ,
                                                  bool withupd = false )
{
 DCRData d;
 fill( d , g );
 DCRLagrangianSolver slv;
 slv.LoadProblem( g.n , g.m() , d.flow , d.links.data() , d.nodes.data() ,
                  g.MTU , withupd ? rmin * 2 : rmin );
 if( withupd )
  slv.updrmin( rmin );
 slv.Solve();
 const auto st = slv.getStatus();

 double opt_lb = INF , opt_true = INF;
 for( const auto & P : all_paths( g , g.s , g.t , [ & ]( int a ) {
       return( g.cap[ a ] >= rmin ); } ) ) {
  opt_lb = std::min( opt_lb , path_opt_lb( g , P , rmin ) );
  opt_true = std::min( opt_true , path_opt_true( g , P , rmin ) );
  }

 if( opt_lb == INF ) {
  check( st == DCRLagrangianSolver::Infeasible , what + ": status " +
         std::to_string( st ) + " on an infeasible instance" );
  return( st );
  }

 check( st == DCRLagrangianSolver::OK , what + ": status " +
        std::to_string( st ) + " on a feasible instance" );
 if( st != DCRLagrangianSolver::OK )
  return( st );

 check( slv.getObjVal() <= opt_lb * ( 1 + 1e-7 ) + 1e-9 , what +
        ": Lagrangian value " + std::to_string( slv.getObjVal() ) +
        " above the optimum " + std::to_string( opt_lb ) );

 const double hv = slv.getHeurVal();
 check( hv < INF , what + ": no heuristic solution" );
 if( hv < INF ) {
  check( hv >= opt_true * ( 1 - 1e-7 ) - 1e-9 , what + ": heuristic value "
         + std::to_string( hv ) + " below the optimum " +
         std::to_string( opt_true ) );
  // the heuristic takes the burst term as burst / min r, which is not above
  // the burst / r_min of the relaxed problem: the two values are ordered
  // only if there is no burst
  if( g.burst == 0 )
   check( hv >= slv.getObjVal() * ( 1 - 1e-7 ) - 1e-9 , what +
          ": heuristic value below the Lagrangian one" );
  // the rates of the heuristic solution: a path meeting the deadline
  const auto HR = slv.getHeurRSOLS();
  Path P;
  std::vector< double > RP;
  int u = g.s;
  for( int k = 0 ; ( k < g.n ) && ( u != g.t ) ; ++k )
   for( int a = 0 ; a < g.m() ; ++a )
    if( ( g.sn[ a ] == u ) && ( HR[ a ] > 0 ) ) {
     P.push_back( a );
     RP.push_back( HR[ a ] );
     u = g.en[ a ];
     break;
     }
  check( is_path( g , P , g.s , g.t ) , what + ": heuristic rates are not "
         "an s-t path" );
  double c = 0;
  for( size_t k = 0 ; k < P.size() ; ++k )
   c += g.cost[ P[ k ] ] * RP[ k ];
  check( near( c , hv , 1e-7 ) , what + ": heuristic value " +
         std::to_string( hv ) + " is not the cost " + std::to_string( c ) +
         " of its rates" );
  check( path_delay( g , P , RP ) <= g.deadline * ( 1 + 1e-6 ) , what +
         ": heuristic rates violate the deadline" );
  }

 return( st );
 }

/*--------------------------------------------------------------------------*/
/// random instances, r_min at every capacity of the instance

static void test_lagrangian_random( void )
{
 std::mt19937 gen( 7 );
 int nok = 0 , ntot = 0;
 for( int k = 0 ; k < 150 ; ++k ) {
  Net g = random_net( gen , 5 , 9 );
  for( int a = 0 ; a < g.m() ; ++a )
   g.cost[ a ] += 1;  // positive costs: see test_lagrangian_edges()
  for( double rmin : { 1.0 , 2.0 , 4.0 } ) {
   const auto st = check_lagr( g , rmin , "Lagrangian random #" +
                               std::to_string( k ) + ", r_min " +
                               std::to_string( rmin ) , k % 2 );
   nok += ( st == DCRLagrangianSolver::OK );
   ++ntot;
   }
  }
 check( ( nok > ntot / 10 ) && ( nok < ntot ) , "Lagrangian random: " +
        std::to_string( nok ) + " feasible out of " + std::to_string( ntot ) );
 }

/*--------------------------------------------------------------------------*/
/// the edge cases of DCRLagrangianSolver

static void test_lagrangian_edges( void )
{
 // source equal to sink: the empty path, if burst / r_min meets the deadline
 {
  Net g = base_path();
  g.s = g.t = 1;
  check( check_lagr( g , 1 , "Lagrangian source == sink" ) ==
         DCRLagrangianSolver::OK , "Lagrangian source == sink: not OK" );
  }

 // no path at all
 {
  Net g = base_path();
  g.sn[ 1 ] = 2; g.en[ 1 ] = 1;
  check_lagr( g , 1 , "Lagrangian no path" );
  }

 // no path in the reduced graph: every capacity below r_min
 check_lagr( base_path() , 3 , "Lagrangian r_min above capacity" );

 // the only path violates the deadline
 {
  Net g = base_path();
  g.deadline = 2.4;
  check_lagr( g , 2 , "Lagrangian deadline violated" );
  }

 // the deadline met with equality at full rate, r_min = capacity
 {
  Net g = base_path();
  g.deadline = 2.5;
  check_lagr( g , 2 , "Lagrangian deadline met with equality" );
  }

 // a loose deadline: lambda = 0 is optimal, every rate at r_min
 {
  Net g = base_path();
  g.deadline = 100;
  DCRData d;
  fill( d , g );
  DCRLagrangianSolver slv;
  slv.LoadProblem( 3 , 2 , d.flow , d.links.data() , d.nodes.data() , 1 ,
                   0.5 );
  slv.Solve();
  check( ( slv.getStatus() == DCRLagrangianSolver::OK ) &&
         near( slv.getObjVal() , 2 ) && near( slv.getHeurVal() , 2 ) &&
         ( slv.getLambda() == 0 ) , "Lagrangian loose deadline" );
  }

 // a deadline that binds, so that lambda > 0 at the optimum
 {
  Net g = base_path();
  g.deadline = 4;
  check_lagr( g , 1 , "Lagrangian binding deadline" );
  check_lagr( g , 1 , "Lagrangian binding deadline, updrmin()" , true );
  }

 // zero-cost arcs: at lambda = 0 any rate is as cheap on them, and the
 // path through them has to be found all the same
 {
  Net g = base_path();
  g.cost[ 0 ] = 0;
  check_lagr( g , 1 , "Lagrangian zero-cost arc, loose deadline" );
  g.deadline = 4;
  check_lagr( g , 1 , "Lagrangian zero-cost arc, binding deadline" );
  g.cost[ 1 ] = 0;
  check_lagr( g , 1 , "Lagrangian all arcs of zero cost" );
  }

 // parallel arcs and a tie: two arcs 0 -> 1 of the same data
 {
  Net g = base_path();
  g.arc( 0 , 1 , 2 , 1 );
  g.deadline = 4;
  check_lagr( g , 1 , "Lagrangian parallel arcs" );
  }

 // closing and reopening arcs, and changing r_min, then solving again
 {
  Net g;
  g.n = 3;
  g.arc( 0 , 2 , 8 , 3 ); g.arc( 0 , 1 , 4 , 1 ); g.arc( 1 , 2 , 4 , 1 );
  g.ndel.assign( 3 , 0 );
  g.s = 0; g.t = 2;
  g.burst = 1;
  g.deadline = 10;
  DCRData d;
  fill( d , g );
  DCRLagrangianSolver slv;
  slv.LoadProblem( 3 , 3 , d.flow , d.links.data() , d.nodes.data() , 1 ,
                   1 );
  slv.Solve();
  check( near( slv.getHeurVal() , 2 ) , "Lagrangian before closing: " +
         std::to_string( slv.getHeurVal() ) );
  slv.closeArcs( { 1 } , 1 );             // 0 -> 2 alone, at r_min 2
  slv.updrmin( 2 );
  slv.Solve();
  check( ( slv.getStatus() == DCRLagrangianSolver::OK ) &&
         near( slv.getHeurVal() , 6 ) , "Lagrangian after closing: " +
         std::to_string( slv.getHeurVal() ) );
  int arc = 1;
  slv.openArcs( &arc , 1 );
  slv.updrmin( 1 );
  slv.Solve();
  check( near( slv.getHeurVal() , 2 ) , "Lagrangian after reopening: " +
         std::to_string( slv.getHeurVal() ) );
  slv.updrmin( 5 );                       // 0 -> 2 alone again
  slv.Solve();
  check( ( slv.getStatus() == DCRLagrangianSolver::OK ) &&
         near( slv.getHeurVal() , 15 ) , "Lagrangian r_min 5: " +
         std::to_string( slv.getHeurVal() ) );
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- BenBound --------------------------------*/
/*--------------------------------------------------------------------------*/
/* A second Solve() on the instance loaded starts the search anew: without
 * cuts it gives the result of the first one, and with the cuts of the first
 * one [see BenBound::seedCuts()] a lower bound that is still not above the
 * optimum. */

static void test_benbound_resolve( void )
{
 std::mt19937 gen( 11 );
 int nok = 0;
 for( int k = 0 ; k < 200 ; ++k ) {
  Net g = random_net( gen , 5 , 9 );
  for( int a = 0 ; a < g.m() ; ++a )
   g.cost[ a ] += 1;  // positive costs: see test_lagrangian_edges()
  const double opt = dcr_optimum( g );
  if( opt == INF )
   continue;

  DCRData d;
  fill( d , g );
  BenBound bb;
  bb.LoadProblem( g.n , g.m() , d.flow , d.links , d.nodes , g.MTU );
  bb.Solve();
  if( bb.getStat() != BenBound::OK )
   continue;
  ++nok;

  const std::string what = "BenBound random #" + std::to_string( k );
  const double lb = bb.getLB() , ub = bb.getUB();
  const int it = bb.getNumIterationBender();
  check( lb <= opt * ( 1 + 1e-7 ) + 1e-9 , what + ": lower bound " +
         std::to_string( lb ) + " above the optimum " +
         std::to_string( opt ) );
  const auto mem = bb.getCutMemory();

  bb.Solve();
  check( ( bb.getLB() == lb ) && ( bb.getUB() == ub ) &&
         ( bb.getNumIterationBender() == it ) , what + ": the second "
         "Solve() gives [ " + std::to_string( bb.getLB() ) + " , " +
         std::to_string( bb.getUB() ) + " ] in " +
         std::to_string( bb.getNumIterationBender() ) + " iterations, the "
         "first [ " + std::to_string( lb ) + " , " + std::to_string( ub ) +
         " ] in " + std::to_string( it ) );

  if( bb.seedCuts( mem ) ) {
   bb.Solve();
   check( bb.getLB() <= opt * ( 1 + 1e-7 ) + 1e-9 , what + ": lower bound "
          + std::to_string( bb.getLB() ) + " above the optimum " +
          std::to_string( opt ) + " with the cuts of the first Solve()" );
   }
  }
 check( nok > 20 , "BenBound random: " + std::to_string( nok ) +
        " instances solved" );
 }

/*--------------------------------------------------------------------------*/
/* After every split the partition of the range of r_min is sorted: a split
 * hands its left cut to the subintervals before it in Q and its right cut to
 * those after it, which is right only if they lie to its left and to its
 * right [see BenBound::setCheckPartition()]. The bounds are on the two sides
 * of the optimum. */

static void test_benbound_partition( void )
{
 std::mt19937 gen( 11 );
 int nok = 0;
 for( int k = 0 ; k < 600 ; ++k ) {
  Net g = random_net( gen , 5 , 9 + 3 * ( k % 3 ) );
  for( int a = 0 ; a < g.m() ; ++a )
   g.cost[ a ] += 1;  // positive costs: see test_lagrangian_edges()
  const double opt = dcr_optimum( g );
  if( opt == INF )
   continue;

  DCRData d;
  fill( d , g );
  BenBound bb;
  bb.setCheckPartition( true );
  bb.LoadProblem( g.n , g.m() , d.flow , d.links , d.nodes , g.MTU );
  bb.Solve();
  if( bb.getStat() != BenBound::OK )
   continue;
  ++nok;
  check( bb.getUnsortedSplits() == 0 , "BenBound partition #" +
         std::to_string( k ) + ": " + std::to_string( bb.getUnsortedSplits() )
         + " splits leave Q unsorted" );
  check( bb.getLB() <= opt * ( 1 + 1e-7 ) + 1e-9 , "BenBound partition #"
         + std::to_string( k ) + ": lower bound " +
         std::to_string( bb.getLB() ) + " above the optimum " +
         std::to_string( opt ) );
  check( bb.getUB() >= opt * ( 1 - 1e-7 ) - 1e-9 , "BenBound partition #"
         + std::to_string( k ) + ": upper bound " +
         std::to_string( bb.getUB() ) + " below the optimum " +
         std::to_string( opt ) );
  }
 check( nok > 100 , "BenBound partition: " + std::to_string( nok ) +
        " instances solved" );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- SingleFlowDCRBlock ---------------------------*/
/*--------------------------------------------------------------------------*/
/// loads g into blk, with its source and sink

static void load( SingleFlowDCRBlock & blk , const Net & g )
{
 Block::Subset sn( g.m() ) , en( g.m() );
 for( int a = 0 ; a < g.m() ; ++a ) {
  sn[ a ] = g.sn[ a ] + 1;
  en[ a ] = g.en[ a ] + 1;
  }
 blk.load( g.n , g.m() , sn , en , g.cap , g.cost , g.ndel , g.ldel ,
           g.burst , g.deadline , g.MTU , g.rate );
 blk.chg_st( g.s , g.t );
 }

/*--------------------------------------------------------------------------*/
/// the feasibility of given solutions, the deadline met with equality

static void test_block_feasibility( void )
{
 // 0 -> 1 -> 2 and 0 -> 2
 Net g = base_path();
 g.arc( 0 , 2 , 1 , 1 );
 g.rate = 1;
 g.deadline = 2.5;  // met with equality by 0 -> 1 -> 2 at full rate
 SingleFlowDCRBlock blk;
 load( blk , g );

 const std::vector< double > X = { 1 , 1 , 0 } , R = { 2 , 2 , 0 };
 check( blk.flow_feasible( 0 , X ) , "Block flow_feasible() of a path" );
 check( blk.bound_feasible( 0 , X , R ) , "Block bound_feasible()" );
 check( blk.link_feasible( 0 , X , R ) , "Block link_feasible()" );
 check( blk.delay_feasible( 0 , X , R ) , "Block delay_feasible() with "
        "equality" );

 blk.set_x( X.begin() );
 blk.set_r( R.begin() );
 check( blk.is_feasible() , "Block is_feasible() of the path" );
 auto sol = blk.get_Solution( nullptr , false );
 check( blk.is_sol_feasible( sol ) , "Block is_sol_feasible() of the path" );
 delete sol;

 // a little less than the capacity on one arc: the deadline is violated
 const std::vector< double > R2 = { 2 , 1.99 , 0 };
 check( ! blk.delay_feasible( 0 , X , R2 ) , "Block delay_feasible() over "
        "the deadline" );
 check( blk.delay_feasible( 0.01 , X , R2 ) , "Block delay_feasible() "
        "within the tolerance" );

 // over the capacity, under rho, not a path, a rate on an unused arc
 check( ! blk.bound_feasible( 0 , X , { 2 , 3 , 0 } ) ,
        "Block bound_feasible() over the capacity" );
 check( ! blk.link_feasible( 0 , X , { 2 , 0.5 , 0 } ) ,
        "Block link_feasible() under rho" );
 check( ! blk.flow_feasible( 0 , { 1 , 0 , 0 } ) ,
        "Block flow_feasible() of half a path" );
 check( ! blk.link_feasible( 0 , X , { 2 , 2 , 1 } ) ,
        "Block link_feasible() with a rate on an unused arc" );

 // the other path, of one hop of capacity 1: 1 + 1 + burst 1 = 3 > 2.5
 check( ! blk.delay_feasible( 0 , { 0 , 0 , 1 } , { 0 , 0 , 1 } ) ,
        "Block delay_feasible() of the slow path" );
 }

/*--------------------------------------------------------------------------*/
/// load() with the optional data left empty, as its documentation allows

static void test_block_defaults( void )
{
 SingleFlowDCRBlock blk;
 const Block::Subset sn = { 1 , 2 } , en = { 2 , 3 };
 blk.load( 3 , 2 , sn , en );
 check( ( blk.get_NNodes() == 3 ) && ( blk.get_NArcs() == 2 ) ,
        "Block defaults: sizes" );
 check( blk.get_U().empty() && ( blk.get_U( 1 ) == Inf< double >() ) ,
        "Block defaults: capacities not infinite" );
 check( ( blk.get_C( 0 ) == 0 ) && ( blk.get_C( 1 ) == 0 ) ,
        "Block defaults: costs not 0" );
 check( blk.get_NodeDelays().empty() && blk.get_LinkDelays().empty() ,
        "Block defaults: delays not empty" );

 // a capacity given to an arc of a Block whose capacities are all infinite
 blk.chg_ucap( 3 , 0 );
 check( ( blk.get_U( 0 ) == 3 ) && ( blk.get_U( 1 ) == Inf< double >() ) ,
        "Block chg_ucap() on infinite capacities: U[ 0 ] = " +
        std::to_string( blk.get_U( 0 ) ) );
 }

/*--------------------------------------------------------------------------*/
/// entry i of a vector of delays, empty meaning all 0

static double delay_of( const std::vector< double > & d , Block::Index i )
{
 return( d.empty() ? 0 : d[ i ] );
 }

/*--------------------------------------------------------------------------*/
/// the data of two Blocks are the same

static bool same_data( const SingleFlowDCRBlock & a ,
                       const SingleFlowDCRBlock & b )
{
 if( ( a.get_NNodes() != b.get_NNodes() ) ||
     ( a.get_NArcs() != b.get_NArcs() ) )
  return( false );
 for( Block::Index i = 0 ; i < a.get_NArcs() ; ++i )
  if( ( a.get_SN( i ) != b.get_SN( i ) ) || ( a.get_EN( i ) != b.get_EN( i ) )
      || ( a.get_U( i ) != b.get_U( i ) ) || ( a.get_C( i ) != b.get_C( i ) )
      || ( delay_of( a.get_LinkDelays() , i ) !=
           delay_of( b.get_LinkDelays() , i ) ) )
   return( false );
 for( Block::Index i = 0 ; i < a.get_NNodes() ; ++i )
  if( ( a.get_B( i ) != b.get_B( i ) ) ||
      ( delay_of( a.get_NodeDelays() , i ) !=
        delay_of( b.get_NodeDelays() , i ) ) )
   return( false );
 return( ( a.get_FlowBurst() == b.get_FlowBurst() ) &&
         ( a.get_FlowDeadline() == b.get_FlowDeadline() ) &&
         ( a.get_MTU() == b.get_MTU() ) && ( a.get_rho() == b.get_rho() ) );
 }

/*--------------------------------------------------------------------------*/
/// the netCDF round trip, and a deserialize() over a loaded Block

static void test_block_serialize( void )
{
 const std::string file = "SingleFlowDCRBlock_unit_test.nc4";

 std::mt19937 gen( 11 );
 for( int k = 0 ; k < 5 ; ++k ) {
  Net g = random_net( gen , 6 , 10 );
  if( g.m() == 0 )
   g.arc( 0 , g.n - 1 , 1 , 1 );
  if( k == 1 )   // all capacities infinite: U is not written
   g.cap.assign( g.m() , Inf< double >() );
  if( k == 2 ) { // no delays: they are not written
   g.ldel.assign( g.m() , 0 );
   g.ndel.assign( g.n , 0 );
   }
  SingleFlowDCRBlock blk;
  load( blk , g );
  blk.Block::serialize( file , eBlockFile );
  auto copy = dynamic_cast< SingleFlowDCRBlock * >(
   Block::deserialize( file ) );
  check( copy != nullptr , "Block round trip #" + std::to_string( k ) +
         ": not a SingleFlowDCRBlock" );
  if( copy ) {
   check( same_data( blk , *copy ) , "Block round trip #" +
          std::to_string( k ) + ": data differ" );
   check( blk.is_feasible_instance() == copy->is_feasible_instance() ,
          "Block round trip #" + std::to_string( k ) + ": feasibility" );
   delete copy;
   }
  }

 // a file with no delays, read into a Block that had them
 {
  Net g = base_path();
  g.ldel.clear();
  g.ndel.clear();
  SingleFlowDCRBlock blk;
  load( blk , g );
  blk.Block::serialize( file , eBlockFile );

  g.ldel = { 0.5 , 0.25 };
  g.ndel = { 0.125 , 0 , 0 };
  SingleFlowDCRBlock old;
  load( old , g );
  {
   netCDF::NcFile f( file , netCDF::NcFile::read );
   old.deserialize( f.getGroup( "Block_0" ) );
   }
  check( same_data( blk , old ) , "Block deserialize() over a loaded Block "
         "keeps its delays" );
  }

 std::remove( file.c_str() );
 }

/*--------------------------------------------------------------------------*/
/// is_feasible_instance() against the enumeration, on random instances

static void test_block_feasible_instance( void )
{
 std::mt19937 gen( 5 );
 for( int k = 0 ; k < 200 ; ++k ) {
  const Net g = random_net( gen , 5 , 9 );
  SingleFlowDCRBlock blk;
  load( blk , g );
  bool feasible = false;
  for( const auto & P : all_paths( g , g.s , g.t ) )
   feasible = feasible || full_feasible( g , P );
  check( blk.is_feasible_instance() == feasible , "Block "
         "is_feasible_instance() #" + std::to_string( k ) + " says " +
         ( feasible ? "infeasible" : "feasible" ) );
  }

 // the only path meeting the deadline goes through a closed arc
 Net g;
 g.n = 3;
 g.arc( 0 , 2 , 8 , 1 ); g.arc( 0 , 1 , 1 , 1 ); g.arc( 1 , 2 , 1 , 1 );
 g.ndel.assign( 3 , 0 );
 g.s = 0; g.t = 2;
 g.deadline = 1;   // 0 -> 2 takes 0.25, 0 -> 1 -> 2 takes 4
 SingleFlowDCRBlock blk;
 load( blk , g );
 check( blk.is_feasible_instance() , "Block is_feasible_instance() before "
        "closing" );
 blk.close_arc( 0 );
 check( ! blk.is_feasible_instance() , "Block is_feasible_instance() with "
        "the only feasible path closed" );
 blk.open_arc( 0 );
 check( blk.is_feasible_instance() , "Block is_feasible_instance() after "
        "reopening" );
 }

/*--------------------------------------------------------------------------*/
/* A Solver that counts the physical Modification it receives, by type,
 * keeps the or of what those of each type say they change [see
 * Modification::changes()], and solves the SingleFlowDCRBlock again with
 * ERA-I on its current data, the closed arcs left out. */

class ERAITestSolver : public Solver
{
 public:

 int count[ 5 ] = { 0 , 0 , 0 , 0 , 0 };  // per SingleFlowDCRBlockMod type
 Modification::ModConcern said[ 5 ] = { 0 , 0 , 0 , 0 , 0 };  // the same
 double value = INF;                      // the cost ERA-I finds

 int compute( bool changedvars = true ) override {
  for( ; ! v_mod.empty() ; v_mod.pop_front() )
   if( auto dm = std::dynamic_pointer_cast< const SingleFlowDCRBlockMod >(
        v_mod.front() ) )
   {
    ++count[ dm->type() ];
    said[ dm->type() ] |= dm->changes();
    }

  auto blk = static_cast< SingleFlowDCRBlock * >( f_Block );
  Net g;
  g.n = blk->get_NNodes();
  for( Block::Index a = 0 ; a < blk->get_NArcs() ; ++a )
   if( ! blk->is_closed( a ) )
    g.arc( blk->get_SN( a ) - 1 , blk->get_EN( a ) - 1 , blk->get_U( a ) ,
           blk->get_C( a ) );
  g.ndel.assign( g.n , 0 );
  for( int i = 0 ; i < g.n ; ++i ) {
   if( blk->get_B( i ) < 0 ) g.s = i;
   if( blk->get_B( i ) > 0 ) g.t = i;
   }
  g.MTU = blk->get_MTU();
  g.burst = blk->get_FlowBurst();
  g.deadline = blk->get_FlowDeadline();
  g.rate = blk->get_rho();
  DCRData d;
  fill( d , g );
  DCR_SPT slv;
  slv.DCRloadProblem( g.n , g.m() , 1 , &d.flow , d.links.data() ,
                      d.nodes.data() , g.MTU , DCR::SRP );
  slv.DCRsetHeur( '1' );
  const bool ok = ( slv.DCRsolve() == DCR::OK );
  value = ok ? slv.DCRgetObj() : INF;
  return( ok ? int( kOK ) : int( kInfeasible ) );
  }

 void get_var_solution( Configuration * solc = nullptr ) override {}

 private:

 const std::string & private_name( void ) const override {
  static const std::string name = "ERAITestSolver";
  return( name );
  }
 };

/*--------------------------------------------------------------------------*/
/// what a SingleFlowDCRBlockMod of type t has to say it changes, written
/// from what the change does to the model: the costs are the Objective, the
/// capacities and the deficits the Constraint, opening an arc enlarges the
/// feasible region and closing it shrinks it

static Modification::ModConcern expected_changes( int t )
{
 using M = Modification;
 switch( t ) {
  case( SingleFlowDCRBlockMod::eChgCost ):
   return( M::eModPhys | M::eModObj | M::eObjUp | M::eObjDown );
  case( SingleFlowDCRBlockMod::eOpenArc ):
   return( M::eModPhys | M::eModCnsSide | M::eRegnGrow );
  case( SingleFlowDCRBlockMod::eCloseArc ):
   return( M::eModPhys | M::eModCnsSide | M::eRegnShrink );
  default:
   return( M::eModPhys | M::eModCnsSide | M::eModCnsCoef | M::eRegnGrow |
           M::eRegnShrink );
  }
 }

/*--------------------------------------------------------------------------*/
/* The changes of the SingleFlowDCRBlock, each issuing its physical
 * Modification, seen by the Solver attached to it when it solves again,
 * which also checks what the Modification say they change.
 * The instance: 0 -> 3 (capacity 8, cost 1), the fastest, and 0 -> 1 -> 3
 * and 0 -> 2 -> 3 (capacity 4, cost 1 each), which ERA-I prices at full
 * rate: 8 the first, 8 each of the other two. ERA-I takes, among the paths
 * of least delay for each candidate r_min, the cheapest one. */

static void test_objective_cost_mapping( void )
{
 Net g; g.n=3;g.s=0;g.t=2;g.rate=1;g.burst=1;g.deadline=100;
 g.ndel.assign(3,0);g.arc(0,1,8,1);g.arc(1,2,8,2);g.arc(0,2,8,3);
 SingleFlowDCRBlock block;load(block,g);
 block.generate_abstract_variables();block.generate_objective();
 auto function=dynamic_cast<LinearFunction *>(
  dynamic_cast<FRealObjective *>(block.get_objective())->get_function());
 function->add_variable(block.i2p_x(0),-5,eModBlck);
 // The routing coefficient is outside the physical rate-cost vector.
 function->modify_coefficients({7,-4},Block::Subset{0,3},true,eModBlck);
 check(block.get_C(0)==7 && block.get_C(1)==2 && block.get_C(2)==3 &&
       block.get_x_obj_coeff(0)==-4,"mixed Objective subset corrupts rate costs");
 function->modify_coefficients({11,12,13,-8},Block::Range(0,4),eModBlck);
 check(block.get_C(0)==11 && block.get_C(1)==12 && block.get_C(2)==13 &&
       block.get_x_obj_coeff(0)==-8,"mixed Objective range corrupts rate costs");
 function->modify_coefficient(3,-9,eModBlck);
 check(block.get_C(0)==11 && block.get_C(2)==13 && block.get_x_obj_coeff(0)==-9,
       "routing-only Objective update changes physical rate costs");
 // Exercise identity mapping when rate variables no longer lead the
 // Objective, in the order of the physical arcs.
 function->remove_variables(Block::Range(0,4),eNoBlck);
 function->add_variables({{block.i2p_r(2),13},{block.i2p_x(0),-9},
                          {block.i2p_r(0),11},{block.i2p_r(1),12}},eNoBlck);
 function->modify_coefficients({17,-6,19},Block::Subset{0,1,2},true,eModBlck);
 check(block.get_C(0)==19 && block.get_C(1)==12 && block.get_C(2)==17 &&
       block.get_x_obj_coeff(0)==-6,"reordered Objective positions treated as arcs");
 block.chg_cost(23,0,eModBlck);
 check(function->get_coefficient(2)==23 && function->get_coefficient(0)==17 &&
       block.get_x_obj_coeff(0)==-6,"physical scalar cost updates the wrong variable");
 block.chg_costs(SingleFlowDCRBlock::Vec_double{29,31},Block::Range(0,2),eModBlck);
 check(function->get_coefficient(2)==29 && function->get_coefficient(3)==31,
       "physical cost range fails on reordered Objective");
 block.chg_costs(SingleFlowDCRBlock::Vec_double{37,41},Block::Subset{2,0},false,eModBlck);
 check(function->get_coefficient(0)==37 && function->get_coefficient(2)==41 &&
       block.get_x_obj_coeff(0)==-6,"physical cost subset fails on reordered Objective");
 bool rejected=false;
 try {block.chg_costs(SingleFlowDCRBlock::Vec_double{1},Block::Subset{3},true);}
 catch(const std::invalid_argument &) {rejected=true;}
 check(rejected,"out-of-range physical cost subset is accepted");
}

static void test_block_modifications( void )
{
 for( int type = SingleFlowDCRBlockMod::eChgCost ;
      type <= SingleFlowDCRBlockMod::eCloseArc ; ++type ) {
  SingleFlowDCRBlockMod mod( nullptr , type );
  const Modification & base = mod;
  check( base.changes() == SingleFlowDCRBlockMod::changes_of( type ) ,
         "Block Mod: stored concern differs from physical modification type" );
  mod.set_changes( Modification::ePhysObj );
  check( mod.changes() == base.changes() &&
         base.changes() == Modification::ePhysObj ,
         "Block Mod: changes() hides the base accessor" );
 }

 Net g;
 g.n = 4;
 g.arc( 0 , 3 , 8 , 1 );
 g.arc( 0 , 1 , 4 , 1 ); g.arc( 1 , 3 , 4 , 1 );
 g.arc( 0 , 2 , 4 , 1 ); g.arc( 2 , 3 , 4 , 1 );
 g.ndel.assign( 4 , 0 );
 g.s = 0; g.t = 3;
 g.burst = 1;
 g.deadline = 10;
 SingleFlowDCRBlock blk;
 load( blk , g );

 ERAITestSolver slv;
 blk.register_Solver( &slv );
 slv.compute();
 check( near( slv.value , 8 ) , "Block Mod: initial value " +
        std::to_string( slv.value ) );

 blk.chg_cost( 3 , 0 );                   // 0 -> 3 costs 24
 slv.compute();
 check( slv.count[ SingleFlowDCRBlockMod::eChgCost ] == 1 ,
        "Block Mod: chg_cost() issues no eChgCost" );
 check( near( slv.value , 24 ) , "Block Mod: value after chg_cost() " +
        std::to_string( slv.value ) );

 blk.close_arc( 0 );                      // 0 -> 1 -> 3 or 0 -> 2 -> 3
 slv.compute();
 check( slv.count[ SingleFlowDCRBlockMod::eCloseArc ] == 1 ,
        "Block Mod: close_arc() issues no eCloseArc" );
 check( near( slv.value , 8 ) , "Block Mod: value after close_arc() " +
        std::to_string( slv.value ) );

 blk.open_arc( 0 );
 slv.compute();
 check( slv.count[ SingleFlowDCRBlockMod::eOpenArc ] == 1 ,
        "Block Mod: open_arc() issues no eOpenArc" );
 check( near( slv.value , 24 ) , "Block Mod: value after open_arc() " +
        std::to_string( slv.value ) );

 // 0 -> 1 -> 3 at capacity 32 becomes the fastest, at 64 in all
 const std::vector< double > caps = { 32 , 32 };
 blk.chg_ucaps( Block::MF_dbl_sp( caps ) , Block::Range( 1 , 3 ) );
 slv.compute();
 check( slv.count[ SingleFlowDCRBlockMod::eChgCaps ] == 1 ,
        "Block Mod: chg_ucaps() issues no eChgCaps" );
 check( near( slv.value , 64 ) , "Block Mod: value after chg_ucaps() " +
        std::to_string( slv.value ) );

 blk.chg_st( 1 , 3 );                     // from node 1: 1 -> 3 alone
 slv.compute();
 check( slv.count[ SingleFlowDCRBlockMod::eChgDfct ] > 0 ,
        "Block Mod: chg_st() issues no eChgDfct" );
 check( near( slv.value , 32 ) , "Block Mod: value after chg_st() " +
        std::to_string( slv.value ) );

 blk.chg_st( 3 , 0 );                     // no path back
 check( slv.compute() == Solver::kInfeasible , "Block Mod: no path back" );

 for( int t = 0 ; t < 5 ; ++t )
  check( slv.said[ t ] == expected_changes( t ) , "Block Mod: the type " +
         std::to_string( t ) + " says it changes " +
         std::to_string( slv.said[ t ] ) + " instead of " +
         std::to_string( expected_changes( t ) ) );

 blk.unregister_Solver( &slv );
 }

/*--------------------------------------------------------------------------*/
/// fixing a flow Variable is closing the arc, and only that

static void test_block_fixing( void )
{
 Net g;
 g.n = 2;
 g.arc( 0 , 1 , 8 , 1 );
 g.arc( 0 , 1 , 4 , 1 );
 g.ndel.assign( 2 , 0 );
 g.s = 0; g.t = 1;
 g.burst = 1;
 g.deadline = 10;
 SingleFlowDCRBlock blk;
 load( blk , g );
 blk.generate_abstract_variables();
 auto x0 = blk.i2p_x( 0 );

 x0->set_value( 0 );
 x0->is_fixed( true );
 check( blk.is_closed( 0 ) , "Block fixing: fixed at 0, closed" );
 x0->is_fixed( false );
 check( ! blk.is_closed( 0 ) , "Block fixing: unfixed, open" );

 bool refused = false;
 x0->set_value( 1 );
 try { x0->is_fixed( true ); }
 catch( std::invalid_argument & ) { refused = true; }
 check( refused , "Block fixing: fixed at 1, refused" );
 x0->is_fixed( false );
 }

/*--------------------------------------------------------------------------*/
/// SingleFlowDCRBlockChange: closing, opening, undo, netCDF round trip

static void test_block_change( void )
{
 Net g = base_path();
 g.arc( 0 , 2 , 1 , 1 );
 SingleFlowDCRBlock blk;
 load( blk , g );
 blk.generate_abstract_variables();

 SingleFlowDCRBlockChange close( SingleFlowDCRBlockChange::eCloseArc , 2 );
 auto undo = close.apply( &blk , true );
 check( blk.is_closed( 2 ) , "Change: the arc is not closed" );
 check( undo != nullptr , "Change: no undo" );

 // closing it again does nothing, and its undo leaves it closed
 auto undo2 = close.apply( &blk , true );
 check( blk.is_closed( 2 ) , "Change: closing twice opened the arc" );
 delete( undo2->apply( &blk ) );
 check( blk.is_closed( 2 ) , "Change: the undo of a second closing "
        "opened the arc" );
 delete undo2;

 delete( undo->apply( &blk ) );
 check( ! blk.is_closed( 2 ) , "Change: the undo did not open the arc" );
 delete undo;

 bool refused = false;
 SingleFlowDCRBlockChange bad( SingleFlowDCRBlockChange::eCloseArc , 3 );
 try { bad.apply( &blk ); }
 catch( std::invalid_argument & ) { refused = true; }
 check( refused , "Change: an arc out of range was not refused" );

 const std::string file = "SingleFlowDCRBlockChange_unit_test.nc4";
 {
  netCDF::NcFile f( file , netCDF::NcFile::replace );
  SingleFlowDCRBlockChange open( SingleFlowDCRBlockChange::eOpenArc , 1 );
  open.serialize( f );
  }
 {
  netCDF::NcFile f( file , netCDF::NcFile::read );
  SingleFlowDCRBlockChange copy;
  copy.deserialize( f );
  check( ( copy.type() == SingleFlowDCRBlockChange::eOpenArc ) &&
         ( copy.arc() == 1 ) , "Change: the netCDF round trip differs" );
  }
 std::remove( file.c_str() );
 }

/*--------------------------------------------------------------------------*/
/// SFDCRBRelaxationSolver: the arcs it closes, its infeasible nodes, undo

class InspectRelaxation : public SFDCRBRelaxationSolver {
public:
 auto master_signature() const {
  std::vector<std::tuple<double,double,double,double,bool,const void *,const void *>> result;
  for(const auto & p:certified_partition())result.emplace_back(p.a,p.b,p.lb,p.arg,p.fathomed,p.cuts.get(),p.sample.get());
  return result;
 }
 std::size_t master_samples() const {
  return std::count_if(certified_partition().begin(),certified_partition().end(),[](const auto & p){return bool(p.sample);});
 }
 std::size_t master_retired() const {
  return std::count_if(certified_partition().begin(),certified_partition().end(),[](const auto & p){return p.fathomed;});
 }
 auto master_cut_head() const {
  return certified_partition().empty()?std::shared_ptr<const DCRAffineMaster::Pool>{}:certified_partition().front().cuts;
 }
 bool has_master_cut(const std::shared_ptr<const DCRAffineMaster::Pool> & cut) const {
  for(const auto & leaf:certified_partition())for(auto p=leaf.cuts;p;p=p->parent)if(p==cut)return true;
  return false;
 }
 bool closed(Index a) {return arc_closed(a);}
 bool has_branch_witness() const { return( branch_result().available ); }
 bool has_fresh_instance() const { return( f_instance_fresh ); }
 bool allows_pair() { return path_pair_legal(); }
 bool usable_pair() { return has_usable_path_pair(); }
 bool pair_rollback_test() {
  BenBound::BranchPaths good;good.available=true;good.plus={0,1};good.minus={2};
  if(!select_branch_pair(good))return false;
  good.plus={-1};return !select_branch_pair(good) && has_usable_path_pair();
 }
 bool infer_routing(std::vector<bool> & routing) {
  return infer_fixed_routing(routing)!=RoutingFix::None;
 }
 bool propagate() { return propagate_routing(); }
 bool effective_required(Index a) const { return arc_implied_used(a); }
 bool effective_closed(Index a) { return arc_closed(a); }
 bool valid_routing(const SingleFlowDCRBlock::Vec_double & x) {return routing_is_path(x);}
 bool interrupt_polish() {
  DCRDeadline expired(0);setDeadline(&expired);
  try { polish_solution(); }
  catch(const DCRDeadline::Expired &) {setDeadline(nullptr);return true;}
  setDeadline(nullptr);return false;
 }
 void set_pair(std::vector<int> plus,std::vector<int> minus) {
  v_branch_plus=std::move(plus);v_branch_minus=std::move(minus);
 }
 double certificate() const { return( f_cert ); }
 void weaken_certificate(double bound) { f_cert=std::min(f_cert,bound); }
 double original( double value ) const { return( original_bound( value ) ); }
 double internal( double value ) const { return( internal_bound( value ) ); }
};

static void test_rabax_negative_cycles()
{
 // A beneficial disconnected circulation belongs to the old binary-flow
 // model, but is not a routing of the PDF's single-simple-path problem.
 Net g;g.n=4;g.s=0;g.t=1;g.rate=1;g.burst=1;g.deadline=100;
 g.ndel.assign(4,0);g.arc(0,1,8,1);g.arc(2,3,8,1);g.arc(3,2,8,1);
 SingleFlowDCRBlock blk;load(blk,g);blk.generate_abstract_variables();blk.generate_objective();
 auto fn=dynamic_cast<LinearFunction *>(dynamic_cast<FRealObjective *>(blk.get_objective())->get_function());
 fn->add_variable(blk.i2p_x(1),-10);fn->add_variable(blk.i2p_x(2),-10);
 const std::string file="rabax-xcost-roundtrip.nc4";
 {netCDF::NcFile out(file,netCDF::NcFile::replace);blk.serialize(out);}
 {netCDF::NcFile in(file,netCDF::NcFile::read);SingleFlowDCRBlock copy;copy.deserialize(in);
  check(copy.get_x_obj_coeff(1)==-10 && copy.get_x_obj_coeff(2)==-10,
        "RaBAX paths: netCDF lost signed fixed costs");}
 std::remove(file.c_str());
 InspectRelaxation rs;blk.register_Solver(&rs);
 bool rejected=false;try {rs.set_par(rs.intRoutingFallback,1);}
 catch(const std::invalid_argument &) {rejected=true;}
 check(rejected && rs.get_int_par(rs.intRoutingFallback)==0 &&
       rs.get_dflt_int_par(rs.intRoutingFallback)==0,
       "RaBAX paths: binary equality fallback can still be enabled");
 check(rs.compute()==Solver::kOK && near(rs.get_true_ub(),1) && rs.get_lb()<=1 &&
       1-rs.get_lb()<=1e-6,"RaBAX paths: accepted a beneficial disconnected cycle");
 SingleFlowDCRBlock::Vec_double cycle{1,1,1};
 check(!blk.flow_feasible(0,cycle) && !rs.valid_routing(cycle),
       "RaBAX paths: Block or incumbent checker accepts a circulation");
 check(!std::isfinite(rs.internal(-17)),"RaBAX paths: inverted a lossy bound correction");
 blk.unregister_Solver(&rs);
}

static void test_block_path_domain()
{
 Net g;g.n=4;g.s=0;g.t=1;g.rate=1;g.burst=1;g.deadline=100;
 g.ndel.assign(4,0);g.arc(0,1,8,1);g.arc(2,3,8,1);g.arc(3,2,8,1);
 SingleFlowDCRBlock blk;load(blk,g);blk.generate_abstract_constraints();
 std::vector<double> cycle{1,1,1}, rates{1,1,1};
 blk.set_x(cycle.begin());blk.set_r(rates.begin());
 check(!blk.is_feasible() && !blk.flow_feasible(0,true),
       "Block path model: physical or abstract formulation admits a cycle");
 cycle={1,0,0};rates={1,0,0};blk.set_x(cycle.begin());blk.set_r(rates.begin());
 check(blk.is_feasible() && blk.flow_feasible(0,true),
       "Block path model: setters fail to complete a simple path with orders");
 std::unique_ptr<Solution> solution(blk.get_Solution(nullptr,false));
 cycle={1,1,1};blk.set_x(cycle.begin());solution->write(&blk);
 check(blk.flow_feasible(0,true),"Block path model: solution round trip loses orders");
 rates={2,0,0};blk.set_r(rates.begin());
 blk.chg_ucap(1,0);
 check(!blk.link_feasible(0,true),"Block capacity update: stale abstract capacity link");
 std::vector<double> capacities{4,6,7};
 blk.chg_ucaps(SingleFlowDCRBlock::MF_dbl_sp(capacities),Block::Range(0,3));
 check(blk.link_feasible(0,true),"Block range capacity update: incorrect link");
 capacities={1,5};
 blk.chg_ucaps(SingleFlowDCRBlock::MF_dbl_sp(capacities),Block::Subset{0,2},true);
 check(!blk.link_feasible(0,true),"Block subset capacity update: stale link");

 // Zero delays are compacted to empty vectors on deserialization.
 const std::string file="path-domain-roundtrip.nc4";
 {netCDF::NcFile f(file,netCDF::NcFile::replace);blk.serialize(f);}
 {netCDF::NcFile f(file,netCDF::NcFile::read);SingleFlowDCRBlock copy;
  copy.deserialize(f);copy.generate_abstract_constraints();
  cycle={1,0,0};copy.set_x(cycle.begin());
  check(copy.flow_feasible(0,true),"Block path model: compact NetCDF abstract formulation");}
 std::remove(file.c_str());

 // The feasible reduced graph can consist of exactly one capacity-boundary
 // path. Interpolation toward that endpoint must not stall one ulp below it.
 Net h;h.n=4;h.s=0;h.t=3;h.rate=.62;h.burst=.82;
 h.deadline=.93670957361222851;h.ndel.assign(4,0);
 h.arc(0,1,8.51,3.66,.14);h.arc(1,3,8.41,3.27,.27);
 h.arc(0,2,5.5,.59,.06);h.arc(2,3,5.65,.90,.01);
 h.arc(1,2,5.05,3.65,.15);h.arc(2,1,4.1,1.57,.20);
 SingleFlowDCRBlock b;load(b,h);InspectRelaxation rs;b.register_Solver(&rs);
 rs.set_par(rs.dblMaxTime,1.0);rs.set_par(rs.intInitialCuts,8);
 rs.set_par(rs.intMaxCuts,32);rs.set_par(rs.intRefineSplits,4);
 const int status=rs.compute();
 check(status==Solver::kOK && rs.get_lb()<=8.33+1e-6,
       "RaBAX boundary: interpolation stalls or publishes an invalid bound");
 b.unregister_Solver(&rs);
}

static void test_rate_bounds()
{
 Net g;g.n=3;g.s=0;g.t=2;g.rate=1;g.deadline=100;g.ndel.assign(3,0);
 g.arc(0,1,8,2);g.arc(1,2,5,-3);g.arc(0,2,4,1);
 SingleFlowDCRBlock blk;load(blk,g);blk.generate_abstract_constraints();blk.generate_objective();
 BoxSolver box;blk.register_Solver(&box);
 auto upper=[&]() {box.compute();return box.get_opposite_value();};
 auto bounds_match=[&]() {
  for(unsigned a=0;a<blk.get_NArcs();++a)
   if(blk.i2p_ub(a)->get_active_var(0)!=blk.i2p_r(a) ||
      blk.i2p_ub(a)->get_rhs()!=blk.get_U(a))return false;
  return true;
 };
 check(bounds_match() && near(upper(),20),
       "rate bounds: opposite box objective must be finite, including signed costs");
 blk.generate_abstract_constraints();
 check(bounds_match() && near(upper(),20),"rate bounds: repeated generation changes bounds");
 blk.chg_ucap(10,0);
 check(bounds_match() && near(upper(),24),"rate bounds: scalar capacity update is stale");
 std::vector<double> capacities{6,7,9};
 blk.chg_ucaps(Block::MF_dbl_sp(capacities),Block::Range(0,3));
 check(bounds_match() && near(upper(),21),"rate bounds: range capacity update is stale");
 capacities={6,11}; // include one unchanged entry in an ordered subset
 blk.chg_ucaps(Block::MF_dbl_sp(capacities),Block::Subset{0,2},true);
 check(bounds_match() && near(upper(),23),"rate bounds: filtered subset capacity update is stale");
 capacities={5,4};
 blk.chg_ucaps(Block::MF_dbl_sp(capacities),Block::Subset{2,0},false);
 check(bounds_match() && near(upper(),13),"rate bounds: unordered subset capacity update is stale");
 // Editing the explicit abstract bound must update the physical capacity
 // and its other abstract rows too, including a later undo.
 blk.i2p_ub(0)->set_rhs(3);
 std::vector<double> x{1,0,0},r{3.5,0,0};blk.set_x(x.begin());blk.set_r(r.begin());
 check(bounds_match() && blk.get_U(0)==3 && near(upper(),11) &&
       !blk.link_feasible(0,true) && !blk.bound_feasible(0,true),
       "rate bounds: abstract capacity edit did not update physical/linking bounds");
 blk.i2p_ub(0)->set_rhs(8);
 check(bounds_match() && near(upper(),21) && blk.link_feasible(0,true),
       "rate bounds: abstract capacity undo is stale");
 blk.close_arc(0);check(std::isfinite(upper()),"rate bounds: closed arc loses finite box bound");
 blk.open_arc(0);check(bounds_match(),"rate bounds: reopening changes physical capacity");
 blk.unregister_Solver(&box);
 load(blk,g);blk.generate_abstract_constraints();blk.generate_objective();blk.register_Solver(&box);
 check(bounds_match() && near(upper(),20),"rate bounds: reload retains stale rate constraints");
 blk.unregister_Solver(&box);
}

static void test_rabax_fixed_rates()
{
 // One unique path arc, active delay: r = (MTU+burst)/(D-MTU/U).
 Net g; g.n=2;g.s=0;g.t=1;g.rate=1;g.burst=2;g.deadline=1;
 g.ndel.assign(2,0);g.arc(0,1,8,3);
 SingleFlowDCRBlock blk;load(blk,g);
 InspectRelaxation rs;blk.register_Solver(&rs);
 const double opt=9/(1-1.0/8);
 check(rs.compute()==Solver::kOK,"RABaX: fixed-rate convex solve did not close");
 check(rs.get_lb()<=opt+1e-9 && rs.get_true_ub()>=opt-1e-9 &&
       rs.get_true_ub()-rs.get_lb()<=1e-6*opt,
       "RABaX: incorrect fixed-routing primal/dual bounds");
 auto sol=dynamic_cast<DCRSolution *>(rs.get_true_solution());
 check(sol && near(sol->get_r()[0],opt/3,1e-6),"RABaX: terminal Solution differs from UB");
 delete sol;
 blk.unregister_Solver(&rs);
}

static void test_routing_presolve()
{
 // A unique simple path can coexist with cycles in the physical graph.
 Net g;g.n=4;g.s=0;g.t=3;g.rate=1;g.burst=1;g.deadline=100;
 g.ndel.assign(4,0);g.arc(0,1,8,1);g.arc(1,3,8,1);
 g.arc(1,2,8,1);g.arc(2,1,8,1);g.arc(2,2,8,1);
 SingleFlowDCRBlock blk;load(blk,g);InspectRelaxation rs;blk.register_Solver(&rs);
 std::vector<bool> fixed;
 check(rs.infer_routing(fixed) && fixed==std::vector<bool>({true,true,false,false,false}),
       "path presolve: missed a unique path in a cyclic graph");
 std::ostringstream log;rs.set_log(&log);
 check(rs.compute()==Solver::kOK && rs.has_true_var_solution() &&
       log.str().find("reason=unique_path_rates")!=std::string::npos &&
       log.str().find(" cuts=0 ")!=std::string::npos,
       "path presolve: failed to bypass the master");
 blk.unregister_Solver(&rs);

 Net partial;partial.n=4;partial.s=0;partial.t=1;partial.rate=1;
 partial.burst=1;partial.deadline=10;partial.ndel.assign(4,0);
 partial.arc(0,1,8,1);partial.arc(0,1,8,5);
 partial.arc(0,2,8,1);partial.arc(3,3,0.5,1);
 SingleFlowDCRBlock pb;load(pb,partial);InspectRelaxation ps;pb.register_Solver(&ps);
 check(ps.compute()==Solver::kOK && ps.effective_closed(2) && ps.effective_closed(3),
       "path propagation: missing capacity/dead-end implications");
 SingleFlowDCRBlockChange close(SingleFlowDCRBlockChange::eCloseArc,1);
 auto undo=ps.apply(&close,true);
 check(ps.compute()==Solver::kOK && near(ps.get_true_ub(),1),"path propagation: child solve");
 ps.apply(undo);delete undo;
 check(ps.compute()==Solver::kOK && !ps.effective_closed(1),"path propagation: undo leaked child closure");
 pb.chg_ucap(8,3);
 check(ps.compute()==Solver::kOK && !ps.effective_closed(3),"path propagation: stale capacity implication");
 pb.unregister_Solver(&ps);

 Net h;h.n=2;h.s=0;h.t=1;h.rate=1;h.burst=1;h.deadline=1;
 h.ndel.assign(2,0);h.arc(0,1,8,1);h.arc(0,1,8,3);
 SingleFlowDCRBlock ib;load(ib,h);InspectRelaxation is;ib.register_Solver(&is);
 check(is.compute()==Solver::kOK,"path polish: setup failed");
 const auto certificate=is.certificate();
 check(is.interrupt_polish() && is.certificate()==certificate,
       "path polish: interruption leaked a path-only certificate");
 check(is.compute()==Solver::kOK && is.has_true_var_solution(),"path polish: resume failed");
 ib.unregister_Solver(&is);

 // Exhaustively enumerate simple paths under 160 random closure patterns.
 std::mt19937 rng(3921);
 for(bool cyclic : {false,true}) {
  Net q;q.n=4;q.s=0;q.t=3;q.rate=1;q.burst=1;q.deadline=100;
  q.ndel.assign(4,0);q.arc(0,1,1,1);q.arc(1,3,1,1);q.arc(1,2,1,1);q.arc(2,3,1,1);
  if(cyclic) {q.arc(2,1,1,1);q.arc(2,2,1,1);}
  for(int trial=0;trial<80;++trial) {
   SingleFlowDCRBlock b;load(b,q);InspectRelaxation solver;b.register_Solver(&solver);
   std::vector<bool> closed(q.m());
   for(int a=0;a<q.m();++a) if(trial && rng()%3==0) {
    SingleFlowDCRBlockChange c(SingleFlowDCRBlockChange::eCloseArc,a);solver.apply(&c);closed[a]=true;
   }
   const auto paths=all_paths(q,q.s,q.t,[&](int a){return !closed[a];});
   std::vector<bool> inferred;const bool unique=solver.infer_routing(inferred);
   check(unique==(paths.size()==1),"path presolve: incorrect uniqueness decision");
   const bool propagated=solver.propagate();
   for(const auto & path:paths) {
    check(propagated,"path propagation: excluded a feasible path");
    std::vector<bool> selected(q.m());for(int a:path) selected[a]=true;
    for(int a=0;a<q.m();++a) {
     check(!solver.effective_closed(a) || !selected[a],"path propagation: invalid zero");
     check(!solver.effective_required(a) || selected[a],"path propagation: invalid implied one");
     if(unique) check(inferred[a]==selected[a],"path presolve: wrong unique routing");
    }
   }
   b.unregister_Solver(&solver);
  }
 }
}

static void test_rabax_random_binary()
{
 // Exact comparison with enumerated SIMPLE paths, including signed fixed
 // costs and cyclic physical graphs. Every child change must close an arc.
 std::mt19937 rng(8137);
 for(int trial=0;trial<32;++trial) {
  Net g;g.n=4;g.s=0;g.t=3;g.rate=1;g.burst=1;g.deadline=100;
  g.ndel.assign(4,0);g.arc(0,1,8,1);g.arc(1,3,8,1);g.arc(0,2,8,1);
  g.arc(2,3,8,1);g.arc(1,2,8,1);g.arc(2,1,8,1);
  SingleFlowDCRBlock blk;load(blk,g);blk.generate_abstract_variables();blk.generate_objective();
  auto fn=dynamic_cast<LinearFunction *>(dynamic_cast<FRealObjective *>(blk.get_objective())->get_function());
  std::vector<double> fixed(g.m());
  for(int a=0;a<g.m();++a) {fixed[a]=int(rng()%9)-4;fn->add_variable(blk.i2p_x(a),fixed[a]);}
  InspectRelaxation rs;blk.register_Solver(&rs);
  rs.set_par(rs.intInitialCuts,1);rs.set_par(rs.intMaxCuts,trial%2?8:1);
  rs.set_par(rs.intRefineSplits,trial%3?4:0);
  double best=Inf<double>();int nodes=0;
  std::function<void()> visit=[&]() {
   check(++nodes<500,"path enumeration: tree did not terminate");if(nodes>=500)return;
   const auto paths=all_paths(g,g.s,g.t,[&](int a){return !rs.closed(a);});
   double optimum=Inf<double>();
   for(const auto & path:paths) {double c=0;for(int a:path)c+=1+fixed[a];optimum=std::min(optimum,c);}
   const int status=rs.compute();
   if(status==Solver::kInfeasible) {check(paths.empty(),"path tree: false infeasibility");return;}
   check(status==Solver::kOK,"path tree: premature stop");
   check(rs.get_lb()<=optimum+1e-6,"path tree: invalid lower bound");
   if(rs.has_true_var_solution()) {
    check(rs.get_true_ub()>=optimum-1e-6,"path tree: invalid upper bound");
    best=std::min(best,rs.get_true_ub());
   }
   if(rs.get_true_ub()-rs.get_lb()<=1e-6)return;
   const auto children=rs.branch();
   check(children.size()==2,"path tree: missing two-closure disjunction");
   auto first=dynamic_cast<SingleFlowDCRBlockChange *>(children[0]);
   auto second=dynamic_cast<SingleFlowDCRBlockChange *>(children[1]);
   check(first && second && first->type()==SingleFlowDCRBlockChange::eCloseArc &&
         second->type()==SingleFlowDCRBlockChange::eCloseArc && first->arc()!=second->arc() &&
         g.sn[first->arc()]==g.sn[second->arc()],"path tree: a child is not a closing outgoing arc");
   for(const auto & path:paths)
    check(std::find(path.begin(),path.end(),first->arc())==path.end() ||
          std::find(path.begin(),path.end(),second->arc())==path.end(),
          "path tree: children do not cover the parent");
   for(auto change:children) {auto undo=rs.apply(change,true);visit();rs.apply(undo);delete undo;delete change;}
  };
  visit();
  double optimum=Inf<double>();
  for(const auto & path:all_paths(g,g.s,g.t)) {double c=0;for(int a:path)c+=1+fixed[a];optimum=std::min(optimum,c);}
  check(near(best,optimum,1e-6),"path tree: missed enumerated optimum");
  blk.unregister_Solver(&rs);
 }
}

static void test_rabax_refinement_tranches()
{
 Net g;g.n=2;g.s=0;g.t=1;g.rate=1;g.burst=2;g.deadline=1;
 g.ndel.assign(2,0);g.arc(0,1,8,3);g.arc(0,1,8,30);
 SingleFlowDCRBlock blk;load(blk,g);
 InspectRelaxation rs;blk.register_Solver(&rs);
 rs.set_par(rs.intNodeReopt,0); // exercise the original interval-only tranches
 rs.set_par(rs.intRefineSplits,1);rs.set_par(rs.intMaxCuts,1);
 rs.compute();const double first=rs.certificate();
 rs.compute();const double second=rs.certificate();
 const double optimum=9/(1-1.0/8);
 check(second>=first && (second>first || near(first,optimum,1e-6)) && second<=optimum+1e-9,
       "RABaX: unchanged-node refinement did not retain partition");
 blk.chg_cost(0.25,0);rs.compute();
 check(rs.get_lb()<=0.75/(1-1.0/8)+1e-9,
       "RABaX: stale partition survived objective modification");
 blk.unregister_Solver(&rs);
}

static void test_pdf_branch_disjunction()
{
 Net g;g.n=4;g.s=0;g.t=3;g.rate=1;g.burst=1;g.deadline=100;
 g.ndel.assign(4,0);g.arc(0,1,1,1);g.arc(1,3,1,1);g.arc(1,2,1,1);
 g.arc(2,1,1,1);g.arc(2,3,1,1);
 SingleFlowDCRBlock blk;load(blk,g);InspectRelaxation rs;blk.register_Solver(&rs);
 rs.set_pair({0,1},{0,2,4});
 check(rs.allows_pair() && rs.usable_pair(),"PDF branching: rejected paths because graph is cyclic");
 SingleFlowDCRBlock::Vec_double cycle{1,1,1,1,0};
 check(!blk.flow_feasible(0,cycle) && !rs.valid_routing(cycle),"PDF branching: circulation accepted as a path");
 const auto children=rs.branch();
 auto a=dynamic_cast<SingleFlowDCRBlockChange *>(children[0]);
 auto b=dynamic_cast<SingleFlowDCRBlockChange *>(children[1]);
 check(a && b && a->type()==SingleFlowDCRBlockChange::eCloseArc &&
       b->type()==SingleFlowDCRBlockChange::eCloseArc && a->arc()!=b->arc() &&
       g.sn[a->arc()]==g.sn[b->arc()],"PDF branching: children are not two zero fixings");
 for(const auto & path:all_paths(g,g.s,g.t))
  check(std::find(path.begin(),path.end(),a->arc())==path.end() ||
        std::find(path.begin(),path.end(),b->arc())==path.end(),"PDF branching: lost a simple path");
 for(auto change:children)delete change;
 rs.set_pair({0,1},{0,2,3,1});
 check(!rs.usable_pair(),"PDF branching: accepted a non-simple witness");
 blk.unregister_Solver(&rs);
}

static void test_rabax_active_delay_random()
{
 // Independent path enumeration and convex rate optimization, including
 // signed routing costs, cycles and deadlines close to full capacity.
 std::mt19937 rng(20261202);int snapshots=0;
 for(int trial=0;trial<100;++trial) {
  Net g;g.n=4;g.s=0;g.t=3;g.rate=.25+(rng()%100)/100.;
  g.burst=.25+(rng()%200)/100.;g.ndel.assign(4,0);
  for(auto [i,j]:std::vector<std::pair<int,int>>{{0,1},{1,3},{0,2},{2,3},{1,2},{2,1}})
   g.arc(i,j,2+(rng()%800)/100.,.2+(rng()%400)/100.,(rng()%30)/100.);
  const auto paths=all_paths(g,g.s,g.t);double fastest=INF;
  for(const auto & p:paths) {
   std::vector<double> rates;for(int a:p) rates.push_back(g.cap[a]);
   fastest=std::min(fastest,path_delay(g,p,rates));
  }
  g.deadline=fastest*(.9+(rng()%250)/100.);
  SingleFlowDCRBlock b;load(b,g);b.generate_objective();
  auto fn=dynamic_cast<LinearFunction *>(dynamic_cast<FRealObjective *>(b.get_objective())->get_function());
  std::vector<double> fixed(g.m()),costs;
  for(int a=0;a<g.m();++a) {
   fixed[a]=trial%2?0:(int(rng()%801)-400)/100.;
   fn->add_variable(b.i2p_x(a),fixed[a]);
  }
  double root=INF,best=INF;
  for(const auto & p:paths) {
   double c=path_opt_true(g,p,g.rate);
   if(c!=INF) for(int a:p) c+=fixed[a];
   costs.push_back(c);root=std::min(root,c);
  }
  InspectRelaxation rs;b.register_Solver(&rs);
  std::ostringstream profile_log;rs.set_log(&profile_log);
  rs.set_par(rs.intInitialCuts,trial%3?1:8);
  rs.set_par(rs.intMaxCuts,trial%3?8:32);
  rs.set_par(rs.intRefineSplits,trial%5?4:0);
  rs.set_par(rs.dblMaxTime,1.0);int nodes=0;
  const std::string label="active delay #"+std::to_string(trial);
  std::function<void(double)> visit=[&](double parent) {
   if(++nodes>200) {check(false,label+": tree did not terminate");return;}
   double opt=INF;
   for(std::size_t k=0;k<paths.size();++k)
    if(std::none_of(paths[k].begin(),paths[k].end(),[&](int a){return rs.closed(a);}))
     opt=std::min(opt,costs[k]);
   const int status=rs.compute();
   if(status==Solver::kInfeasible) {check(opt==INF,label+": false infeasibility");return;}
   check(status==Solver::kOK,label+": premature stop");if(status!=Solver::kOK)return;
   const double tol=1e-6*std::max(1.,std::abs(opt));
   check(opt==INF || rs.get_lb()<=opt+tol,label+": invalid LB");
   check(rs.get_lb()+1e-8>=parent,label+": lost inherited LB");
   if(rs.has_true_var_solution()) {
    check(opt!=INF && rs.get_true_ub()>=opt-tol,label+": invalid UB");
    best=std::min(best,rs.get_true_ub());
   }
   if(rs.get_true_ub()-rs.get_lb()<=1e-6*std::max(1.,std::abs(rs.get_true_ub())))return;
   const auto children=rs.branch();check(children.size()==2,label+": missing branch");
   const double bound=rs.get_lb();
   for(auto change:children) {
    auto undo=rs.apply(change,true);visit(bound);rs.apply(undo);
    delete undo;delete change;
   }
  };
  visit(-Inf<double>());
  check(root==INF?best==INF:near(best,root,1e-6),label+": missed optimum");
  const auto text=profile_log.str();const std::string marker="inherited_master_intervals=";
  for(std::size_t p=0;(p=text.find(marker,p))!=std::string::npos;p+=marker.size())
   if(std::stoul(text.substr(p+marker.size()))>0)++snapshots;
  b.unregister_Solver(&rs);
 }
 check(snapshots>0,"active delay: parent master inheritance was not exercised");
}

static void test_incremental_reuse()
{
 struct Probe : BenBound {
  using BenBound::collect_branch_paths;
  using BenBound::evaluate_branch_candidate;
  using BenBound::branch_result;
  using BenBound::prepare_branch_result;
 };
 Net g=base_path();g.arc(0,2,4,2,1);
 DCRData data;fill(data,g);
 Probe p;p.collect_branch_paths(true);
 p.LoadProblem(g.n,g.m(),data.flow,data.links,data.nodes,g.MTU);
 p.setMaxCuts(4);p.Solve();
 const double candidate=p.getr_min();
 p.evaluate_branch_candidate(candidate);
 const auto first=p.branch_result();
 check(first.available && first.local_converged,
       "probe cache: test did not obtain a certified witness");
 const auto hits=p.getBranchProbeCacheHits();
 p.evaluate_branch_candidate(candidate);
 check(p.getBranchProbeCacheHits()==hits+1 &&
       p.branch_result().plus==first.plus && p.branch_result().minus==first.minus &&
       p.branch_result().value==first.value,
       "probe cache: repeated point changed its witness or missed cache");
 // Intervening points must not limit reuse to the last queried point.
 p.evaluate_branch_candidate(candidate*1.01);
 const auto after=p.getBranchProbeCacheHits();
 p.evaluate_branch_candidate(candidate);
 check(p.getBranchProbeCacheHits()==after+1,
       "probe cache: nonconsecutive point was recomputed");
 p.collect_branch_paths(false);p.collect_branch_paths(true);
 const auto envelopes=p.getEnvelopeCacheHits();p.prepare_branch_result();
 check(p.getEnvelopeCacheHits()>envelopes,
       "envelope cache: branch preparation did not reuse master readings");
 // A changed physical instance must not reuse the previous witnesses.
 data.links[0].cost*=2;
 p.LoadProblem(g.n,g.m(),data.flow,data.links,data.nodes,g.MTU);
 check(p.getBranchProbeCacheHits()==0 && p.getEnvelopeCacheHits()==0,
       "reuse: stale cache/counters survived LoadProblem");
 p.Solve();

 Net h;h.n=2;h.s=0;h.t=1;h.rate=1;h.burst=2;h.deadline=1;
 h.ndel.assign(2,0);h.arc(0,1,8,3);h.arc(0,1,8,30);
 SingleFlowDCRBlock blk;load(blk,h);InspectRelaxation rs;
 blk.register_Solver(&rs);rs.set_par(rs.intInitialCuts,1);rs.set_par(rs.intMaxCuts,8);
 rs.set_par(rs.intNodeReopt,0); // isolate the shared tranche allowance
 rs.set_par(rs.intRefineSplits,1);rs.set_par(rs.dblRefineTime,0.0);
 std::ostringstream log;rs.set_log(&log);
 rs.compute();const double lb=rs.certificate();
 const auto profile=log.str().substr(log.str().rfind("[node_profile]"));
 check(profile.find(" branch_refine_splits=1 ")!=std::string::npos,
       "refine budget: adaptive rounds exceeded or lost shared split allowance");
 rs.compute();
 check(rs.certificate()>=lb && (rs.certificate()>lb || near(lb,9/(1-1.0/8),1e-6)) &&
       rs.get_lb()<=9/(1-1.0/8)+1e-9,
       "refine budget: next compute did not reset budget or invalidated certificate");
 blk.unregister_Solver(&rs);
}

static void test_rabax_parent_certificates()
{
 // The cheaper parallel arc must become available again on undo. Inheriting
 // the expensive child's certificate into its sibling would lose the optimum.
 Net g; g.n=2; g.s=0; g.t=1; g.rate=1; g.burst=1; g.deadline=10;
 g.ndel.assign(2,0); g.arc(0,1,8,1); g.arc(0,1,8,5);
 // Keep an optional circulation so the compatible child still exercises
 // parent-primal reuse rather than the stronger unique-routing presolve.
 g.arc(1,0,8,100);
 SingleFlowDCRBlock blk; load(blk,g);
 InspectRelaxation rs; blk.register_Solver(&rs);
 check(rs.get_int_par(rs.int_par_str2idx("intInheritBounds"))==1,
       "RABaX: parent certificate inheritance default");
 check(rs.compute()==Solver::kOK,"RABaX: parent certificate root solve");
 const double parent=rs.get_lb();
 SingleFlowDCRBlockChange expensive(SingleFlowDCRBlockChange::eCloseArc,0);
 SingleFlowDCRBlockChange cheap(SingleFlowDCRBlockChange::eCloseArc,1);
 auto undo=rs.apply(&expensive,true);
 check(rs.get_lb()==parent,"RABaX: restriction lost the parent's bound");
 check(rs.compute()==Solver::kOK && rs.get_lb()>parent+1,
       "RABaX: child failed to strengthen its inherited bound");
 rs.apply(undo); delete undo;
 check(rs.get_lb()==parent,"RABaX: undo leaked a child's certificate");

 undo=rs.apply(&expensive,true);
 rs.set_par(Solver::dblMaxTime,0.0);
 check(rs.compute()==Solver::kStopTime && rs.get_lb()>=parent,
       "RABaX: interruption lost the inherited certificate");
 rs.apply(undo); delete undo;
 rs.set_par(Solver::dblMaxTime,Inf<double>());
 check(rs.get_lb()==parent,"RABaX: interrupted child corrupted undo");

 // The only available branching Changes are two different arc closures.
 rs.set_pair({0},{1});
 auto children=rs.branch();
 for(auto c:children) {
  auto closing=dynamic_cast<SingleFlowDCRBlockChange *>(c);
  check(closing && closing->type()==SingleFlowDCRBlockChange::eCloseArc,
        "parent certificates: equality branch survived");delete c;
 }

 undo=rs.apply(&cheap,true);
 check(rs.compute()==Solver::kOK && near(rs.get_true_ub(),1) && rs.get_lb()<=1,
       "RABaX: sibling lost the cheaper solution");
 rs.apply(undo); delete undo;

 // A notification invalidates saved ancestors too, including when it arrives
 // between a child's solve and its undo.
 undo=rs.apply(&expensive,true); rs.compute();
 blk.chg_cost(0.25,1);
 rs.apply(undo); delete undo;
 check(rs.compute()==Solver::kOK && rs.get_lb()<=0.25 &&
       near(rs.get_true_ub(),0.25),
       "RABaX: model modification restored a stale ancestor certificate");

 // A reopening out of stack order enlarges the region without a matching
 // saved parent, so it must discard the descendant's certificates.
 rs.apply(&expensive); rs.apply(&cheap); rs.compute();
 SingleFlowDCRBlockChange reopen(SingleFlowDCRBlockChange::eOpenArc,0);
 rs.apply(&reopen);
 check(rs.compute()==Solver::kOK && rs.get_lb()<=1 && near(rs.get_true_ub(),1),
       "RABaX: arbitrary reopening kept an infeasible child's bound");
 blk.unregister_Solver(&rs);
}

static void test_time_budget( void )
{
 InspectRelaxation rs;
 const auto par = rs.dbl_par_str2idx( "dblMaxTime" );
 check( par == Solver::dblMaxTime && rs.dbl_par_idx2str(par) == "dblMaxTime" &&
        rs.get_dbl_par(par) == Inf<double>() &&
        rs.get_dflt_dbl_par(par) == Inf<double>(),
        "RelaxationSolver: time parameter registration/default" );
 for( double invalid : { -1.0, -Inf<double>(), std::numeric_limits<double>::quiet_NaN() } ) {
  bool refused = false;
  try { rs.set_par(par, invalid); }
  catch( const std::invalid_argument & ) { refused = true; }
  check(refused && rs.get_dbl_par(par) == Inf<double>(),
        "RelaxationSolver: invalid time budget accepted");
 }
 std::istringstream config_text(
  "1\n1\nSFDCRBRelaxationSolver\n1\nComputeConfig\n"
  "1\n0\n1\ndblMaxTime 3600\n0\n0\n0\n0\n*\n" );
 BlockSolverConfig config(config_text);
 rs.set_ComputeConfig(config.get_SolverConfig(0));
 check(rs.get_dbl_par(par) == 3600, "RelaxationSolver: time ComputeConfig");

 Net g = base_path();
 SingleFlowDCRBlock blk;
 load(blk, g);
 blk.register_Solver(&rs);
 rs.set_par(SingleFlowDCRBendersSolver::intSkipSame, 1);
 for( int repeat = 0; repeat < 2; ++repeat ) {
  const double certified_before = rs.get_lb();
  rs.set_par(par, 0.0);
  check(rs.compute() == Solver::kStopTime,
        "RelaxationSolver: zero budget must stop with kStopTime");
  check(rs.get_lb() == certified_before && !rs.has_var_solution(),
        "RelaxationSolver: timeout exposed stale bounds or primal solution");
  check(rs.getDeadline() == nullptr, "RelaxationSolver: dangling deadline after timeout");
  rs.set_par(par, repeat ? Inf<double>() : 3600.0);
  const int status = rs.compute();
  check(status == Solver::kOK || status == Solver::kStopIter,
        "RelaxationSolver: could not solve again after timeout");
  check(rs.get_lb() <= dcr_optimum(g) + 1e-5,
        "RelaxationSolver: invalid bound after timeout/recompute");
 }
 blk.unregister_Solver(&rs);

 // Negative cycles now terminate with an explicit noncertificate status.
 // Deadline expiration itself is tested independently with a zero budget.
 SPT spt;
 std::vector<SPT::SPTLink> arcs(2);
 arcs[0].startnode=0; arcs[0].endnode=1; arcs[0].cost=-1;
 arcs[1].startnode=1; arcs[1].endnode=0; arcs[1].cost=0;
 spt.LoadProblem(2, 2, arcs, 0, 1);
 DCRDeadline deadline(0.001);
 spt.setDeadline(&deadline);
 bool expired = false;
 try { spt.Solve(); } catch( const DCRDeadline::Expired & ) { expired = true; }
 check(!expired && spt.getStatus()==SPT::Unbounded && spt.getPath().empty(),
       "SPT: reachable negative cycle must terminate without a certificate");
 spt.setDeadline(nullptr);
 arcs[0].cost=1;
 spt.LoadProblem(2, 2, arcs, 0, 1);
 spt.Solve();
 check(spt.getStatus() == SPT::OK, "SPT: could not solve after timeout");
}

// Exercise unwinding inside the base solve, after its timer has been set.
// A later compute must work with the same solver and block.
static void test_solve_guard()
{
 Net g = base_path();
 SingleFlowDCRBlock blk;
 load(blk,g);
 InspectRelaxation rs;
 blk.register_Solver(&rs);
 DCRDeadline expired(0);
 rs.setDeadline(&expired);
 bool interrupted = false;
 try { rs.SingleFlowDCRBendersSolver::compute(); }
 catch(const DCRDeadline::Expired &) { interrupted = true; }
 check(interrupted && !rs.has_fresh_instance(),
       "SolveGuard: interrupted solve exposed a reusable instance");
 rs.setDeadline(nullptr);
 check(rs.SingleFlowDCRBendersSolver::compute()==Solver::kOK &&
       rs.BenBound::getStat()==BenBound::OK,
       "SolveGuard: could not solve again after unwinding");
 blk.unregister_Solver(&rs);
}

static void test_cut_budget( void )
{
 InspectRelaxation rs;
 const auto par = rs.int_par_str2idx( "intMaxCuts" );
 check( par == SingleFlowDCRBendersSolver::intMaxCuts &&
        rs.int_par_idx2str( par ) == "intMaxCuts" &&
        rs.get_int_par( par ) == Inf< int >() &&
        rs.get_dflt_int_par( par ) == Inf< int >() ,
        "RelaxationSolver: cut parameter registration/default" );
 for( int invalid : { -1 } ) {
  bool refused = false;
  try { rs.set_par( par , invalid ); }
  catch( const std::invalid_argument & ) { refused = true; }
  check( refused && rs.get_int_par( par ) == Inf< int >() ,
         "RelaxationSolver: invalid cut budget accepted" );
 }
 std::istringstream config_text(
  "1\n1\nSFDCRBRelaxationSolver\n1\nComputeConfig\n"
  "1\n1\nintMaxCuts 3\n0\n0\n0\n0\n0\n*\n" );
 BlockSolverConfig config( config_text );
 rs.set_ComputeConfig( config.get_SolverConfig( 0 ) );
 check( rs.get_int_par( par ) == 3 , "RelaxationSolver: cut ComputeConfig" );

 Net g = base_path();
 g.arc( 0 , 2 , 4 , 2 , 1 );
 const double optimum = dcr_optimum( g );
 DCRData data;
 fill( data , g );
 BenBound solver;
 int largest_count = 0;
 for( int limit : { 1 , 2 , 3 , 4 , 7 } ) {
  solver.setMaxCuts( limit );
  for( int run = 0 ; run < 2 ; ++run ) {
   solver.LoadProblem( g.n , g.m() , data.flow , data.links , data.nodes , g.MTU );
   check( solver.getNumGeneratedCuts() == 0 , "BenBound: stale cut counter" );
   solver.Solve();
   const int count = solver.getNumGeneratedCuts();
   largest_count = std::max( largest_count , count );
   check( count >= 1 && count <= limit , "BenBound: cut budget exceeded" );
   check( solver.getLB() <= optimum + 1e-5 * std::max( 1.0 , optimum ) &&
          solver.getUB() >= optimum - 1e-5 * std::max( 1.0 , optimum ) ,
          "BenBound: invalid bound after cut limit" );
  }
 }
 check( largest_count > 1 , "BenBound: cut test only generated initial cut" );
 const auto memory = solver.getCutMemory();
 solver.LoadProblem( g.n , g.m() , data.flow , data.links , data.nodes , g.MTU );
 solver.setMaxCuts( 1 );
 check( solver.seedCuts( memory ) , "BenBound: cut-budget seed rejected" );
 solver.Solve();
 check( solver.getNumGeneratedCuts() == 1 ,
        "BenBound: reused cuts consumed new-cut budget" );

 SingleFlowDCRBlock blk;
 load( blk , g );
 blk.register_Solver( &rs );
 rs.set_par(rs.intInheritBounds,0); // exercise new cuts, not an already closed inherited gap
 for( int limit : { 1 , 2 , 3 } ) {
  check( rs.set_par( "intMaxCuts" , limit ) , "RelaxationSolver: cut name" );
  for( int run = 0 ; run < 2 ; ++run ) {
   const int status = rs.compute();
   check( status == Solver::kOK || status == Solver::kStopIter ,
          "RelaxationSolver: cut-limited compute failed" );
   const auto count=rs.getNumGeneratedCuts();
   const bool reused_closed=count==0 && rs.has_true_var_solution() &&
    rs.get_true_ub()-rs.get_lb()<=1e-6*std::max(1.,std::abs(rs.get_true_ub()));
   check( (count>=1 || reused_closed) && count<=limit ,
          "RelaxationSolver: per-compute cut budget/reset" );
   check( rs.get_lb() <= optimum + 1e-5 * std::max( 1.0 , optimum ) ,
          "RelaxationSolver: invalid cut-limited bound" );
  }
 }
 rs.set_par( SingleFlowDCRBendersSolver::intSkipSame , 1 );
 rs.compute();
 rs.compute();
 check( rs.getNumGeneratedCuts() == 0 , "RelaxationSolver: cached solve cut count" );
 blk.unregister_Solver( &rs );
}

static void test_adaptive_cut_budget()
{
 InspectRelaxation rs;
 const auto initial=rs.int_par_str2idx("intInitialCuts");
 check(initial==rs.intInitialCuts && rs.int_par_idx2str(initial)=="intInitialCuts" &&
       rs.get_dflt_int_par(initial)==0,"adaptive cuts: parameter registration");
 bool refused=false;
 try { rs.set_par(initial,-1); }
 catch(const std::invalid_argument &) { refused=true; }
 check(refused,"adaptive cuts: accepted negative initial budget");
 std::istringstream text(
  "1\n1\nSFDCRBRelaxationSolver\n1\nComputeConfig\n"
  "1\n2\nintInitialCuts 1\nintMaxCuts 8\n0\n0\n0\n0\n0\n*\n");
 BlockSolverConfig cfg(text);
 rs.set_ComputeConfig(cfg.get_SolverConfig(0));
 check(rs.get_int_par(initial)==1 && rs.get_int_par(rs.intMaxCuts)==8,
       "adaptive cuts: ComputeConfig values");

 Net g=base_path();g.arc(0,2,4,2,1);
 const double optimum=dcr_optimum(g);
 DCRData data;fill(data,g);
 BenBound solver;
 solver.LoadProblem(g.n,g.m(),data.flow,data.links,data.nodes,g.MTU);
 solver.setMaxCuts(1);solver.Solve();
 check(solver.cutBudgetReached(),"adaptive cuts: initial exhaustion missing");
 int previous=solver.getNumGeneratedCuts();
 for(int cap : {2,4,8}) {
  if(!solver.cutBudgetReached()) break;
  solver.setMaxCuts(cap);solver.ContinueSolve();
  check(solver.getNumGeneratedCuts()>=previous && solver.getNumGeneratedCuts()<=cap,
        "adaptive cuts: continuation reset or exceeded cumulative budget");
  check(solver.getLB()<=optimum+1e-5*std::max(1.0,optimum),
        "adaptive cuts: continued master has invalid LB");
  previous=solver.getNumGeneratedCuts();
 }
 solver.LoadProblem(g.n,g.m(),data.flow,data.links,data.nodes,g.MTU);
 check(!solver.cutBudgetReached(),"adaptive cuts: stale resumable state after reload");
 refused=false;
 try { solver.ContinueSolve(); } catch(const std::logic_error &) { refused=true; }
 check(refused,"adaptive cuts: resumed an unrelated instance");
 solver.setMaxCuts(1);solver.Solve();
 solver.setMaxCuts(2);
 DCRDeadline expired(0);solver.setDeadline(&expired);
 bool interrupted=false;
 try { solver.ContinueSolve(); }
 catch(const DCRDeadline::Expired &) { interrupted=true; }
 check(interrupted && !solver.cutBudgetReached(),
       "adaptive cuts: interrupted continuation remained resumable");
 solver.setDeadline(nullptr);
 solver.LoadProblem(g.n,g.m(),data.flow,data.links,data.nodes,g.MTU);
 solver.Solve();
 check(solver.getLB()<=optimum+1e-5*std::max(1.0,optimum),
       "adaptive cuts: reload after interruption corrupted certificate");

 SingleFlowDCRBlock blk;load(blk,g);blk.register_Solver(&rs);
 rs.set_par(rs.intRefineSplits,0);
 std::ostringstream log;rs.set_log(&log);
 for(auto budgets : {std::pair<int,int>{1,8},{8,2},{0,2},{1,0},{0,0}}) {
  rs.set_par(initial,budgets.first);rs.set_par(rs.intMaxCuts,budgets.second);
  const int status=rs.compute();
  check(status==Solver::kOK || status==Solver::kStopIter,
        "adaptive cuts: solve failed");
  check(rs.get_lb()<=optimum+1e-5*std::max(1.0,optimum),
        "adaptive cuts: wrapper published invalid bound");
  check(rs.get_int_par(initial)==budgets.first &&
        rs.get_int_par(rs.intMaxCuts)==(budgets.second?budgets.second:Inf<int>()),
        "adaptive cuts: temporary budget leaked into configuration");
  if(budgets.second) check(rs.getNumGeneratedCuts()<=budgets.second,
                          "adaptive cuts: ceiling exceeded");
  const auto profile=log.str().substr(log.str().rfind("[node_profile]"));
  check(profile.find(" cuts="+std::to_string(rs.getNumGeneratedCuts())+" ")!=std::string::npos,
        "adaptive cuts: node log does not report actual cumulative cuts");
 }
 check(log.str().find("[adaptive_cuts]")!=std::string::npos,
       "adaptive cuts: no escalation was exercised");
 check(log.str().find("[cut_round]")!=std::string::npos &&
       log.str().find(" cuts_added=")!=std::string::npos &&
       log.str().find(" cuts_total=")!=std::string::npos,
       "adaptive cuts: missing per-round cut counts");
 blk.unregister_Solver(&rs);
}

static void test_shifted_certificate( void )
{
 Net g;
 g.n = 2;
 g.arc( 0 , 1 , 8 , 1 );
 g.arc( 0 , 1 , 4 , 1 );
 g.ndel.assign( 2 , 0 );
 g.s = 0; g.t = 1; g.burst = 1; g.deadline = 10; g.rate = 1;
 SingleFlowDCRBlock blk;
 load( blk , g );
 blk.generate_abstract_variables();
 blk.generate_objective();
 auto objective = dynamic_cast< FRealObjective * >( blk.get_objective() );
 auto function = dynamic_cast< LinearFunction * >( objective->get_function() );
 function->add_variable( blk.i2p_x( 0 ) , -10 );

 InspectRelaxation rs;
 blk.register_Solver( &rs );
 // The only open path costs 1 * 1 - 10 = -9. Screening against -5
 // must not prune it using an unshifted (positive) certificate.
 SingleFlowDCRBlockChange close( SingleFlowDCRBlockChange::eCloseArc , 1 );
 rs.apply( &close );
 rs.set_par( Solver::dblUpCutOff , -5.0 );
 rs.set_par( SingleFlowDCRBendersSolver::intMaxCuts , 2 );
 const int status = rs.compute();
 check( status == Solver::kOK || status == Solver::kStopIter ,
        "RelaxationSolver: shifted screening pruned a valid node" );
 check( std::isfinite( rs.certificate() ) && rs.certificate() <= -9 + 1e-5 &&
        rs.get_lb() <= -9 + 1e-5 && near( rs.get_true_ub() , -9 ) ,
        "RelaxationSolver: certificate/solution use different objective scales" );
 check( near( rs.original( 1 ) , -9 ) && near( rs.internal( -9 ) , 1 ) &&
        rs.original( Inf< double >() ) == Inf< double >() &&
        rs.internal( -Inf< double >() ) == -Inf< double >() ,
        "RelaxationSolver: original/internal bound conversion" );
 blk.unregister_Solver( &rs );
}

static void test_relaxation_solver( void )
{
 // two parallel arcs from the source to the sink
 Net g;
 g.n = 2;
 g.arc( 0 , 1 , 8 , 1 );
 g.arc( 0 , 1 , 4 , 1 );
 g.ndel.assign( 2 , 0 );
 g.s = 0; g.t = 1;
 g.burst = 1;
 g.deadline = 10;
 g.rate = 1;  // the unconstrained cheapest path is already delay-feasible
 SingleFlowDCRBlock blk;
 load( blk , g );

 InspectRelaxation rs;
 blk.register_Solver( &rs );

 check( rs.compute() == Solver::kOK , "RelaxationSolver: the root is not "
        "solved" );
 const double root = rs.get_lb();
 check( ! rs.has_branch_witness() , "RelaxationSolver: a closed root "
        "prepared branching paths" );
 check( ! rs.has_fresh_instance() , "RelaxationSolver: consumed instance "
        "was still marked fresh" );
 check( rs.has_true_var_solution() && ( root <= rs.get_true_ub() ) ,
        "RelaxationSolver: no feasible routing at the root" );

 // Populate the cached candidate, then change every arc cost without
 // solving again: the same feasible rates must be priced with new data.
 const double old_ub = rs.get_true_ub();
 check( near( rs.get_true_ub() , old_ub ) , "RelaxationSolver: repeated UB" );
 blk.chg_cost( 3 , 0 );
 blk.chg_cost( 3 , 1 );
 check( near( rs.get_true_ub() , 3 * old_ub ) , "RelaxationSolver: stale "
        "cached cost after a model notification" );
 rs.process_outstanding_Modification();
 check( ! rs.has_true_var_solution() && ! std::isfinite( rs.get_true_ub() ) ,
        "RelaxationSolver: stale cached candidate after reloading the model" );
 blk.chg_cost( 1 , 0 );
 blk.chg_cost( 1 , 1 );
 check( ( rs.compute() == Solver::kOK ) && near( rs.get_true_ub() , old_ub ) ,
        "RelaxationSolver: recompute after cost changes" );

 // the two arcs closed for the Solver: the node is infeasible, the Block
 // is not touched
 SingleFlowDCRBlockChange c0( SingleFlowDCRBlockChange::eCloseArc , 0 );
 SingleFlowDCRBlockChange c1( SingleFlowDCRBlockChange::eCloseArc , 1 );
 auto u0 = rs.apply( &c0 , true );
 auto u1 = rs.apply( &c1 , true );
 check( ! rs.has_true_var_solution() && ! std::isfinite( rs.get_true_ub() ) ,
        "RelaxationSolver: stale cached candidate after closing arcs" );
 check( ( ! blk.is_closed( 0 ) ) && ( ! blk.is_closed( 1 ) ) ,
        "RelaxationSolver: apply() closed the arc in the Block" );
 check( rs.compute() == Solver::kInfeasible ,
        "RelaxationSolver: a node with no path is not kInfeasible" );
 check( rs.get_lb() == Inf< double >() , "RelaxationSolver: the lower "
        "bound of an infeasible node is not +Inf" );

 // undone in reverse order: the root again
 delete( rs.apply( u1 ) );
 delete( rs.apply( u0 ) );
 delete u1;
 delete u0;
 check( ( rs.compute() == Solver::kOK ) && near( rs.get_lb() , root ) ,
        "RelaxationSolver: the undo does not give the root back" );

 bool refused = false;
 SingleFlowDCRBlockChange bad( SingleFlowDCRBlockChange::eCloseArc , 2 );
 try { rs.apply( &bad ); }
 catch( std::invalid_argument & ) { refused = true; }
 check( refused , "RelaxationSolver: an arc out of range was not refused" );

 blk.unregister_Solver( &rs );
 }

/*--------------------------------------------------------------------------*/
/// the groups of the P/C cuts are in the abstract representation once

static void test_block_pc_cuts( void )
{
 std::mt19937 gen( 7 );
 const Net g = random_net( gen , 5 , 9 );
 SingleFlowDCRBlock blk;
 load( blk , g );

 SimpleConfiguration< int > pc( 1 );  // the P/C formulation
 blk.generate_abstract_variables();
 blk.generate_abstract_constraints( & pc );

 auto groups = [ & blk ]( const std::string & name ) {
  int n = 0;
  for( Block::Index i = 0 ; i < blk.get_number_dynamic_constraints() ; ++i )
   n += ( blk.get_d_const_name( i ) == name );
  return( n );
  };

 for( int k = 0 ; k < 3 ; ++k ) {
  blk.generate_dynamic_constraints();
  check( ( groups( "PC_cuts" ) == 1 ) && ( groups( "PC_cuts_min" ) == 1 ) ,
         "Block P/C cuts: the groups once after separation #" +
         std::to_string( k ) );
  }
 }

/*--------------------------------------------------------------------------*/
/// SingleFlowDCRBendersSolver refuses an arc of negative cost

static void test_benders_negative_cost( void )
{
 Net g = base_path();
 g.rate = 1;
 SingleFlowDCRBlock blk;
 load( blk , g );
 auto slv = Solver::new_Solver( "SingleFlowDCRBendersSolver" );
 blk.register_Solver( slv );

 auto throws = [ & ]( void ) {
  try {
   slv->compute();
   }
  catch( std::invalid_argument & ) {
   return( true );
   }
  return( false );
  };

 check( ! throws() , "Benders, nonnegative costs: refused" );
 const double c = blk.get_C( 0 );
 blk.chg_cost( -1 , 0 , eModBlck );
 check( throws() , "Benders, a negative cost: not refused" );
 blk.chg_cost( c , 0 , eModBlck );
 check( ! throws() , "Benders, the cost restored: refused" );

 blk.unregister_Solver( slv , true );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

static void test_incremental_spt_trees()
{
 std::mt19937 rng(81621);std::size_t repairs=0,detours=0;
 for(int trial=0;trial<120;++trial) {
  Net g=random_net(rng,6,14);std::vector<SPT::SPTLink> links;
  for(int a=0;a<g.m();++a) links.push_back({g.sn[a],g.en[a],g.cost[a],0});
  SPT parent;parent.LoadProblem(g.n,g.m(),links,g.s,g.t);parent.Solve();
  if(parent.getStatus()!=SPT::OK) continue;
  auto state=parent.getState(true);
  for(int omitted=0;omitted<g.m();++omitted) {
   auto next=links;next.erase(next.begin()+omitted);
   std::vector<int> ids;for(int a=0;a<g.m();++a) if(a!=omitted) ids.push_back(a);
   SPT cold,warm;cold.LoadProblem(g.n,int(next.size()),next,g.s,g.t);cold.Solve();
   warm.LoadProblem(g.n,int(next.size()),next,g.s,g.t);warm.setArcIds(ids);warm.setWarmState(state);warm.Solve();
   check(cold.getStatus()==warm.getStatus(),"incremental SPT: incorrect status");
   if(cold.getStatus()==SPT::OK) {
    check(near(cold.getDistance(),warm.getDistance()),"incremental SPT: incorrect path cost");
    const auto x=cold.getLabel(),y=warm.getLabel();
    check(x.size()==y.size(),"incremental SPT: missing labels");
    for(std::size_t v=0;v<x.size();++v)check(near(x[v],y[v]),"incremental SPT: stale forward labels");
    repairs+=warm.getReoptStats().forward_repairs+warm.getReoptStats().backward_repairs;
    // Changing costs must invalidate the old exact-label repair. A surviving
    // path still supplies a safe upper cutoff, with scaled backward bounds.
    auto candidate=warm.getPath();for(auto & e:next)e.cost=std::max(0.,e.cost*(.2+(rng()%200)/100.));
    cold.updCosts(next);cold.Solve();warm.updCosts(next);
    warm.setCutoffPath(omitted%2?candidate:std::vector<int>{});warm.Solve();
    detours+=warm.getReoptStats().detours;
    check(cold.getStatus()==warm.getStatus() && near(cold.getDistance(),warm.getDistance()),
          "incremental SPT: stale labels after cost change or invalid cutoff");
   }
  }
 }
 check(repairs>0,"incremental SPT: no repair exercised");
 check(detours>0,"incremental SPT: no detour cutoff exercised");
}

static void test_repair_cutoff_and_lazy_labels()
{
 // The forward affected set is smaller. Vertex 3 is extracted before t
 // in reduced distance, but its old backward distance proves it cannot
 // improve the surviving route. Full public labels must still be exact.
 for(bool signed_costs:{false,true}) {
  std::vector<SPT::SPTLink> links{{0,1,1,0},{1,2,1,0},{2,7,1,0},{1,3,1,0},
   {0,4,3,0},{4,1,0,0},{3,7,100,0},{5,0,0,0},{6,5,0,0},{8,6,0,0},{9,8,0,0}};
  const std::vector<double> potential{-2,4,1,-7,3,0,-1,2,5,-4};
  if(signed_costs)for(auto & e:links)e.cost+=potential[e.endnode]-potential[e.startnode];
  SPT parent;parent.LoadProblem(10,int(links.size()),links,0,7);parent.Solve();
  const auto state=parent.getState(true);
  links.erase(links.begin());std::vector<int> ids(links.size());std::iota(ids.begin(),ids.end(),1);
  SPT warm,cold;warm.LoadProblem(10,int(links.size()),links,0,7);
  warm.setArcIds(ids);warm.setWarmState(state);warm.setCutoffPath({3,4,0,1});warm.Solve();
  cold.LoadProblem(10,int(links.size()),links,0,7);cold.Solve();
  check(warm.getStatus()==SPT::OK && near(warm.getDistance(),cold.getDistance()),
        "repair cutoff: wrong shortest path");
  check(warm.getReoptStats().repair_pruned>0 && warm.getReoptStats().partial_repairs>0,
        "repair cutoff: no pruning/partial repair exercised");
  const auto partial=warm.getState(false);
  check(!partial->forward.exact,"repair cutoff: partial labels exposed as exact");
  const auto expected=cold.getLabel(),actual=warm.getLabel();
  for(std::size_t v=0;v<expected.size();++v)
   check(near(actual[v],expected[v]),"repair cutoff: lazy public label is not exact");
  check(warm.getState(false)->forward.exact,"repair cutoff: full labels remained stale");
 }
}

static void test_certified_affine_cuts()
{
 std::mt19937 rng(19301);
 for(int trial=0;trial<70;++trial) {
  Net g=random_net(rng,5,9);g.rate=.5;g.burst=1;g.deadline=2;
  DCRData data;fill(data,g);
  const double a=.5,b=1.5,z=1.,lambda=.2+(rng()%200)/10.;
  auto cut=DCRAffineMaster::build(a,b,z,lambda,data.flow,g.MTU,data.links,data.nodes);
  if(!cut) continue;
  for(int j=0;j<=30;++j) {
   const double point=a+(b-a)*j/30.;double optimum=INF,dual=INF;
   for(const auto & path:all_paths(g,g.s,g.t)) {
    optimum=std::min(optimum,path_opt_lb(g,path,point));
    double value=lambda*(g.burst/point-g.deadline);bool available=true;
    for(int id:path) {
     const auto & e=data.links[id];
     if(e.capacity<point) {available=false;break;}
     const double rate=e.cost>0?std::clamp(std::sqrt(lambda*g.MTU/e.cost),point,e.capacity):e.capacity;
     value+=e.cost*rate+e.fixed+lambda*(g.MTU/rate+g.MTU/e.speed+e.delay+data.nodes[e.startnode].delay);
    }
    if(available) dual=std::min(dual,value);
   }
   check(optimum==INF || cut->at(point)<=optimum+1e-8*std::max(1.,std::abs(optimum)),
         "certified affine cut: overestimated a feasible fixed-r_min optimum");
   check(dual==INF || cut->at(point)<=dual+1e-8*std::max(1.,std::abs(dual)),
         "certified affine cut: overestimated the enumerated fixed-lambda dual");
  }
 }
}

static void test_bidirectional_and_rate_cache()
{
 std::mt19937 rng(914021);
 for(int trial=0;trial<400;++trial) {
  std::vector<SPT::SPTLink> links{{0,6,10,0}};
  for(int a=0;a<25;++a)links.push_back({int(rng()%7),int(rng()%7),double(rng()%21)/4,0});
  SPT cold,warm;cold.LoadProblem(7,int(links.size()),links,0,6);cold.Solve();
  warm.LoadProblem(7,int(links.size()),links,0,6);warm.setBidirectional(true);warm.setCutoffPath({0});warm.Solve();
  check(warm.getStatus()==SPT::OK && near(warm.getDistance(),cold.getDistance()),
        "bidirectional: wrong optimum with cycles/ties/parallel arcs");
  check(warm.getReoptStats().bidirectional_searches==1,"bidirectional: search not used");
  const auto a=cold.getLabel(),b=warm.getLabel();
  for(std::size_t v=0;v<a.size();++v)check(near(a[v],b[v]),"bidirectional: lazy labels wrong");
 }
 Net g=base_path();SingleFlowDCRBlock b;load(b,g);InspectRelaxation solver;b.register_Solver(&solver);
 std::ostringstream log;solver.set_log(&log);
 check(solver.compute()==Solver::kOK,"path cache: first solve failed");
 const double old=solver.get_ub();log.str("");log.clear();
 check(solver.compute()==Solver::kOK && near(solver.get_ub(),old) &&
       log.str().find(" rate_cache_hits=1 ")!=std::string::npos,"path cache: repeated route not reused");
 b.chg_cost(g.cost[0]+1,0);log.str("");log.clear();
 check(solver.compute()==Solver::kOK && solver.get_ub()>old &&
       log.str().find(" rate_cache_hits=0 ")!=std::string::npos,"path cache: model change kept stale rates/cost");
 b.unregister_Solver(&solver);
}

static void test_certified_envelope_minimum()
{
 std::mt19937 rng(47219);
 for(int trial=0;trial<700;++trial) {
  const double a=(int(rng()%101)-50)/7.,b=a+(trial%9?(rng()%100)/9.:0.);
  std::vector<DCRAffineMaster::Cut> cuts;
  for(unsigned k=0,n=1+rng()%25;k<n;++k)
   cuts.push_back({a,b,a+(int(rng()%201)-100)/11.,(int(rng()%401)-200)/13.,(int(rng()%51)-25)/5.});
  long double reference=std::numeric_limits<long double>::infinity();
  auto value=[&](long double z) {
   long double result=-std::numeric_limits<long double>::infinity();
   for(const auto & c:cuts)result=std::max(result,c.at(z));return result;
  };
  reference=std::min(value(a),value(b));
  // Independent LP vertex enumeration, including inactive intersections.
  for(std::size_t i=0;i<cuts.size();++i)for(std::size_t j=0;j<i;++j) {
   const long double d=static_cast<long double>(cuts[i].slope)-cuts[j].slope;
   if(d==0)continue;
   const long double z=static_cast<long double>(a)+(cuts[j].at(a)-cuts[i].at(a))/d;
   if(z>=a && z<=b)reference=std::min(reference,value(z));
  }
  double arg=0;const double lower=DCRAffineMaster::minimum(cuts,a,b,&arg);
  const double tolerance=1e-8*std::max(1.0,std::abs(double(reference)));
  check(arg>=a && arg<=b && lower<=reference+tolerance && lower>=reference-tolerance,
        "certified envelope: wrong minimum or argument");
  check(std::abs(value(arg)-reference)<=tolerance,"certified envelope: argument is not a minimizer");
 }
}

static void test_reoptimization_strategies()
{
 for(int mode=0;mode<=2;++mode) {
  Net g;g.n=3;g.s=0;g.t=2;g.rate=1;g.burst=1;g.deadline=10;g.ndel.assign(3,0);
  g.arc(0,1,100,1);g.arc(1,2,4,1);g.arc(0,2,3,3);g.arc(0,2,2,5);
  SingleFlowDCRBlock b;load(b,g);InspectRelaxation s;b.register_Solver(&s);
  check(s.get_dflt_int_par(s.intReoptStrategy)==2 &&
        s.int_par_str2idx("intReoptStrategy")==s.intReoptStrategy,
        "reopt strategy: parameter mapping/default");
  bool rejected=false;try{s.set_par(s.intReoptStrategy,3);}catch(const std::invalid_argument &){rejected=true;}
  check(rejected,"reopt strategy: accepted invalid value");
  s.set_par(s.intReoptStrategy,mode);s.set_par(s.intMaxCuts,8);
  check(s.get_int_par(s.intReoptStrategy)==mode && s.compute()==Solver::kOK &&
        s.has_true_var_solution() && s.get_lb()<=2+1e-6,
        "reopt strategy: invalid solve or bound");
  if(mode==2) {
   check(s.pair_rollback_test(),"branch selection: cached witness destroyed valid pair");
   const auto parent=s.master_signature();
   for(const auto & piece:parent)
    check(std::get<1>(piece)<=4,"reopt strategy: domain exceeds widest path");
   SingleFlowDCRBlockChange close(SingleFlowDCRBlockChange::eCloseArc,0);
   auto undo=s.apply(&close,true);
   check(s.compute()==Solver::kOK && s.get_lb()<=3+1e-6,
         "reopt strategy: invalid restricted-domain bound");
   for(const auto & piece:s.master_signature())
    check(std::get<1>(piece)<=3,"reopt strategy: child kept impossible capacity domain");
   s.apply(undo);delete undo;
   check(s.master_signature()==parent,"reopt strategy: domain restriction escaped undo");
  }
  b.unregister_Solver(&s);
 }
}

static void test_unified_master_state()
{
 Net g;g.n=2;g.s=0;g.t=1;g.rate=1;g.burst=1;g.deadline=1;g.ndel.assign(2,0);
 g.arc(0,1,8,1);g.arc(0,1,8,3);g.arc(0,1,8,5);
 SingleFlowDCRBlock block;load(block,g);InspectRelaxation solver;block.register_Solver(&solver);
 solver.set_par(solver.intMaxCuts,1);solver.set_par(solver.intRefineSplits,0);
 check(solver.compute()==Solver::kOK,"unified master: root failed");
 const auto parent=solver.master_signature();
 check(!parent.empty() && solver.master_samples()>0,"unified master: no persistent point sample");
 const auto parent_cut=solver.master_cut_head();const double root_bound=solver.get_lb();
 SingleFlowDCRBlockChange close_cheap(SingleFlowDCRBlockChange::eCloseArc,0);
 auto undo=solver.apply(&close_cheap,true);
 check(solver.master_samples()==0 && solver.get_lb()==root_bound,
       "unified master: child kept a parent dual upper sample or lost its lower bound");
 check(solver.compute()==Solver::kOK,"unified master: first child failed");
 const auto child_cut=solver.master_cut_head();
 check(solver.get_lb()<=3*2/(1-1./8)+1e-7,"unified master: invalid child lower bound");
 solver.apply(undo);delete undo;
 check(solver.master_signature()==parent && solver.master_cut_head()==parent_cut,
       "unified master: undo did not restore the whole parent state");
 SingleFlowDCRBlockChange close_expensive(SingleFlowDCRBlockChange::eCloseArc,2);
 undo=solver.apply(&close_expensive,true);solver.compute();
 check(solver.get_lb()<=2/(1-1./8)+1e-7 && !solver.has_master_cut(child_cut),
       "unified master: a sibling consumed another child's cuts");
 solver.apply(undo);delete undo;block.unregister_Solver(&solver);

 SingleFlowDCRBlock limited;load(limited,g);InspectRelaxation timed;limited.register_Solver(&timed);
 timed.set_par(timed.dblRefineTime,1e-12);
 check(timed.compute()==Solver::kOK && !timed.master_signature().empty() &&
       timed.get_lb()<=2/(1-1./8)+1e-7,
       "unified master: tranche interruption lost its covering partition");
 timed.set_par(timed.dblRefineTime,1.);
 check(timed.compute()==Solver::kOK && timed.has_true_var_solution() &&
       timed.get_lb()<=2/(1-1./8)+1e-7,
       "unified master: resume after tranche interruption failed");
 limited.unregister_Solver(&timed);

 SingleFlowDCRBlock unsplit;load(unsplit,g);InspectRelaxation point_only;unsplit.register_Solver(&point_only);
 point_only.set_par(point_only.intRefineSplits,0);point_only.set_par(point_only.intMaxCuts,8);
 check(point_only.compute()==Solver::kOK && point_only.master_signature().size()==1 &&
       point_only.getNumGeneratedCuts()>1 && point_only.getNumGeneratedCuts()<=8,
       "unified master: disabling splits also disabled master point cuts");
 unsplit.unregister_Solver(&point_only);

 g.deadline=10;SingleFlowDCRBlock flagged;load(flagged,g);InspectRelaxation s;flagged.register_Solver(&s);
 std::ostringstream log;s.set_log(&log);s.set_par(Solver::dblUpCutOff,.5);
 check(s.compute()==CDASolver::kCutOff && s.master_retired()>0,"unified master: cutoff flag missing");
 const auto flags=s.master_signature();
 undo=s.apply(&close_expensive,true);log.str("");log.clear();
 check(s.compute()==CDASolver::kCutOff && s.getNumGeneratedCuts()==0 &&
       log.str().find(" retained_fathomed=1 ")!=std::string::npos &&
       log.str().find(" interval_solves=0 ")!=std::string::npos,
       "unified master: valid fathoming flag caused repeated oracle work");
 s.apply(undo);delete undo;
 check(s.master_signature()==flags,"unified master: undo lost fathoming flags");
 log.str("");log.clear();s.set_par(Solver::dblUpCutOff,20.);
 check(s.compute()==Solver::kOK && s.has_true_var_solution() && s.get_lb()<=1+1e-7 &&
       log.str().find(" reactivated_intervals=1 ")!=std::string::npos,
       "unified master: invalid cutoff flag was not reactivated");
 flagged.chg_cost(.25,0);
 check(s.compute()==Solver::kOK && s.get_lb()<=.25+1e-7,
       "unified master: objective change retained stale cuts/flags");
 flagged.unregister_Solver(&s);
}

static void test_validated_lambda_restart()
{
 std::mt19937 rng(87214);std::size_t restarted=0,filtered=0,without_zero=0;
 for(int trial=0;trial<100;++trial) {
  Net g=random_net(rng,5,10);g.rate=.5;g.burst=.5;g.deadline=2;
  for(auto & c:g.cost)c+=.25;
  DCRLagrangianSolver solver;solver.setReoptimization(true);solver.setDualConfirmations(trial%2?2:0);solver.setBidirectional(trial%2);
  std::shared_ptr<const DCRLagrangianSolver::RestartMemory> parent;
  for(int step=0;step<5;++step) {
   DCRData data;fill(data,g);const double z=step==3?1.:.5;
   if(step==4)data.flow.burst*=.7; // same network, different interval relaxation
   if((step==1 || step==2) && step-1<g.m())data.links[step-1].capacity=0;
   if(step==2)solver.setRestartMemory(parent); // sibling restores the parent
   solver.LoadProblem(g.n,g.m(),data.flow,data.links.data(),data.nodes.data(),g.MTU,z);
   auto paths=all_paths(g,g.s,g.t,[&](int a){return data.links[a].capacity>=z;});
   auto evaluate=[&](double lambda) {
    double best=INF,slope=0;
    for(const auto & path:paths) {
     double alpha=0,beta=data.flow.burst/z-data.flow.deadline;
     for(int id:path) {
      const auto & e=data.links[id];
      const double r=std::clamp(std::sqrt(lambda*g.MTU/e.cost),z,e.capacity);
      alpha+=e.cost*r+e.fixed;
      beta+=g.MTU/r+g.MTU/e.speed+e.delay+data.nodes[e.startnode].delay;
     }
     const double value=alpha+lambda*beta;
     if(value<best) {best=value;slope=beta;}
    }
    return std::pair{best,slope};
   };
   double minimum_delay=INF;
   for(const auto & path:paths) {
    double d=data.flow.burst/z;
    for(int id:path) {const auto & e=data.links[id];d+=g.MTU/e.capacity+g.MTU/e.speed+e.delay+data.nodes[e.startnode].delay;}
    minimum_delay=std::min(minimum_delay,d);
   }
   solver.Solve();
   if(minimum_delay>data.flow.deadline+1e-10) {
    check(solver.getStatus()==DCRLagrangianSolver::Infeasible,"lambda restart: missed infeasibility");
   } else {
    check(solver.getStatus()==DCRLagrangianSolver::OK,"lambda restart: failed on a feasible graph");
    double lo=0,hi=1,best=evaluate(0).first;
    for(int k=0;k<80 && evaluate(hi).second>0;++k)hi*=2;
    for(int k=0;k<100;++k) {
     const double mid=lo+(hi-lo)/2;const auto [value,beta]=evaluate(mid);
     best=std::max(best,value);if(beta>0)lo=mid;else hi=mid;
    }
    check(near(solver.getObjVal(),best,2e-6),"lambda restart: incorrect enumerated dual optimum");
   }
   if(step==0)parent=solver.getRestartMemory();
  }
  restarted+=solver.getRestartStats().restarts;filtered+=solver.getRestartStats().filtered;
  without_zero+=solver.getRestartStats().without_zero;
 }
 check(restarted>0 && filtered>0,"lambda restart: no reuse/filtering exercised");
 check(without_zero>0,"lambda restart: no solve skipped lambda zero");
 // Continuous rates: even a single path has a curved dual. A cached
 // supporting line must never be treated as an actual dual evaluation.
 Net g;g.n=2;g.s=0;g.t=1;g.rate=1;g.burst=0;g.deadline=.6;g.ndel.assign(2,0);g.arc(0,1,10,1);
 DCRData data;fill(data,g);DCRLagrangianSolver solver;solver.setReoptimization(true);solver.setDualConfirmations(2);solver.setBidirectional(true);
 solver.LoadProblem(2,1,data.flow,data.links.data(),data.nodes.data(),1,1);solver.Solve();
 check(solver.getStatus()==DCRLagrangianSolver::OK && near(solver.getObjVal(),2.,1e-7),
       "lambda pool: cold continuous dual failed");
 solver.LoadProblem(2,1,data.flow,data.links.data(),data.nodes.data(),1,1);solver.Solve();
 check(solver.getRestartStats().without_zero>0 && solver.getNumIte()==1,
       "lambda pool: exact restart did not avoid initialization");
 data.flow.burst=.1;
 solver.LoadProblem(2,1,data.flow,data.links.data(),data.nodes.data(),1,1);solver.Solve();
 check(solver.getStatus()==DCRLagrangianSolver::OK && near(solver.getObjVal(),2.5,1e-7),
       "lambda pool: reused curved majorant as a dual lower bound");
 check(solver.getRestartStats().intermediate_cuts>2,"lambda pool: intermediate lines were not stored");
}

static void test_capacity_rate_candidate()
{
 // Feasibility is NOT globally monotone in r_min. The short capacity-2
 // path disappears just above 2; the seven-hop capacity-8 path only
 // becomes delay-feasible at r_min >= 4.
 Net g;g.n=8;g.s=0;g.t=7;g.rate=.5;g.burst=1;g.deadline=2;g.ndel.assign(8,0);
 g.arc(0,7,2,1);for(int i=0;i<7;++i)g.arc(i,i+1,8,1);
 DCRData data;fill(data,g);DCRLagrangianSolver solver;solver.setReoptimization(true);solver.setDualConfirmations(2);solver.setBidirectional(true);
 solver.LoadProblem(g.n,g.m(),data.flow,data.links.data(),data.nodes.data(),1,1);
 solver.Solve();const double before=solver.getObjVal();
 check(!solver.feasibleRateCandidate(.5,.9),"rate recovery: proposed a point below feasibility");
 check(!solver.feasibleRateCandidate(std::nextafter(2.,3.),3.9),"rate recovery: crossed an infeasible capacity gap");
 const auto boundary=solver.feasibleRateCandidate(2,2);
 check(boundary && *boundary==2,"rate recovery: lost a feasible closed capacity endpoint");
 const auto upper=solver.feasibleRateCandidate(2.1,7);
 check(upper && *upper>=4 && *upper<=7,"rate recovery: failed after a capacity gap");
 check(solver.getStatus()==DCRLagrangianSolver::OK && solver.getObjVal()==before,
       "rate recovery: candidate search mutated the current oracle result");
 if(upper) {solver.updrmin(*upper);solver.Solve();
  check(solver.getStatus()==DCRLagrangianSolver::OK,"rate recovery: proposed an infeasible point");}
 solver.closeArcs({0},1);
 check(!solver.feasibleRateCandidate(1,1.9),"rate recovery: reused a closed path");
 int arc=0;solver.openArcs(&arc,1);
 check(bool(solver.feasibleRateCandidate(1,1.9)),"rate recovery: failed to restore a reopened path");
}

int main( void )
{
 test_spt_random();
 test_spt_edges();
 test_incremental_spt_trees();
 test_repair_cutoff_and_lazy_labels();
 test_certified_affine_cuts();
 test_bidirectional_and_rate_cache();
 test_certified_envelope_minimum();
 test_reoptimization_strategies();
 test_unified_master_state();
 test_validated_lambda_restart();
 test_capacity_rate_candidate();
 test_dcr_spt_random();
 test_dcr_spt_edges();
 test_lagrangian_random();
 test_lagrangian_edges();
 test_benbound_resolve();
 test_benbound_partition();
 test_block_feasibility();
 test_block_defaults();
 test_block_serialize();
 test_block_feasible_instance();
 test_objective_cost_mapping();
 test_block_modifications();
 test_block_fixing();
 test_block_change();
 test_relaxation_solver();
 test_cut_budget();
 test_adaptive_cut_budget();
 test_time_budget();
 test_solve_guard();
 test_shifted_certificate();
 test_rabax_negative_cycles();
 test_block_path_domain();
 test_rate_bounds();
 test_rabax_fixed_rates();
 test_routing_presolve();
 test_rabax_random_binary();
 test_rabax_refinement_tranches();
 test_pdf_branch_disjunction();
 test_rabax_active_delay_random();
 test_incremental_reuse();
 test_rabax_parent_certificates();
 test_block_pc_cuts();
 test_benders_negative_cost();

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;

 return( failures );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File test.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
