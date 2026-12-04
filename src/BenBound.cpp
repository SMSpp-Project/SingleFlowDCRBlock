/*--------------------------------------------------------------------------*/
/*--------------------------- File BenBound.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the BenBound class.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Laura Galli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Luca Mencarelli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Enrico Sorbera \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Laura Galli, Luca Mencarelli,
 *                      Enrico Sorbera
 */

/*--------------------------------------------------------------------------*/
/*--------------------------- IMPLEMENTATION -------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "BenBound.h"
#include "DCRLagrangianSolver.h"
#include "DCR.h"

#include <iostream>
#include <vector>
#include <memory>
#include <cmath>
#include <stdexcept>
#include <ctime>
#include <cstdlib>
#include <algorithm>

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/
// the cost of arc l in the Lagrangian subproblem at r_min == r: the minimum
// over z in [ r , capacity ] of cost z + lambda MTU / z + lambda barl, plus
// the fixed cost

static double arc_cost( const DCR::DCRLink & l , const DCR::DCRNode * N ,
                        double MTU , double r , double lambda )
{
 double z = r;
 if( lambda > 0 )
  z = ( l.cost > 0 ) ?
       std::min( l.capacity ,
                 std::max( r , std::sqrt( lambda * MTU / l.cost ) ) ) :
       l.capacity;
 const double barl = MTU / l.speed + l.delay + N[ l.startnode ].delay;
 if( lambda == 0 )  // z may be 0, if r_min is
  return( l.cost * z + l.fixed );
 return( l.cost * z + lambda * MTU / z + lambda * barl + l.fixed );
 }

/*--------------------------------------------------------------------------*/
// The contribution of arc l to the Lagrangian value at r_min == r is
// h( r ) = min( 0 , arc_cost( r ) + d ), d = pi( tail ) - pi( head ) being
// the difference of the labels, for r up to the capacity of l, and 0 beyond
// it, where l is not in the reduced graph. Returns true if the line
// m r + q is not above h on [ lo , x ]. It is checked exactly: the line is
// not above 0 iff it is not at lo and x; on [ lo , min( x , capacity ) ]
// arc_cost( r ) is constant up to s = min( sqrt( lambda MTU / cost ) ,
// capacity ), where the difference with the line is linear, and convex
// after it, where the difference is smallest at an end or where the
// derivative cost - lambda MTU / r^2 of arc_cost is m.

static bool line_below( const DCR::DCRLink & l , const DCR::DCRNode * N ,
                        double MTU , double lambda , double d , double lo ,
                        double x , double m , double q )
{
 auto tol = []( double v ) {
  return( 1e-9 * std::max( 1.0 , std::abs( v ) ) );
  };
 if( ( m * lo + q > 1e-9 ) || ( m * x + q > 1e-9 ) )
  return( false );
 const double hi = std::min( x , l.capacity );
 if( hi < lo )
  return( true );
 auto ok = [ & ]( double r ) {
  const double h = arc_cost( l , N , MTU , r , lambda ) + d;
  return( h - ( m * r + q ) >= - tol( h ) );
  };
 if( ( ! ok( lo ) ) || ( ! ok( hi ) ) )
  return( false );
 if( ( lambda > 0 ) && ( l.cost > 0 ) ) {
  const double s = std::sqrt( lambda * MTU / l.cost );
  if( ( s > lo ) && ( s < hi ) && ( ! ok( s ) ) )
   return( false );
  if( l.cost > m ) {
   const double rs = std::sqrt( lambda * MTU / ( l.cost - m ) );
   if( ( rs > lo ) && ( rs < hi ) && ( ! ok( rs ) ) )
    return( false );
   }
  }
 return( true );
 }



/*--------------------------------------------------------------------------*/
/*--------------------- IMPLEMENTATION OF BenBound--------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*--------------------------- PUBLIC METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTRUCTOR --------------------------------*/
/*--------------------------------------------------------------------------*/

// gives default ("empty") values to all data members; in particular no
// instance is loaded yet (Links/Nodes/caps are null) and BenStat == Error,
// so LoadProblem() must be called before Solve() can do anything useful

BenBound::BenBound()
{
 eps = 1e-6;
 BenStat = Error;

 timer = 0;

 Links = 0;
 Nodes = 0;
 caps = 0;
 solvedflag = 0;

 //FIXME: create a public method for the upd (before it was set to 0.995)
 myparam = 0.995; //for garr and sndlib 0.995
 //myparam = 1-1e-6;
 //myparam = 0.9995;

 SPLabels.resize( 1 );
 Q.resize( 1 );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------------LOAD DATA ------------------------------*/
/*--------------------------------------------------------------------------*/

// loads a brand new instance: discards any previous one, deep-copies the
// topology/link/node/flow data and (re)initializes all bounds and
// counters to their "nothing solved yet" values; also (re)loads the same
// data into the Lagrangian subproblem solver lagSol

// void BenBound::LoadProblem (int nnodes, int nlinks, DCR::DCRFlow flow,
// DCR::DCRLink *links, DCR::DCRNode *nodes, double mtu)
void BenBound::LoadProblem( int nnodes , int nlinks , DCR::DCRFlow flow ,
                            std::vector< DCR::DCRLink > links ,
                            std::vector< DCR::DCRNode > nodes , double mtu )
{
 clean_up();
 f_branch_result = {};
 resetGeneratedCuts();
 hasSeed = false;   // cuts to start from are about another instance
 inherited_affine_pool.clear();

 numNodes = nnodes;
 numLinks = nlinks;
 MTU = mtu;

 SPLabels.resize( numNodes );

 copyDataArray( flow , links , nodes );

 SOLUTION.resize( numLinks );
 reset_search();

 lagSol.LoadProblem( numNodes , numLinks , Flow , Links , Nodes , MTU , 1 );
 }

/*--------------------------------------------------------------------------*/

// reloads only the flow (and the arc costs it implies) keeping the same
// topology, clearing the cutting-plane data structures (Q) and resetting
// the bounds/counters, then reloads lagSol with the new flow

void BenBound::LoadProblem( DCR::DCRFlow flow )
{
 f_branch_result = {};
 resetGeneratedCuts();
 int i;
 hasSeed = false;
 inherited_affine_pool.clear();

 reset_search();

 Flow = flow;

 for( i = 0 ; i < numLinks ; i++ )
  Links[ i ].cost = Flow.costs[ i ];

 lagSol.LoadProblem( numNodes , numLinks , Flow , Links , Nodes , MTU , 1 );
 }

//method for loading, with the same topology, only the new flow to be served.

/*--------------------------------------------------------------------------*/
/*--------------------------- GET METHODS-----------------------------------*/
/*--------------------------------------------------------------------------*/

/// returns the value of d( . ) at the last evaluated r_min
double BenBound::getObjVal()
{
 //return(SOL_VALUE);
 return( ObjVal );
 }


/*--------------------------------------------------------------------------*/

/// returns r_min at which the (best) optimum was found
double BenBound::getr_min()
{
 return( rmin );
 }


/*--------------------------------------------------------------------------*/

/// best available upper bound: HeurVal
/** BestUB is deliberately *not* used here, even though its name suggests
 * it should be: it is a Lagrangian-relaxation value alpha + lambda * beta
 * for whatever (r_min, lambda) pair attained it, not the raw cost alpha
 * of an actually-achievable routing, and the two can differ by an
 * arbitrary amount whenever the delay slack beta at that point is not
 * exactly 0 (see the get_ub() override in SingleFlowDCRBendersSolver.h,
 * which documents a concrete instance of this and deliberately bypasses
 * BenBound::getUB() for it). HeurVal, by contrast, is only ever updated
 * from a candidate DCRLagrangianSolver itself verified delay-feasible
 * (beta < 0), so it is always alpha, the genuine achievable cost -- the
 * only value here that a caller can safely treat as an upper bound */

double BenBound::getUB()
{
 return( HeurVal );
 }

/*--------------------------------------------------------------------------*/

// best available lower bound: the master-problem value BestLB, clipped
// from above by getUB() (it can never exceed a known upper bound) and
// from below by 0 (the DCR objective cannot be negative). BestUB is
// excluded from the cap for the same reason getUB() ignores it: it is
// not a genuine upper bound, so letting it cap BestLB can (and, on
// larger instances, does) suppress an already-established, tighter and
// perfectly valid lower bound down to whatever arbitrary Lagrangian
// value some earlier, unrelated candidate happened to attain

double BenBound::getLB()
{
 return( std::max( 0.0 , std::min( HeurVal , BestLB ) ) );
 }

/*--------------------------------------------------------------------------*/

void BenBound::capture_branch_result( double z )
{
 f_branch_result = {};
 if( ! f_collect_branch_paths || ! std::isfinite( z ) || ( z <= 0 ) )
  return;

 BranchPaths pair;
 pair.rmin = z;
 pair.value = lagSol.getObjVal();
 pair.multiplier=lagSol.currentMultiplier();pair.dual_upper=lagSol.getInterVal();
 pair.lower_bound = getLB();
 pair.primal_value = HeurVal;
 f_branch_result.rmin = pair.rmin;
 f_branch_result.value = pair.value;
 f_branch_result.multiplier=pair.multiplier;f_branch_result.dual_upper=pair.dual_upper;
 f_branch_result.lower_bound = pair.lower_bound;
 f_branch_result.primal_value = pair.primal_value;
 if( ! lagSol.getBranchPaths( pair.plus , pair.minus ) ||
     ! std::isfinite( pair.value ) )
  return;

 // Only simple source-sink paths on the currently loaded graph may
 // generate the two arc-closing children. Closed arcs cannot pass this
 // check: their loaded capacity is below every admissible r_min.
 auto valid = [ & ]( const std::vector< int > & path ) {
  int node = Flow.sourcenode;
  std::vector< bool > seen( numNodes , false );
  seen[ node ] = true;
  for( int a : path ) {
   if( ( a < 0 ) || ( a >= numLinks ) ||
       ( Links[ a ].startnode != node ) || ( Links[ a ].capacity < z ) )
    return( false );
   node = Links[ a ].endnode;
   if( ( node < 0 ) || ( node >= numNodes ) || seen[ node ] )
    return( false );
   seen[ node ] = true;
   }
  return( node == Flow.sinknode );
  };
 if( ! valid( pair.plus ) || ! valid( pair.minus ) )
  return;

 lagSol.getBranchRates( pair.plus_rates , pair.minus_rates );
 pair.available = true;
 const double tolerance = eps * std::max( 1.0 , std::abs( pair.value ) );
 pair.local_converged = std::isfinite( lagSol.getInterVal() ) &&
  ( std::abs( lagSol.getInterVal() - pair.value ) <= tolerance );
 pair.dual_converged = pair.local_converged &&
  ( std::abs( pair.value - getLB() ) <= tolerance );
 f_branch_result = std::move( pair );
}

/*--------------------------------------------------------------------------*/

// smallest value the cut model takes anywhere in subinterval i: a valid
// lower bound on min d( . ) over the whole subinterval [see the comment
// on cutEnvMin() in BenBound.h]

double BenBound::cutEnvMin( int i )
{
 if( ( i < 1 ) || ( i >= (int) Q.size() ) )
  return( -Inf< double >() );

 const double a = Q[ i - 1 ].rmin;
 const double b = Q[ i ].rmin;
 if( ! ( a <= b ) )       // degenerate or NaN endpoints: claim nothing
  return( -Inf< double >() );

 auto & C = Q[ i ].Cuts;
 const int n = (int) C.size();

 // Read the two halves of the envelope in ONE pass: gm, the highest cut
 // of negative slope, is decreasing, and gp, the highest of the
 // nonnegative-slope ones, is nondecreasing. The envelope is
 // max( gm , gp ), so it falls until they cross and rises after: its
 // minimum sits exactly at that crossing, or at an endpoint when they do
 // not cross inside [ a , b ]. That turns the search for the minimum into
 // a one-dimensional bisection on the sign of gm - gp, O( n ) per step,
 // instead of scanning all O( n^2 ) pairwise breakpoints at O( n ) each.
 //
 // pCut and mCut are read alongside Cuts, and not as a refinement: the
 // right cut rc is written to Q[ p ].mCut but pushed only onto the Cuts
 // of the subintervals to the RIGHT of the split, never onto Q[ p ]'s own
 // [see Solve()], so for that subinterval mCut is a supporting line that
 // Cuts simply does not hold. Leaving it out costs nothing in validity --
 // fewer lines only ever lower the envelope -- but it does cost
 // tightness, and on some flows a great deal of it: the bound stops
 // improving and the search runs to the iteration cap with a gap it had
 // the information to close. Both are genuine supporting lines of d( . ),
 // so both belong in the envelope. The recognisable ( 0 , 0 )
 // initialisation of mCut [see Inizial()] is safe to read too: the DCR
 // objective is a sum of nonnegative arc costs times nonnegative rates,
 // so the constant 0 never exceeds d( . )
 auto both = [ & ]( double x , double & vm , double & vp ) {
  vm = -Inf< double >();
  vp = -Inf< double >();

  auto take = [ & ]( double m , double q ) {
   if( ! ( std::isfinite( m ) && std::isfinite( q ) ) )
    return;
   const double w = q + m * x;
   if( m < 0 ) {
    if( w > vm )
     vm = w;
    }
   else
    if( w > vp )
     vp = w;
   };

  for( int k = 0 ; k < n ; k++ )
   take( C[ k ].m , C[ k ].q );

  take( Q[ i ].pCut.m , Q[ i ].pCut.q );
  take( Q[ i ].mCut.m , Q[ i ].mCut.q );
  };

 double gma , gpa , gmb , gpb;
 both( a , gma , gpa );
 both( b , gmb , gpb );

 if( ( gma == -Inf< double >() ) && ( gpa == -Inf< double >() ) )
  return( -Inf< double >() );        // no usable cut at all: claim nothing

 Q[ i ].lbCuts = Q[ i ].Cuts.size();   // what this reading was taken from
 Q[ i ].lbA = a;
 Q[ i ].lbB = b;
 Q[i].lbValid = true;
 Q[i].lbPm = Q[i].pCut.m; Q[i].lbPq = Q[i].pCut.q;
 Q[i].lbMm = Q[i].mCut.m; Q[i].lbMq = Q[i].mCut.q;

 if( gma <= gpa ) {    // already rising at a: the minimum is a
  Q[ i ].lbArg = a;
  return( std::max( gma , gpa ) );
  }

 if( gmb >= gpb ) {    // still falling at b: the minimum is b
  Q[ i ].lbArg = b;
  return( std::max( gmb , gpb ) );
  }

 // gm - gp is positive at a and negative at b, so the crossing lies
 // strictly inside: bracket it
 double lo = a , hi = b;
 for( int it = 0 ; it < 60 ; it++ ) {
  const double mid = lo + ( hi - lo ) / 2;
  if( ( mid <= lo ) || ( mid >= hi ) )   // bracket down to the last ulp
   break;
  double vm , vp;
  both( mid , vm , vp );
  if( vm > vp )
   lo = mid;
  else
   hi = mid;
  }

 // Whatever the bracket, this can only UNDERSTATE the minimum, never
 // overstate it -- which is the direction that keeps the bound valid.
 // Writing x* for the crossing, lo <= x* <= hi, and the minimum equals
 // gp( x* ) == gm( x* ); gp is nondecreasing so gp( lo ) <= gp( x* ),
 // and gm is decreasing so gm( hi ) <= gm( x* ). Both are therefore
 // lower bounds on the minimum, and they converge up to it as the
 // bracket tightens
 double lom , lop , him , hip;
 both( lo , lom , lop );
 both( hi , him , hip );

 Q[ i ].lbArg = ( lop >= him ) ? lo : hi;

 return( std::max( lop , him ) );
 }

/*--------------------------------------------------------------------------*/


/// returns the overall status of the bounding procedure

BenBound::BndrStat BenBound::getStat()
{
 return( BenStat );
 }

/*--------------------------------------------------------------------------*/

/// returns the value of the best primal-feasible solution found so far

double BenBound::getHeurVal()
{
 return( HeurVal );
 }

/*--------------------------------------------------------------------------*/

/// returns the reserved rate for link i in the best solution found

double BenBound::getSolution( int i )
{
 return( SOLUTION[ i ] );
 }

/*--------------------------------------------------------------------------*/

/// returns the reserved rate for link i in the best verified
/// delay-feasible solution found (see getHeurVal())

double BenBound::getHeurSolution( int i )
{
 return( HeurSOLUTION.empty() ? 0.0 : HeurSOLUTION[ i ] );
 }

/*--------------------------------------------------------------------------*/

/// returns the current cutting-plane (master problem) approximate optimum

double BenBound::getApproxVal()
{
 return( ApproxVal );
 }

/*--------------------------------------------------------------------------*/

/// returns the number of Benders (outer) iterations performed by Solve()

int BenBound::getNumIterationBender()
{
 return( counter_ite_Ben );
 }

/*--------------------------------------------------------------------------*/

/// returns the total number of Lagrangian (inner) iterations performed

int BenBound::getNumIterationLagr()
{
 return( counter_ite_Lag );
 }

/*--------------------------------------------------------------------------*/

/// returns true if at least one (locally convex) subinterval was found

bool BenBound::IsConvexInteration()
{
 return( is_convex_iteration );
 }

/*--------------------------------------------------------------------------*/

// debug/plotting helper: (re)initializes the search via Inizial() and
// returns numPoints == 1000 abscissae equally spaced over the first
// subinterval Q[ 1 ], from its optimal point Q[ 1 ].inter to its right
// endpoint Q[ 1 ].rmin; the result is cached in xPlot for getyPlotData()

std::vector< double > BenBound::getxPlotData()
{
 int i;
 numPoints = 1000;

 xPlot.resize( numPoints );

 Inizial();
 if(BenStat == Uncertified) return {};

 for( i = 1 ; i < numPoints + 1 ; i++ ) {
  xPlot[ i - 1 ] =
   ( i * ( Q[ 1 ].rmin - Q[ 1 ].inter ) / numPoints ) +
   Q[ 1 ].inter; //store the subdivision of the interval into 100 points
  }

 return( xPlot );
 }


/*--------------------------------------------------------------------------*/

// debug/plotting helper: (re)solves the Lagrangian subproblem at each of
// the abscissae in xPlot (see getxPlotData(), which must be called
// first) and returns the corresponding values of the dual function
// d( r_min ) = lambda * burst / r_min - lambda * deadline + SPLabels[ t ]

std::vector< double > BenBound::getyPlotData()
{
 int i;
 double lambda;
 std::vector< double > yPlot;
 std::vector< int >
  RedGraph; //reduced graph that we will have the Lagrangian solver pass to us
 int cardRedGraph;

 yPlot.resize( numPoints );

 for( i = 0 ; i < numPoints ; i++ ) {
  lagSol.updrmin( xPlot[ i ] );

  lagSol.Solve();
  if(oracle_failed()) return {};

  lambda = lagSol.getLambda();
  SPLabels = lagSol.getSPLabels();
  cardRedGraph = lagSol.getCardRedGraph();
  RedGraph.resize( cardRedGraph );
  RedGraph = lagSol.getRedGraphPos();

  yPlot[ i ] =
   lambda * Flow.burst / xPlot[ i ] - lambda * Flow.deadline +
   SPLabels[ Flow.sinknode ]; //value of the objective function at xplot[i]
  }

 return( yPlot );
 }


/*--------------------------------------------------------------------------*/

/// returns the elapsed time, in seconds, or 0 if no timer was set

double BenBound::getTime( void ) const
{
 return( timer ? timer->Read() : 0 );
 }


/*--------------------------------------------------------------------------*/
/*------------------------- SET TIME METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void BenBound::DCRsetTime( bool timeON )
{
 if( timeON )
  if( timer )
   timer->ReSet();
  else
   timer = new DCRtimer();
 else
  delete timer;
 }

/**< If timeON is true sets or resets the timer, if false deletes the timer.
 * \param timeON bool value */

/*--------------------------------------------------------------------------*/

void BenBound::DCRstartTime( void )
{
 if( ! timer )
  throw( std::logic_error( "BenBound::DCRstartTime: no timer was set" ) );

 timer->Start();
 }

/**< If timer was set or re-set, starts or re-starts timer ticking. */


/*--------------------------------------------------------------------------*/

void BenBound::DCRstopTime( void )
{
 if( ! timer )
  throw( std::logic_error( "BenBound::DCRstopTime: no timer was set" ) );

 timer->Stop();
 }

/**< If timer was set, stops timer ticking. */

/*--------------------------------------------------------------------------*/

void BenBound::DCRsetTimeLimit( long secs )
{
 tlimit = secs;
 }

/**< Sets a time limit for the solver.
 * \param secs long expressing timelimit in seconds */

/*--------------------------------------------------------------------------*/
/*----------------------------------SOLVE-----------------------------------*/
/*--------------------------------------------------------------------------*/

/// runs the Benders/Kelley cutting-plane bounding procedure
/** This is the core of the class: it repeatedly
 *
 * -# picks the current candidate optimum Q[ p ].inter (initialized by
 *    Inizial(), then chosen at each iteration by LineSearch());
 *
 * -# (re)solves the Lagrangian subproblem there (lagSol.Solve()), unless
 *    it had already been solved for that very point (Q[ p ].solflag);
 *    if the subproblem happens to be infeasible at that point (only
 *    possible while the left endpoint of the very first subinterval has
 *    not yet been made feasible, Q[ p ].infeasflag), the point is first
 *    moved towards feasibility by a geometric search controlled by
 *    mystep;
 *
 * -# out of the optimal Lagrangian multiplier lambda and dual solution
 *    (SPLabels, the shortest-path potentials), builds two new supporting
 *    lines ("cuts") of the dual function d( r_min ) at Q[ p ].inter: the
 *    left cut lc (obtained by summing, arc by arc, the contribution of
 *    each arc whose capacity exceeds the subinterval's left endpoint,
 *    following the closed-form Lagrangian analysis of the DCR problem)
 *    and the right cut rc (the actual tangent/derivative of the g( . )
 *    burst term at Q[ p ].inter, always available in closed form). If
 *    lc and rc coincide, the dual function is locally *convex* around
 *    Q[ p ].inter and no new breakpoint needs to be introduced (only the
 *    cuts of all existing subintervals are updated); otherwise it is
 *    (possibly) *nonconvex* and a new subinterval is spliced into Q at
 *    position p, splitting the old one, with lc added to the cuts of
 *    all subintervals to its left and rc to all subintervals to its
 *    right;
 *
 * -# updates the running primal bound BestUB with the newly evaluated
 *    d( Q[ p ].inter ) (== Q[ p ].Val);
 *
 * -# calls LineSearch() to find, over the (possibly updated) partition
 *    Q, the position p of the subinterval whose piecewise-linear cuts'
 *    envelope has the smallest minimum: this both gives the new value of
 *    BestLB (the master-problem/dual bound) and selects the next trial
 *    point Q[ p ].inter for the following iteration.
 *
 * The loop stops (solvedflag = 1) as soon as BestUB and BestLB coincide
 * up to the relative tolerance eps, or after at most 5000 iterations; in
 * the latter case ObjVal is set to the current cutting-plane
 * approximation "approx" so that a valid (if not provably optimal)
 * bound is always returned. Finally, the primal solution corresponding
 * to the last solved Lagrangian subproblem is retrieved from lagSol via
 * getRSOLS(). */

void BenBound::ContinueSolve()
{
 if(!f_cut_budget_reached || BenStat != OK ||
    f_generated_cuts >= f_max_cuts)
  throw std::logic_error("BenBound::ContinueSolve: raise an exhausted cut budget first");
 f_continue_solve = true;
 Solve();
}

void BenBound::Solve()
{
 const bool continuing = f_continue_solve;
 f_continue_solve = false;
 f_cut_budget_reached = false;
 checkDeadline();
 f_branch_result = {};
 if(!continuing) resetGeneratedCuts();
 int i , j;
 int Qsize;
 double approx;
 int p = 1;         //insertion position in the new subdivision of Q
 int no_progress_streak = 0; // consecutive iterations with no change to
                             // either bound (see the "no progress" stop
                             // criterion below)
 int nonConvexflag; //flag to distinguish the case of convex cuts
 int triedflag =
  0; //flag to tell whether we have already tried the jump to the optimum
 double lambda;
 int noLSneeded = 0;

 DCRLagrangianSolver::LAGStatus lgstat;
 DCRLagrangianSolver::LinearCut lc; //left cut
 DCRLagrangianSolver::LinearCut rc; //right cut

 double HeurApprox;

 double sqr;
 double barl;
 double SPcost;
 double releps;
 double zetam;
 double zetap;
 double zetaunico;
 double d;
 double tildez;
 double discrim; //if <=0 that arc gives a zero contribution
 double ms;      //helper for the computation, partial value of the slope

 // the search starts anew: Inizial() adds its cuts to those of Q[ 1 ],
 // which after an earlier search are valid on its first subinterval only,
 // and BestLB only ever rises [see LineSearch()]
 if(!continuing) {
  reset_search();
  Inizial();
  if(BenStat == Uncertified) return;
  applySeed();   // start from the cuts of an earlier solve, if asked to
  applyHint();   // start from the r_min of an earlier solve, if asked to
 }
 else {
  solvedflag = 0;
  p = LineSearch();
  approx = ApproxVal;
 }

 //std::cout << "Inizial()" << std::endl;

 // cout<<"inizializzato"<<endl;
 Qsize = Q.size(); // = 2, limit values.

 //cout<<"limiti: "<<Q[0].rmin<<"-"<<Q[1].rmin<<endl;

 //before next line was commented
 //solvedflag = 0;

 noLiveSubInterval = false;   // fresh solve: nothing retired yet

 if( solvedflag == 0 ) {
  if( BenStat == 0 ) {
   do {
    checkDeadline();
    if( f_generated_cuts >= f_max_cuts ) {
     p = LineSearch();
     approx = ApproxVal;
     f_cut_budget_reached = true;
     break;
    }
    // for(int count_feas = Q[0].rmin; count_feas < Q[1].rmin; count_feas +=
    // 1000){

    //           lagSol.updrmin(count_feas);
    //           cout<<" : "<<lagSol.isFeasible()<<endl;
    //           }

    //         cout<<"num of iteration"<< counter_ite_Ben<<endl;
    // cout<<"lagstat = "<<lgstat<<" lambda = " <<lambda<<" Q[p]inter = "<<
    // Q[p].inter<< " value = "<<Q[p].Val<<endl;
    // cout<<"Objval = "<<ObjVal<<" Heurval = "<<HeurVal<<endl;
    // cout<<"LB = "<<BestLB<<" UB = "<< BestUB<<endl;

    double BLB = BestLB;
    double HUB = HeurVal;
    const std::size_t QszEntry = Q.size();
    degenerateSplit = false;

    bool is_feas;

    lagSol.updrmin(
     Q[ p ].inter ); //let the new candidate show us its potential :)
    lagSol.Solve();
    if(oracle_failed()) return;
    counter_ite_Lag += lagSol.getNumIte();
    lgstat = lagSol.getStatus();

    if( Q[ p ].solflag == 1 && counter_ite_Ben > 2 ) {
     // the point has been solved already: move it a little, towards the
     // left endpoint of its subinterval, exactly as the preliminary phase
     // moves it towards the right one of the window [see Inizial()]. Note
     // that the endpoint is where it stops: the point has to stay in
     // [ Q[ p - 1 ].rmin , Q[ p ].rmin ], since the split below gives the
     // cuts to the subintervals by their position in Q [see the
     // non-convex case], and Q[ p - 1 ].rmin is not below Q[ 0 ].rmin, the
     // left endpoint of the window, below which r_min reserves less than
     // the sustained rate of the flow, i.e. it is not a solution
     // (rounding can put a convex combination a little out of its ends)
     Q[ p ].inter = std::max( Q[ p - 1 ].rmin ,
                              myparam * Q[ p ].inter +
                              ( 1 - myparam ) * Q[ p - 1 ].rmin );

     lagSol.updrmin(
      Q[ p ].inter ); //let the new candidate show us its potential :)
     is_feas = lagSol.isFeasible();
     if(oracle_failed()) return;

     if( lgstat == 0 )
      Q[ p ].solflag = 0;
     }

    if( lgstat == 1 ) {
     // a feasible point in the same subinterval, for the same reason
     if(!recover_candidate(p,1000))return;
     lgstat=lagSol.getStatus();
     }


    if( Q[ p ].solflag == 0 ) {
     if(
      Q[ p ].infeasflag ==
      1 ) //fix things up for the Lagrangian by finding a new feasibility point
     {
      //cout<<"entering infeasflag ==1"<<endl;
      double
       temppoint;  // shrink the interval, using the last infeasible value as
                   // the lower bound
      double oldinterx;
      int feas = 1;

      oldinterx = Q[ 1 ].inter;

      //look for the other feasibility point; the search moves low past the
      //infeasible points, Q[ 0 ].rmin only as far as infeasLeft() allows
      int count_iter_feas = 0;
      double low = Q[ 0 ].rmin;

      while( feas != 0 && count_iter_feas <= 20 ) {
       checkDeadline();
       //let's see which one changes based on feasibility (not below low by
       //rounding, see the move above)
       temppoint =
	 std::max( low , mystep * low + ( 1 - mystep ) * Q[ 1 ].inter );

       lagSol.updrmin( temppoint );
       feas = lagSol.isFeasible();
       if(oracle_failed()) return;

       if( feas != 0 ) {
	low = temppoint;
	Q[ 0 ].rmin = infeasLeft( Q[ 0 ].rmin , temppoint );
        }
       else
        Q[ 1 ].inter = temppoint;
       count_iter_feas++;
       }

      Q[ 1 ].interVal =
       Q[ 1 ].Cuts[ Q[ 1 ].bestCutpos ].q +
       Q[ 1 ].inter *
        Q[ 1 ]
         .Cuts[ Q[ 1 ].bestCutpos ]
         .m;  // FIXME: actually it is not certain that bestCutpos is the
              // optimal position
      Q[ 1 ].solflag = 0;
      Q[ 1 ].infeasflag = 0;

      //if I no longer move, I settle for this.

      if( Q[ 1 ].inter < 1 )
       releps = 1;
      else
       releps = Q[ 1 ].inter;

      //before next two lines were commented
      //if(abs(Q[1].inter - oldinterx) < eps * releps/100)
      //   noLSneeded = 1;

      } //if infeasflag = 1

     lagSol.updrmin(
      Q[ p ].inter ); //let the candidate show us its potential :)
     lagSol.Solve();
     if(oracle_failed()) return;
     counter_ite_Lag += lagSol.getNumIte();

     // The candidate can land on an r_min the reduced graph cannot
     // support at all, and then the Lagrangian subproblem has no
     // solution to report. This used to be treated as impossible ("it
     // means we are getting something wrong") and threw, which was only
     // ever true while fathoming was aggressive enough to keep
     // LineSearch() away from those points -- it doubled as a bracket.
     // Now that subintervals are fathomed on a bound that is actually
     // valid [see cutEnvMin()], they legitimately stay alive longer and
     // the candidate does reach such points, so this has to be handled
     // rather than asserted away. Look for an r_min that IS feasible
     // inside this same subinterval, scanning left to right as the
     // preliminary recovery above does, and move the candidate there;
     // staying inside the subinterval keeps Q sorted, which relocating
     // anywhere in the whole window would not
     if( lagSol.getStatus() != 0 ) {
      if(!recover_candidate(p,200))return;
      }

     lgstat = lagSol.getStatus();
     lambda = lagSol.getLambda();

     HeurApprox = lagSol.getHeurVal();

     if( HeurApprox <
         HeurVal ) { //if we found a better feasible solution, we save it
      HeurVal = HeurApprox;
      // lagSol's own HeurVal (and hence the routing behind it) is reset
      // on every updrmin() call, so getHeurRSOLS() here is guaranteed to
      // be the routing that attains *this* HeurApprox, from the solve
      // just performed at Q[ p ].inter above -- not a stale one from a
      // different candidate rmin
      HeurSOLUTION = lagSol.getHeurRSOLS();
      }

     SPLabels = lagSol.getSPLabels();

     if(
      lgstat ==
      0 )  // this should be guaranteed by limitrmin and by the check just
           // above the re-optimization
     {

      lc.m = 0;
      lc.q = 0;

      ///////COMPUTATION OF NEW CUTS
      // compute the two new cuts (supporting lines) of d( . ) at
      // Q[p].inter, out of the just-computed optimal multiplier
      // lambda and shortest-path potentials SPLabels: the closed-
      // form Lagrangian relaxation of the DCR problem decomposes
      // additively over the arcs, so both the slope (lc.m) and
      // the intercept (lc.q) of the left cut are accumulated arc
      // by arc below (only arcs whose capacity exceeds the left
      // endpoint Q[0].rmin can contribute; each arc's closed-form
      // contribution depends on where Q[p].inter falls relative
      // to the arc's own capacity and to the breakpoints
      // zetam/zetap/zetaunico of its (piecewise) cost function)

      ///Left cut

      // computation of the value taking into account the contribution of each
      // arc
      // the intercepts are also summed arc by arc, since some of them cause
      // discontinuities.

      for( i = 0 ; i < numLinks ; i++ ) {
       const double m0 = lc.m , q0 = lc.q;
       // an arc whose capacity is Q[ 0 ].rmin is in the reduced graph at
       // r_min == Q[ 0 ].rmin, and one whose capacity is below x, however
       // little, is not at x: both have to give their line to the left cut,
       // which is not below d( . ) at Q[ 0 ].rmin otherwise
       if( Links[ i ].capacity >= Q[ 0 ].rmin ) {
        sqr =
         sqrt( lambda * MTU / Links[ i ].cost ); //sqrt(lambda * L / f_ij)

        //set to 0 the SP duals that are at +\infty
        if( SPLabels[ Links[ i ].endnode ] > 1e200 )
         SPLabels[ Links[ i ].endnode ] = 0;
        if( SPLabels[ Links[ i ].startnode ] > 1e200 )
         SPLabels[ Links[ i ].startnode ] = 0;

        d = -SPLabels[ Links[ i ].endnode ] +
            SPLabels[ Links[ i ].startnode ]; //d_i-d_j
        // the fixed cost of the arc shifts its reduced cost: everything
        // below is the closed form for the arc cost without it
        d += Links[ i ].fixed;

        if( d < -1e-10 ) //otherwise the contribution is certainly zero
        {
         if( lambda == 0 ) //first, simplified case
         {
          zetaunico = ( -d ) / Links[ i ].cost; //(d_j - d_i)/f_ij
          if( zetaunico - Q[ 0 ].rmin > zetaunico * eps &&
              zetaunico - Links[ i ].capacity < eps * Links[ i ].capacity &&
              zetaunico - Q[ p ].inter < eps * zetaunico ) {
           ms = ( Links[ i ].cost * Q[ 0 ].rmin + d ) /
                ( Q[ 0 ].rmin - Q[ p ].inter );
           lc.m += ms;
           lc.q += -ms * Q[ p ].inter;
           }

          if( Links[ i ].capacity >= Q[ 0 ].rmin &&
              zetaunico - Links[ i ].capacity > eps * zetaunico &&
              Q[ p ].inter > Links[ i ].capacity ) {
           if( zetaunico - Q[ p ].inter > zetaunico * eps ) {
            ms = ( Links[ i ].cost * Links[ i ].capacity + d ) /
                 ( Links[ i ].capacity - Q[ p ].inter );
            lc.m += ms;
            lc.q += -ms * Q[ p ].inter;
            }
           if( zetaunico - Q[ p ].inter < Q[ p ].inter * eps ) {
            ms = ( Links[ i ].cost * Q[ 0 ].rmin + d ) /
                 ( Q[ 0 ].rmin - Q[ p ].inter );
            lc.m += ms;
            lc.q += -ms * Q[ p ].inter;
            }
           }
          } //lambda = 0
         else //general case
         {
          barl = MTU / Links[ i ].speed + Links[ i ].delay +
                 Nodes[ Links[ i ].startnode ].delay;
          discrim =
           pow( lambda * barl + d , 2 ) - 4 * Links[ i ].cost * lambda * MTU;

          if( discrim > 0 ) //then zeta_\pm are well defined
          {
           zetap = ( -lambda * barl - d + sqrt( discrim ) ) /
                   ( 2 * Links[ i ].cost ); //larger root
           zetam = ( -lambda * barl - d - sqrt( discrim ) ) /
                   ( 2 * Links[ i ].cost ); //smaller root

           if(
            zetam - Links[ i ].capacity < eps * Links[ i ].capacity &&
            Links[ i ].capacity - sqr < eps * Links[ i ].capacity &&
            Q[ p ].inter - Links[ i ].capacity >
             eps *
              Links[ i ]
               .capacity ) {  // && Q[p].inter - Links[i].capacity >
                              // eps*Links[i].capacity
            ms = ( Links[ i ].cost * Links[ i ].capacity +
                   lambda * MTU / Links[ i ].capacity + lambda * barl + d ) /
                 ( Links[ i ].capacity - Q[ p ].inter );
            lc.m += ms;
            // c.q += (Links[i].cost * Links[i].capacity + lambda * MTU /
            // Links[i].capacity + lambda * barl + d) - ms * Links[i].capacity;
            lc.q += -ms * Q[ p ].inter;
            }

           if( sqr - Links[ i ].capacity < eps * sqr &&
               Links[ i ].capacity - zetap < eps * zetap &&
               Q[ p ].inter >=
                Links[ i ].capacity ) { //&& Q[p].inter >= Links[i].capacity
            if( Q[ p ].inter - zetap < Q[ p ].inter * eps ) {
             if( std::abs( sqr - Q[ p ].inter ) > eps * sqr ) {
              ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                     lambda * barl + d ) /
                   ( sqr - Q[ p ].inter );
              if( Links[ i ].cost - ms > eps * Links[ i ].cost &&
                  ms >= 0.1 ) {
               tildez = sqrt( ( lambda * MTU ) / ( Links[ i ].cost - ms ) );
               lc.q += Links[ i ].cost * tildez + lambda * MTU / tildez +
                       lambda * barl + d - tildez * ms;
               lc.m += ms;
               //std::cout << ms << std::endl;
               }
              else {
               lc.q +=
                ( Links[ i ].cost * Links[ i ].capacity +
                  lambda * MTU / Links[ i ].capacity + lambda * barl + d ) -
                ms * Links[ i ].capacity;
               lc.m += ms;
               //std::cout << ms << std::endl;
               }
              }
             }
            else {
             if( std::abs( sqr - Q[ p ].inter ) > eps * sqr ) {
              ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                     lambda * barl + d ) /
                   ( sqr - Q[ p ].inter );
              if( Links[ i ].cost - ms > eps * Links[ i ].cost &&
                  ms >= 0.1 ) {
               ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                      lambda * barl + d ) /
                    ( sqr - Q[ p ].inter );
               lc.m += ms;
               tildez = sqrt( ( lambda * MTU ) / ( Links[ i ].cost - ms ) );
               lc.q += Links[ i ].cost * tildez + lambda * MTU / tildez +
                       lambda * barl + d - tildez * ms;
               //std::cout << ms << std::endl;
               }
              }
             }
            }

           if( Links[ i ].capacity - zetap > eps * Links[ i ].capacity ) {
            if( Links[ i ].capacity - Q[ p ].inter >
                eps * Links[ i ].capacity ) {
             if( std::abs( sqr - Q[ p ].inter ) > eps * sqr ) {
              ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                     lambda * barl + d ) /
                   ( sqr - Q[ p ].inter );
              if( Links[ i ].cost - ms > eps * Links[ i ].cost &&
                  ms >= 0.1 ) { //-10
               lc.m += ms;
               tildez = sqrt( ( lambda * MTU ) / ( Links[ i ].cost - ms ) );
               lc.q += Links[ i ].cost * tildez + lambda * MTU / tildez +
                       lambda * barl + d - tildez * ms;
               //std::cout << ms << std::endl;
               }
              }
             }
            else {
             if( std::abs( sqr - Q[ p ].inter ) > eps * sqr ) {
              ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                     lambda * barl + d ) /
                   ( sqr - Q[ p ].inter );
              if( Links[ i ].cost - ms > eps * Links[ i ].cost &&
                  ms >= 0.1 ) {
               lc.m += ms;
               tildez = sqrt( ( lambda * MTU ) / ( Links[ i ].cost - ms ) );
               lc.q += Links[ i ].cost * tildez + lambda * MTU / tildez +
                       lambda * barl + d - tildez * ms;
               //std::cout << ms << std::endl;
               }
              }
             }
            }
           }  // if the points where the arc's contribution vanishes are well
             // defined
          //otherwise the contribution will be zero.
          } //case lambda > 0
         } //if d < 0
        } //only the arcs with capacity greater than the minimum feasible one!

       // the line of the arc has to be below its contribution on
       // [ Q[ 0 ].rmin , x ]; the cases above give it assuming the reduced
       // cost of the arc is not negative at x, which the labels need not
       // grant (e.g., at a node that the shortest path tree does not reach),
       // and leave out the arcs they do not cover: then the line is the
       // contribution at Q[ 0 ].rmin, below it since it does not decrease
       // with r_min [see line_below()]
       if( Links[ i ].capacity >= Q[ 0 ].rmin ) {
        const double dd = SPLabels[ Links[ i ].startnode ] -
                          SPLabels[ Links[ i ].endnode ];
        if( ! line_below( Links[ i ] , Nodes , MTU , lambda , dd ,
                          Q[ 0 ].rmin , Q[ p ].inter , lc.m - m0 ,
                          lc.q - q0 ) ) {
         lc.m = m0;
         lc.q = q0 + std::min( 0.0 , arc_cost( Links[ i ] , Nodes , MTU ,
                                               Q[ 0 ].rmin , lambda ) + dd );
         }
        }
       } //for all the arcs.

      //finally we have to sum the contributions of the function g(z).
      // g( r_min ) = lambda * burst / r_min - lambda * deadline +
      // SPLabels[ sink ] is the (always concave) burst term of
      // d( . ); its slope ms is added to the left cut lc, while
      // the right cut rc below is exactly its tangent at
      // Q[p].inter (a valid supporting line for the whole d( . )
      // on the right of Q[p].inter)

      ms = -lambda * Flow.burst / pow( Q[ p ].inter , 2 );
      lc.m += ms;
      lc.q += lambda * Flow.burst / Q[ p ].inter - lambda * Flow.deadline +
              SPLabels[ Flow.sinknode ] -
              Q[ p ].inter * ms; //g(r_min) - r_min * ms

      //right cut

      rc.m = -lambda * Flow.burst / pow( Q[ p ].inter , 2 );
      rc.q = lambda * Flow.burst / Q[ p ].inter - lambda * Flow.deadline +
             SPLabels[ Flow.sinknode ] - Q[ p ].inter * rc.m;

      //cout<< " the cuts produced: lc.m = "<<lc.m<<" lc.q = "<<lc.q<<endl;
      //cout<<" rc.m = "<<rc.m<<" rc.q = "<<rc.q<<endl;

      Q[ p ].Val = rc.q + Q[ p ].inter * rc.m; //take the value at the point.

      // rc is below d( . ) on [ x , +INF ) if no arc of the reduced graph at
      // x has a negative reduced cost there, since the reduced graph does
      // not grow and the cost of an arc does not decrease with r_min; the
      // labels need not grant it, and then the contribution of such an
      // arc at x, which does not decrease either, is added to it
      for( i = 0 ; i < numLinks ; i++ )
       if( Links[ i ].capacity >= Q[ p ].inter ) {
        const double pt = SPLabels[ Links[ i ].startnode ] > 1e200 ? 0 :
                          SPLabels[ Links[ i ].startnode ];
        const double ph = SPLabels[ Links[ i ].endnode ] > 1e200 ? 0 :
                          SPLabels[ Links[ i ].endnode ];
        rc.q += std::min( 0.0 , arc_cost( Links[ i ] , Nodes , MTU ,
                                          Q[ p ].inter , lambda ) + pt - ph );
        }
      Q[ p ].solflag = 1;



      ObjVal = Q[ p ].Val;

      if( Q[ p ].Val < BestUB ) {
       BestUB = Q[ p ].Val;
       BestUBrmin = Q[ p ].inter;
       }

      /*<convexity holds when lc.m <= rc.m; now rc.m is negative and lc.m
        is obtained by summing positive terms, so in fact the only case in
        which convexity can hold is when they are equal.*/
      // NB: despite its name, nonConvexflag == 1 here signals the
      // (locally) *convex* case (lc and rc coincide): see the
      // "CONVEX CASE" branch below, which is taken precisely
      // when nonConvexflag != 0

      if( lc.m == rc.m && lc.q == rc.q )
       nonConvexflag = 1; //FIXME: equality up to rounding errors
      else
       nonConvexflag = 0;

      // Count new supporting lines once, independently of how many
      // subintervals receive a copy. Never insert half a nonconvex pair.
      const int new_cuts = nonConvexflag ? 1 : 2;
      if( new_cuts > f_max_cuts - f_generated_cuts ) {
       f_cut_budget_reached = true;
       p = LineSearch();
       approx = ApproxVal;
       break;
      }
      f_generated_cuts += new_cuts;

      /////////NON-CONVEX CASE
      // a genuinely new breakpoint is needed: split Q[p] into two
      // subintervals at Q[p].inter (the new one, I, inherits the
      // "left" part), and propagate lc/rc as new candidate cuts
      // to, respectively, every subinterval to the left/right of
      // the split point.
      //
      // Each cut stays below d( . ) on the subinterval it is given to. Let
      // x = Q[ p ].inter. For any labels pi with pi( source ) = 0, the cost
      // of a path is pi( sink ) plus the reduced costs of its arcs, hence
      // not below pi( sink ) plus the sum over the arcs of the reduced graph
      // of min( 0 , reduced cost ), their contribution. rc is below d( . ) on
      // [ x , +INF ): there the reduced graph has no more arcs and no arc a
      // smaller cost than at x, so each contribution is not below its value
      // at x, which rc adds for the arcs whose reduced cost is negative at
      // x, and the burst term g( . ), convex, is above its tangent at x. lc
      // is below d( . ) on [ Q[ 0 ].rmin , x ]: the line of each arc is
      // below its contribution there [see line_below()], and the tangent of
      // g( . ) at x is below g( . ). Q[ 0 ].rmin never decreases,
      // so this holds on the range of every later partition too. Since
      // Q[ p - 1 ].rmin <= x <= Q[ p ].rmin [see above] and Q is sorted,
      // after the insertion Q[ 1 ], ..., Q[ p ] lie in [ Q[ 0 ].rmin , x ]
      // and get lc, Q[ p + 1 ], ... lie in [ x , +INF ) and get rc, and the
      // two halves of the old Q[ p ] keep its cuts, which were below d( . )
      // on all of it; hence Q stays sorted as well. A point out of the
      // subinterval would instead give lc to subintervals on its right, and
      // the cuts of the old Q[ p ] to a piece that is not inside it

      if( nonConvexflag ==
          0 ) //add the new point to Q and the cuts it produces
      {

       BenBound::SubInterval I;

       I.Cuts.resize( Q[ p ].Cuts.size() );

       for( i = 0 ; i < Q[ p ].Cuts.size() ; i++ ) {
        I.Cuts[ i ].m =
         Q[ p ]
          .Cuts[ i ]
          .m; //initialize with the cuts of the subinterval it was contained in
        I.Cuts[ i ].q = Q[ p ].Cuts[ i ].q;
        }

       I.rmin = Q[ p ].inter;
       I.Val = Q[ p ].Val;
       I.inter = Q[ p ].inter; //for now, the solution is exactly this!
       I.interVal = Q[ p ].interVal;
       I.lbBound = -Inf< double >();  // claims nothing until LineSearch()
                                      // recomputes it from this
                                      // subinterval's own cuts
       I.pCut.m = Q[ p ].pCut.m; //we also copy the cuts that define it
       I.pCut.q = Q[ p ].pCut.q; //from which the LS will start.
       I.mCut.m = Q[ p ].mCut.m;
       I.mCut.q = Q[ p ].mCut.q;
       I.bisect_retries = 0;  // a fresh, tighter subinterval gets its
                              // own fallback budget
       I.solflag = 1;
       I.branchedflag = 0;
       I.infeasflag = 0;

       if( Q[ p ].Cuts.size() == 1 ) {
        Q[ p ].mCut.q = rc.q;
        Q[ p ].mCut.m = rc.m;

        I.mCut.q = lc.q;
        I.mCut.m = lc.m;
        }  // if we were in the case defined by a single cut, now we also have
          // the other one

       // A split at a point that IS one of the subinterval's own endpoints
       // does not narrow anything: the piece inserted here is zero-width
       // and the original subinterval survives unchanged. The partition
       // still grows by one, which matters for the no-progress valve
       // below -- it treats a growing Q as evidence of ongoing work, and
       // on a degenerate split that evidence is false
       degenerateSplit = ( ( Q[ p ].inter <= Q[ p - 1 ].rmin ) ||
                           ( Q[ p ].inter >= Q[ p ].rmin ) );

       Q.insert( Q.begin() + p , I );
       Qsize++;

       //add lc to all points on the left:

       for(
        i = 1; i <= p;
        i++ ) //not at pos 0, since it does not really represent a subinterval
       {
        Q[ i ].Cuts.push_back( lc );
         }

       //add rc to all points on the right:

       for( i = p + 1 ; i < Qsize ; i++ ) {
        Q[ i ].Cuts.push_back( rc );
        }

       if( checkQ )   // see setCheckPartition()
        for( i = 1 ; i < Qsize ; i++ )
         if( Q[ i ].rmin < Q[ i - 1 ].rmin ) {
          ++unsortedSplits;
          break;
          }

       } //if non convex.

      ///  ///CONVEX CASE: no new point is added to Q, only the cuts
      ///  ///produced at
      /// each pre-existing position
      else {
       /*cout<<"convex case"<<endl;*/
       is_convex_iteration = true;

       if( Q[ p ].Cuts.size() == 1 ) {
        Q[ p ].mCut.q = rc.q;
        Q[ p ].mCut.m = rc.m;
        }  // if we were in the case defined by a single cut, now we also have
          // the other one

       for( i = 1 ; i < Qsize ; i++ ) {
        Q[ i ].Cuts.push_back(
         lc ); //also at position p, since it had not been added before
        }
       } // if convex
      } //if the Lagrangian finds a solution
     else {
      // No feasible r_min was found anywhere in this subinterval, so no
      // cut can be built from it and there is no point coming back:
      // retire it and let LineSearch() pick another one.
      //
      // Deliberately, lbBound is left exactly as it was rather than set
      // to +INF. Setting it would assert that nothing in this
      // subinterval can beat the incumbent -- which would be true if the
      // subproblem really were infeasible throughout, but all that is
      // known here is that a finite scan did not find a feasible point.
      // On a false negative that assertion would discard the optimum and
      // put back exactly the class of invalid lower bound this code was
      // fixed to stop producing. Keeping the old lbBound instead costs
      // only tightness: the global bound stays where it was, so the flow
      // ends up reporting an honest open gap rather than a wrong proof
      Q[ p ].branchedflag = 1;
      }
     } //if we had not already solved for that value

    //next line originally not in the code
    //if(Q[p].solflag == 1){noLSneeded = 1;}

    if( noLSneeded == 0 ) //if(noLSneeded == 0)
    {
     p = LineSearch();
     //if(Q.size()==2||Q.size()==3) cout<<"P = "<<p<<endl;

     }

    // BestLB is NOT updated from Q[ p ].interVal here. interVal is the cut
    // model read at this subinterval's candidate point only, so it is not a
    // lower bound on the optimum over the whole domain -- raising BestLB to
    // it (and the ratchet below never lowers it again) is precisely what
    // produced "solved" flows whose reported lower bound sat above the true
    // optimum. LineSearch() already sets BestLB, from the minimum of the
    // per-subinterval lbBound, which is a valid bound [see cutEnvMin()]

    ObjVal = Q[ p ].Val;

    approx =
     Q[ p ].interVal; //improve our estimates with the values given by the LS

    //std::cout << "OV = " << ObjVal << std::endl;

    if( approx > 1 )
     releps = approx; //relative precision
    else
     releps = 1;

    // stopping criteria: either this iteration made no progress at all on
    // both bounds (HUB/BLB are the bounds at loop entry), or the
    // relative gap between the best upper and lower bound has closed to
    // within eps.
    //
    // The upper bound used here is HeurVal, *not* BestUB: BestUB is
    // Q[ p ].Val, a Lagrangian-relaxation value alpha + lambda * beta for
    // whatever candidate attained it, which equals the candidate's actual
    // (achievable) cost alpha only when beta == 0 there. Whenever the line
    // search lands on a "convex case" point (a single, exact supporting
    // line, no further subdivision needed), Q[ p ].interVal trivially
    // equals Q[ p ].Val in that very same iteration, so BestUB and BestLB
    // coincide immediately regardless of whether lambda is anywhere near
    // the true dual-maximizing multiplier for that r_min -- e.g. a
    // candidate with beta strictly negative (feasible, but with slack, so
    // its lambda has NOT yet been pushed down to the point of exact
    // complementary slackness) can trigger this "gap closed" check while
    // its real cost is nowhere near BestLB. HeurVal cannot suffer from
    // this: it is only ever updated from a candidate DCRLagrangianSolver
    // itself verified delay-feasible (beta < 0), so it is always alpha,
    // the genuine achievable cost, never a dual value in disguise.
    //
    // Both criteria below also double as safety valves bounding how far
    // LineSearch() can push r_min: without them it can keep proposing
    // candidates past the point where the Lagrangian subproblem is still
    // well-posed, reaching an r_min the reduced graph cannot support at
    // all and running straight into the "no solution" logic_error thrown
    // further down. So, imprecise as they are as *convergence* signals,
    // they are load-bearing as *bracket* ones and must stay.
    //
    // The "no progress" check itself requires a few CONSECUTIVE
    // no-progress iterations, not just one, before it fires: a single
    // static iteration is not reliable evidence that nothing more is
    // achievable -- e.g. the bisection fallback in LineSearch() can
    // leave both bounds unchanged for one iteration while it is still
    // partway through narrowing towards a materially better point on
    // the next one. It also does not count an iteration as "no
    // progress" if the search tree itself grew (Q gained a subinterval):
    // best-first exploration can spend many iterations refining a
    // *different*, still-unresolved region before it finally overtakes
    // the current BestLB/HeurVal, and that region visibly growing is
    // real, ongoing work, not stagnation -- treating it as "no progress"
    // would cut off a search that is actively still narrowing down
    // towards a better bound elsewhere in the tree.
    //
    // A small, bounded amount of extra patience (capped, like the other
    // criteria, well short of the 5000-iteration limit) avoids declaring
    // convergence prematurely without reopening the crash this valve
    // exists to prevent
    if( HeurVal == HUB && BestLB == BLB &&
        ( ( Q.size() == QszEntry ) || degenerateSplit ) ) {
     if( ++no_progress_streak >= 3 )
      solvedflag = 1;
     }

    else
     no_progress_streak = 0;

    // A run of splits that narrow nothing is its own stopping signal,
    // independent of the bounds: the candidate keeps landing on one of
    // its subinterval's endpoints, so every split inserts a zero-width
    // piece and the partition grows without a single subinterval getting
    // smaller. The valve above cannot catch this on its own, because it
    // also demands that both bounds sit still, and they can keep
    // twitching while nothing of substance happens. Observed on
    // w1_300_04 flow 69: 2255 subintervals, the same window
    // [4232.17,9998] and the same candidate 9998 throughout, the bound
    // frozen at 13129.1 from iteration ~500 to the 5000-iteration cap.
    // A real split resets the count, so a search still refining
    // anywhere is never cut off by this
    if( degenerateSplit ) {
     if( ++degenerate_streak >= 100 )
      solvedflag = 1;
     }
    else
     degenerate_streak = 0;

    if( ( HeurVal - BestLB ) / HeurVal < eps ) {
     solvedflag = 1;
     }

    if( noLiveSubInterval )  // no subinterval left to explore
     solvedflag = 1;

    counter_ite_Ben++; //number of points visited

    // if(Q.size()==2||Q.size()==3) cout<<"number of points = "<<Q.size()<<"
    // with rmin = "<<rmin<<endl;

    // }while(solvedflag == 0 && abs(ObjVal - approx) > eps * releps); (before
    // on the code)
    } while( solvedflag == 0 &&
            ( std::abs( ObjVal - approx ) > eps * releps / 100 ) &&
            counter_ite_Ben < 5000 );
   //std::cout << "HV = " << HeurVal << std::endl;
   //}while(counter_ite_Ben<100 && abs(BestUB-BestLB)>eps*BestUB);

   if( solvedflag == 0 )
    ObjVal = approx; //in any case we must return an LB!

   rmin = Q[ p ].inter;

   // Q[ p ] here is simply wherever the last LineSearch() call landed,
   // which is *not* necessarily the point that attained BestUB: the
   // stopping criteria above can (and on some instances do) fire while
   // the line search is sitting on a different, worse-or-infeasible-
   // looking subinterval than the one that produced the best primal
   // value seen so far. Reporting rmin (and hence extracting SOLUTION
   // below) from the wrong point makes get_ub()/has_var_solution() see
   // an inconsistent, possibly DCR-infeasible routing even though a
   // genuinely feasible one at value BestUB was found earlier in this
   // very call: use that point instead, whenever one was recorded
   if( BestUBrmin > 0 )
    rmin = BestUBrmin;
   //cout << "Q[p].Val = " << Q[p].Val << endl;
   //cout << "rmin = " << rmin << endl;

   } //if there are no errors
  } //if the problem was not already solved

 //SOL_VALUE = ObjVal;//lagSol.getObjVal();
 //std::cout << "BUB=" << BestUB << " BLB=" << BestLB << std::endl;
 //std::cout << "GAP=" << std::abs(getUB() - getLB())/getUB() << std::endl;

 // the line search above can leave lagSol's internal state (path[],
 // Linksp[].rstar, ...) corresponding to an rmin different from the one
 // just reported: the "already solved, nudge the point and just check
 // isFeasible()" shortcut a few lines above updates lagSol's rmin and
 // probes feasibility without a full Solve(), so if that happens to be
 // the last thing done before this point is accepted, lagSol's solution
 // reflects Inizial()'s quick initial trial rather than a converged
 // shortest path at the *reported* rmin. Force one final, full solve at
 // the exact value being reported so the primal solution extracted below
 // is always internally consistent with it (updrmin() is a cheap no-op,
 // and Solve() likewise, when lagSol is already solved for this rmin, so
 // this only does real work in the mismatched case)
 lagSol.updrmin( rmin );
 lagSol.Solve();
 if(oracle_failed()) return;

 SOLUTION = lagSol.getRSOLS();

 }

bool BenBound::recover_candidate(int & interval,int probes)
{
 ++f_recovery_stats.attempts;
 const double lo=Q[interval-1].rmin,hi=Q[interval].rmin;
 auto solve=[&](double candidate,int target) {
  checkDeadline();lagSol.updrmin(candidate);lagSol.Solve();
  counter_ite_Lag+=lagSol.getNumIte();
  if(oracle_failed())return false;
  if(lagSol.getStatus()!=DCRLagrangianSolver::OK)return false;
  if(interval!=target)++f_recovery_stats.relocations;
  interval=target;Q[target].inter=candidate;Q[target].solflag=0;
  Q[target].branchedflag=0;Q[target].infeasflag=0;return true;
 };
 if(const auto candidate=lagSol.feasibleRateCandidate(lo,hi)) {
  ++f_recovery_stats.capacity_candidates;
  if(solve(*candidate,interval))return true;
  if(BenStat==Uncertified)return false;
 }
 // The selected piece can be entirely infeasible while another piece is
 // feasible. Relocate BOTH the candidate and its interval index so new
 // cuts are never attached to the wrong side of a partition breakpoint.
 if(const auto candidate=lagSol.feasibleRateCandidate(Q.front().rmin,Q.back().rmin)) {
  ++f_recovery_stats.capacity_candidates;
  auto target=std::lower_bound(Q.begin()+1,Q.end(),*candidate,
              [](const auto & piece,double point){return piece.rmin<point;});
  if(target!=Q.end() && solve(*candidate,int(target-Q.begin())))return true;
  if(BenStat==Uncertified)return false;
 }
 // Conservative fallback if the capacity search cannot propose a point.
 // Historical isFeasible(): true means INFEASIBLE. Never skip a feasible
 // probe or consume stale labels/rates after unsuccessful recovery.
 for(int k=0;k<=probes;++k) {
  ++f_recovery_stats.grid_probes;
  const double candidate=lo+(hi-lo)*double(k)/probes;
  lagSol.updrmin(candidate);
  const bool infeasible=lagSol.isFeasible();
  if(oracle_failed())return false;
  if(infeasible)continue;
  if(solve(candidate,interval))return true;
  if(BenStat==Uncertified)return false;
 }
 BenStat=Uncertified;f_branch_result={};return false;
}

// A failed oracle cannot certify infeasibility or supply cuts/primal data.
bool BenBound::oracle_failed()
{
 const auto status = lagSol.getStatus();
 if(status == DCRLagrangianSolver::OK || status == DCRLagrangianSolver::Infeasible)
  return false;
 BenStat = Uncertified;
 f_branch_result = {};
 SOLUTION.clear();
 HeurSOLUTION.clear();
 BestLB = -Inf<double>();
 BestUB = HeurVal = Inf<double>();
 return true;
}

void BenBound::refresh_interval_bound(int i)
{
 // Recomputing the envelope minimum for every subinterval on every
 // iteration is what makes LineSearch() quadratic: each call is linear
 // in the cut list, both the list and the partition grow by one per
 // iteration, and on a flow that runs to the iteration cap that is the
 // whole running time. Nearly all of that work changes nothing.
 //
 // A cut added since the last reading can only raise this subinterval's
 // envelope -- cuts are never removed -- so the reading stays a valid
 // lower bound whatever happens, and the only question is whether it is
 // still the tightest one. It cannot have moved unless one of the new
 // cuts rises above the old reading AT THE POINT where it was taken, so
 // checking the new cuts (and pCut/mCut, which are read alongside Cuts
 // and can change without Cuts growing) at that single abscissa decides
 // it in O( new cuts ) instead of O( all cuts ). A full recomputation
 // then happens only where the answer can actually differ
 const double a = Q[ i - 1 ].rmin , b = Q[ i ].rmin;
 bool recompute = !Q[i].lbValid ||
                  ( Q[ i ].lbA != a ) || ( Q[ i ].lbB != b ) ||
                  Q[i].lbPm != Q[i].pCut.m || Q[i].lbPq != Q[i].pCut.q ||
                  Q[i].lbMm != Q[i].mCut.m || Q[i].lbMq != Q[i].mCut.q ||
                  ( Q[ i ].lbCuts > Q[ i ].Cuts.size() );

 if( ! recompute ) {
  const double x = Q[ i ].lbArg;
  const double cur = Q[ i ].lbBound;

  for( std::size_t k = Q[ i ].lbCuts ;
       ( k < Q[ i ].Cuts.size() ) && ( ! recompute ) ; k++ )
   if( Q[ i ].Cuts[ k ].q + Q[ i ].Cuts[ k ].m * x > cur )
    recompute = true;

  if( ! recompute )
   Q[ i ].lbCuts = Q[ i ].Cuts.size();   // reading provably unchanged
  }

 if( recompute ) {
  ++f_envelope_recomputations;
  Q[ i ].lbBound = cutEnvMin( i );
 } else ++f_envelope_cache_hits;
}

void BenBound::prepare_branch_result()
{
 if( ! f_collect_branch_paths || BenStat != OK || f_branch_result.available )
  return;
 // The primary primal routing stays at its own best point. Revisit the
 // final master only if the caller still has an open gap after Solve().
 double candidate = rmin;
 double master_lb = Inf< double >();
 for( std::size_t i = 1 ; i < Q.size() ; ++i ) {
  refresh_interval_bound(int(i));
  if( std::isfinite( Q[ i ].lbBound ) && Q[ i ].lbBound < master_lb ) {
   master_lb = Q[ i ].lbBound;
   candidate = Q[ i ].lbArg;
   }
  }
 if( std::isfinite( master_lb ) )
  BestLB = std::max( BestLB , master_lb );
 evaluate_branch_candidate( candidate );
}

void BenBound::evaluate_branch_candidate( double candidate , double master_bound )
{
 if( ! f_collect_branch_paths || ( BenStat != OK ) ||
     ! std::isfinite( candidate ) || candidate <= 0 )
  return;
 const auto cached = f_probe_cache.find(candidate);
 if(cached != f_probe_cache.end()) {
  checkDeadline();
  ++f_probe_cache_hits;
  f_branch_result = cached->second;
 } else {
  lagSol.updrmin(candidate);
  lagSol.Solve();
  if(oracle_failed()) return;
  if(lagSol.getStatus() == DCRLagrangianSolver::OK &&
     lagSol.getHeurVal() < HeurVal) {
   HeurVal = lagSol.getHeurVal();
   HeurSOLUTION = lagSol.getHeurRSOLS();
  }
  capture_branch_result(candidate);
  if(f_branch_result.available && f_branch_result.local_converged)
   f_probe_cache.emplace(candidate,f_branch_result);
 }
 // Bounds/primal quality can improve since the cached oracle evaluation.
 f_branch_result.primal_value = HeurVal;
 f_branch_result.lower_bound = std::max( getLB() , master_bound );
 f_branch_result.dual_converged = f_branch_result.available &&
  f_branch_result.local_converged &&
  std::abs( f_branch_result.value - f_branch_result.lower_bound ) <=
   eps * std::max( 1.0 , std::abs( f_branch_result.value ) );
}

void BenBound::begin_point_master()
{
 BenStat=OK;
 rmin=std::max({Flow.rate,Flow.burst/Flow.deadline,MTU/Flow.deadline});
 if(SOLUTION.size()!=std::size_t(numLinks))SOLUTION.assign(numLinks,0);
 if(HeurSOLUTION.size()!=std::size_t(numLinks))HeurSOLUTION.assign(numLinks,0);
}

void BenBound::publish_point_master(double lower,double candidate)
{
 BestLB=ApproxVal=lower;rmin=candidate;
 BestUB=HeurVal;
}

/*--------------------------------------------------------------------------*/
/*--------------------------- REUSE OF THE CUTS ----------------------------*/
/*--------------------------------------------------------------------------*/

BenBound::CutMemory BenBound::getCutMemory() const
{
 CutMemory mem;
 if( ( Links == 0 ) || ( Nodes == 0 ) || ( Q.size() < 2 ) )
  return( mem );

 mem.numNodes = numNodes;
 mem.numLinks = numLinks;
 mem.MTU = MTU;
 mem.source = Flow.sourcenode;
 mem.sink = Flow.sinknode;
 mem.burst = Flow.burst;
 mem.rate = Flow.rate;
 mem.deadline = Flow.deadline;
 for( int i = 0 ; i < numLinks ; ++i ) {
  mem.startnode.push_back( Links[ i ].startnode );
  mem.endnode.push_back( Links[ i ].endnode );
  mem.cost.push_back( Links[ i ].cost );
  mem.fixed.push_back( Links[ i ].fixed );
  mem.delay.push_back( Links[ i ].delay );
  mem.speed.push_back( Links[ i ].speed );
  mem.capacity.push_back( Links[ i ].capacity );
  }
 for( int i = 0 ; i < numNodes ; ++i )
  mem.nodeDelay.push_back( Nodes[ i ].delay );

 // The old path-tangent cuts are useful candidate hints but can overestimate
 // d on nonconvex pieces. Export only interval-certified affine minorants.
 // Cover the ENTIRE rate domain, including ranges trimmed by initialization.
 const double lo=std::max({Flow.rate,Flow.burst/Flow.deadline,MTU/Flow.deadline});
 double hi=lo;
 for(int a=0;a<numLinks;++a) hi=std::max(hi,Links[a].capacity);
 mem.lo=lo;mem.certified=true;mem.affine_pool=inherited_affine_pool;
 std::vector<double> endpoints{lo,hi};
 for(const auto & interval:Q) if(interval.rmin>lo && interval.rmin<hi) endpoints.push_back(interval.rmin);
 for(const auto & cut:inherited_affine_pool) {
  if(cut.lo>lo && cut.lo<hi) endpoints.push_back(cut.lo);
  if(cut.hi>lo && cut.hi<hi) endpoints.push_back(cut.hi);
 }
 std::sort(endpoints.begin(),endpoints.end());
 endpoints.erase(std::unique(endpoints.begin(),endpoints.end()),endpoints.end());
 if(endpoints.size()==1) endpoints.push_back(hi);
 const double multiplier=std::max(0.0,lagSol.currentMultiplier());
 for(std::size_t k=1;k<endpoints.size();++k) {
  const double a=endpoints[k-1],b=endpoints[k];
  auto cut=DCRAffineMaster::build(a,b,a+(b-a)/2,multiplier,Flow,MTU,
           std::span<const DCR::DCRLink>(Links,numLinks),
           std::span<const DCR::DCRNode>(Nodes,numNodes),getDeadline());
  if(cut) mem.affine_pool.push_back(*cut);
  mem.hi.push_back(b);mem.cuts.emplace_back();
  for(const auto & c:mem.affine_pool) if(c.lo<=a && c.hi>=b) {
   const long double intercept=static_cast<long double>(c.value)-static_cast<long double>(c.slope)*c.anchor;
   const long double scale=std::max({1.0L,std::abs(intercept),std::abs(static_cast<long double>(c.slope)*b)});
   const double q=DCRCertificate::down(double(intercept-64*std::numeric_limits<double>::epsilon()*scale));
   mem.cuts.back().push_back({c.slope,q});
  }
 }
 return( mem );
 }

/*--------------------------------------------------------------------------*/

bool BenBound::seedCuts( const CutMemory & mem )
{
 hasSeed = false;

 if( !mem.certified || mem.empty() || ( Links == 0 ) || ( Nodes == 0 ) )
  return( false );

 // the same instance, save for the capacities...
 if( ( mem.numNodes != numNodes ) || ( mem.numLinks != numLinks ) ||
     ( mem.MTU != MTU ) || ( mem.source != Flow.sourcenode ) ||
     ( mem.sink != Flow.sinknode ) || ( mem.burst != Flow.burst ) ||
     ( mem.rate != Flow.rate ) || ( mem.deadline != Flow.deadline ) )
  return( false );

 for( int i = 0 ; i < numLinks ; ++i )
  if( ( mem.startnode[ i ] != Links[ i ].startnode ) ||
      ( mem.endnode[ i ] != Links[ i ].endnode ) ||
      ( mem.delay[ i ] != Links[ i ].delay ) )
   return( false );

 // ...with costs that are nowhere smaller (r >= 0, so d( . ) does not
 // decrease when a cost increases)
 for( int i = 0 ; i < numLinks ; ++i )
  if( ( Links[ i ].cost < mem.cost[ i ] ) ||
      ( Links[ i ].fixed < mem.fixed[ i ] ) )
   return( false );

 for( int i = 0 ; i < numNodes ; ++i )
  if( mem.nodeDelay[ i ] != Nodes[ i ].delay )
   return( false );

 // ...and nowhere more capacity or speed than there was
 for( int i = 0 ; i < numLinks ; ++i )
  if( ( Links[ i ].capacity > mem.capacity[ i ] ) ||
      ( Links[ i ].speed > mem.speed[ i ] ) )
   return( false );

 seedMem = mem;
 inherited_affine_pool=mem.affine_pool;
 hasSeed = true;
 return( true );
 }

/*--------------------------------------------------------------------------*/

void BenBound::applyHint( void )
{
 if( ! hasHint )
  return;
 hasHint = false;   // it is used once

 // only in the general case, where Inizial() has left the partition
 // { Q[ 0 ] , Q[ 1 ] } and the starting point still has to be evaluated
 if( ( BenStat != 0 ) || ( solvedflag != 0 ) || ( Q.size() != 2 ) ||
     ( Q[ 1 ].solflag == 1 ) )
  return;

 if( ! ( ( rminHint > Q[ 0 ].rmin ) && ( rminHint < Q[ 1 ].rmin ) ) )
  return;

 Q[ 1 ].inter = rminHint;
 ++hintUsed;
 }

/*--------------------------------------------------------------------------*/

void BenBound::applySeed( void )
{
 if( ! hasSeed )
  return;
 hasSeed = false;   // it is used once

 // only the general case, where Inizial() has left the partition { Q[ 0 ],
 // Q[ 1 ] } and the starting point still has to be evaluated
 if( ( BenStat != 0 ) || ( solvedflag != 0 ) || ( Q.size() != 2 ) ||
     ( Q[ 1 ].solflag == 1 ) )
  return;

 const CutMemory & M = seedMem;
 const double L = Q[ 0 ].rmin;
 const double R = Q[ 1 ].rmin;
 if( ! ( R > L ) )
  return;

 const SubInterval T = Q[ 1 ];   // what Inizial() has built

 // the new breakpoints: those of the old partition that are in ( T.inter ,
 // R ) (the first piece keeps the point Inizial() has found feasible to
 // start from), and R
 std::vector< double > bp;
 for( double b : M.hi )
  if( ( b > T.inter ) && ( b < R ) )
   bp.push_back( b );
 bp.push_back( R );

 const double oldHi = M.hi.back();

 auto same = []( const DCRLagrangianSolver::LinearCut & a ,
                 const DCRLagrangianSolver::LinearCut & b ) {
  return( ( a.m == b.m ) && ( a.q == b.q ) );
  };

 std::vector< SubInterval > nq;
 nq.push_back( Q[ 0 ] );

 double a = L;
 for( double b : bp ) {
  SubInterval P = T;
  P.rmin = b;
  P.inter = ( nq.size() == 1 ) ? T.inter : a;
  P.lbBound = -Inf< double >();
  P.lbArg = 0;
  P.lbCuts = 0;
  P.lbA = P.lbB = 0;
  P.solflag = 0;
  P.branchedflag = 0;
  P.Val = Inf< double >();
  P.bisect_retries = 0;

  // the cuts of the old partition that are valid on the whole of the piece:
  // those in every old subinterval that has a point in common with it, if
  // the old partition covers it. The first subinterval is [ lo , hi ], with
  // its left end, and every other one ( left , right ]: d( . ) jumps up
  // where r_min passes a capacity, so a subinterval that is a single point
  // (the first one) may hold d( . ) below the rest, and one that is empty
  // ( left == right ) holds nothing. The comparisons are exact, as a
  // tolerance would leave out a subinterval the piece meets and keep cuts
  // that are not valid on all of it
  const bool closed = ( nq.size() == 1 );  // the piece is [ a , b ]
  std::vector< DCRLagrangianSolver::LinearCut > seeds;
  if( ( a >= M.lo ) && ( b <= oldHi ) ) {
   bool first = true;
   for( std::size_t j = 0 ; j < M.hi.size() ; ++j ) {
    const double left = ( j == 0 ) ? M.lo : M.hi[ j - 1 ];
    const double right = M.hi[ j ];
    const double low = std::max( a , left ) , up = std::min( b , right );
    // low is in both if each of them that starts there has its left end
    const bool low_in = ( ( a < left ) || closed ) &&
                        ( ( left < a ) || ( j == 0 ) );
    if( ! ( ( low < up ) || ( ( low == up ) && low_in ) ) )
     continue;                       // no point in common
    if( first ) {
     seeds = M.cuts[ j ];
     first = false;
     }
    else {
     std::vector< DCRLagrangianSolver::LinearCut > keep;
     for( const auto & s : seeds )
      for( const auto & o : M.cuts[ j ] )
       if( same( s , o ) ) {
        keep.push_back( s );
        break;
        }
     seeds = std::move( keep );
     }
    }
   }

  // the seeded cuts go first, the cuts Inizial() has built stay the last
  std::vector< DCRLagrangianSolver::LinearCut > all;
  for( const auto & s : seeds ) {
   bool dup = false;
   for( const auto & t : T.Cuts )
    if( same( s , t ) ) {
     dup = true;
     break;
     }
   if( ! dup )
    all.push_back( s );
   }
  all.insert( all.end() , T.Cuts.begin() , T.Cuts.end() );
  P.Cuts = std::move( all );

  nq.push_back( std::move( P ) );
  a = b;
  }

 Q = std::move( nq );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ DESTRUCTOR --------------------------------*/
/*--------------------------------------------------------------------------*/

// releases all dynamically allocated memory

BenBound::~BenBound()
{
 clean_up();
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

// deep-copies the link/node/flow data passed to LoadProblem() into the
// Links/Nodes/Flow data members (numLinks/numNodes must already be set)

// void BenBound::copyDataArray(DCR::DCRFlow flow, DCR::DCRLink *links,
// DCR::DCRNode *nodes)
void BenBound::copyDataArray( DCR::DCRFlow flow ,
                              std::vector< DCR::DCRLink > links ,
                              std::vector< DCR::DCRNode > nodes )
{

 int i;
 Links = new DCR::DCRLink[ numLinks ];
 Nodes = new DCR::DCRNode[ numNodes ];

 Flow = flow;

 for( i = 0 ; i < numLinks ; i++ ) {
  Links[ i ].startnode = links[ i ].startnode;
  Links[ i ].endnode = links[ i ].endnode;
  Links[ i ].speed = links[ i ].speed;
  Links[ i ].capacity = links[ i ].capacity;
  Links[ i ].delay = links[ i ].delay;
  Links[ i ].cost = links[ i ].cost; //Flow.costs[i];
  Links[ i ].fixed = links[ i ].fixed;
  }

 for( i = 0 ; i < numNodes ; i++ ) {
  Nodes[ i ].delay = nodes[ i ].delay;
  }
 }


/*--------------------------------------------------------------------------*/

/// exact line search over all subintervals of Q
/** For each subinterval Q[ i ] (i >= 1) that has not been fathomed
 * (branchedflag == 0), finds the point interx in [ Q[ i - 1 ].rmin ,
 * Q[ i ].rmin ] where the upper envelope of the two "running" cuts
 * pCut/mCut (updated via UpdCut() as the search progresses) meets the
 * highest of all the cuts currently stored in Q[ i ].Cuts; this is the
 * exact minimizer, restricted to the subinterval, of the piecewise-
 * linear model of the (locally convex, once restricted to a single
 * subinterval) dual function. If the intersection falls outside the
 * subinterval, the corresponding endpoint is used instead. Special-cased
 * is the leftmost subinterval (i == 1) when all its cuts still have
 * positive slope: in that case no interior minimizer exists yet
 * (infeasflag is set) and the subinterval's candidate value is simply
 * its left endpoint.
 *
 * Once every subinterval has been processed, the one with the smallest
 * interVal is the best current candidate for the global optimum: its
 * value updates BestLB (a valid lower bound, since interVal is the value
 * of a piecewise-linear *under*-estimator... actually an upper envelope
 * of supporting lines, hence itself a lower bound on d( . )) and
 * ApproxVal, and its position in Q is returned so that Solve() knows at
 * which r_min to (re)solve the Lagrangian subproblem next. While
 * scanning, subintervals whose interVal already exceeds the best known
 * upper bound BestUB are fathomed (branchedflag = 1) since they cannot
 * possibly contain a better solution. */

int BenBound::LineSearch()
{
 int i , j;
 double interx;
 double interxApprox;
 double interxVal;
 double someinter;
 int maxpos;
 double
  max; //in reality this will then be the minimum of the maximum function
 double min;
 int minpos;
 double releps;
 int counter = 0;

 int corrflag = 0;
 int minconflag = 0;
 int isize;
 int branchcounter = 0;

 for(
  i = 1; i < Q.size();
  i++ ) //for every subinterval except the one at position 0, we perform an LS
 {
  //poscounter = 0;
  isize = Q[ i ].Cuts.size();
  max = -Inf< double >(); //reinitialize it to be safe.
  // maxpos must be reset here too: unlike max, it used to carry over from
  // the previous subinterval, whose Cuts vector can have a different size,
  // so a degenerate search below (e.g. a NaN intersection making every
  // comparison false) left Q[ i ].Cuts[ maxpos ] reading out of bounds
  maxpos = 0;
  counter = 0;

  if( Q[ i ].branchedflag == 0 ) {
   // let's run a few checks to see whether we are in the case with all lines
   // positive:
   if( Q[ i ].pCut.m > 0 && Q[ i ].mCut.m > 0 &&
       Q[ i ].Cuts[ isize - 1 ].m > 0 ) //then they are all positive
   {
    maxpos = whchbest( i );
    interx = Q[ i - 1 ].rmin;
    interxVal = Q[ i ].Cuts[ maxpos ].q + interx * Q[ i ].Cuts[ maxpos ].m;
    if( std::abs( Q[ i - 1 ].inter - Q[ i - 1 ].rmin ) >
        0 ) //if it was not its optimal value, it gets reinitialized
    {
     Q[ i ].solflag = 0;
     Q[ i ].Val = Inf< double >();
     }

    if( i == 1 ) //otherwise we need to keep its value
    {

     Q[ i ].bestCutpos = maxpos;
     Q[ i ].infeasflag = 1;
     Q[ i ].interVal = Q[ i ].pCut.q + Q[ i - 1 ].rmin * Q[ i ].pCut.m;
     }
    else {
     Q[ i ].inter = Q[ i - 1 ].rmin;
     Q[ i ].interVal = Q[ i ].pCut.q + Q[ i - 1 ].rmin * Q[ i ].pCut.m;
     }
    }
   else {
    if( Q[ i ].pCut.m > 0 && Q[ i ].mCut.m > 0 &&
        Q[ i ].Cuts[ isize - 1 ].m <= 0 )
     UpdCut( Q[ i ].Cuts[ isize - 1 ].q , Q[ i ].Cuts[ isize - 1 ].m ,
             i ); //if the last one is negative we update

    do //here comes the LS at last!  //then in any case we start the LS
    {
     checkDeadline();
     //poscounter = 0;
     interx =
      ( Q[ i ].pCut.q - Q[ i ].mCut.q ) /
      ( Q[ i ].mCut.m - Q[ i ].pCut.m ); //compute the new intersection

     interxApprox =
      Q[ i ].mCut.q + interx * Q[ i ].mCut.m; //and the height on the old cuts
     //double test = Q[i].pCut.q + interx * Q[i].pCut.m;

     for( j = 0 ; j < isize ;
          j++ ) //look for the cut that gives the maximum height at that point
     {
      someinter = Q[ i ].Cuts[ j ].q + interx * Q[ i ].Cuts[ j ].m;

      if( max <= someinter ) {
       max = someinter;
       maxpos = j;
       }
           }

     interxVal =
      Q[ i ].Cuts[ maxpos ].q +
      interx *
       Q[ i ].Cuts[ maxpos ].m; //finding the true value of the approximation

     UpdCut( Q[ i ].Cuts[ maxpos ].q , Q[ i ].Cuts[ maxpos ].m ,
             i ); //so we update one of the cuts that defines the solution

     counter++;

     if( std::abs( interxVal ) > 1 )
      releps = std::abs( interxVal );
     else
      releps = 1;

     //}while(abs(interxVal - interxApprox) > 1e-3);
     } while(
     std::abs( interxVal - interxApprox ) > eps * releps / 100 &&
     counter <=
      100 );  // since these are exact LS anyway, a releps could optionally be
              // added

    // bisection fallback: interx above is the naive intersection of
    // whichever two lines currently happen to be pCut / mCut, which can
    // (on instances with many arcs) crawl towards a genuine, possibly
    // combinatorial breakpoint of d( . ) instead of bisecting it --
    // exactly the failure mode already documented and fixed for
    // pLambda / mLambda in DCRLagrangianSolver::Solve(). Trigger only
    // once a real, still-open gap is known (this subinterval has been
    // resolved before, at interx, and the actual Val found there did not
    // match the interVal this same two-cut model had predicted): on a
    // fresh subinterval, or one whose prediction already checked out,
    // the naive method is left alone since it is often exact or nearly
    // so (e.g. a genuinely linear d( . ) on part of the range).
    //
    // The fallback bisects this subinterval's OWN [ Q[i-1].rmin ,
    // Q[i].rmin ] bounds, not a bracket of past cut-evaluation points:
    // r_min feasibility need not be monotonic or contiguous (a capacity
    // that only some arcs have can carve an infeasible island out of the
    // middle of a range that is feasible at both ends), so a bracket
    // built from two particular evaluations can exclude a feasible,
    // better region that the subinterval's own bounds still correctly
    // contain; isFeasible() / the lgstat == 1 recovery further down
    // already handles a bisection trial landing inside such an island
    {
     const bool already_resolved_once = ( Q[ i ].solflag == 1 );
     const bool gap_not_tight = already_resolved_once &&
      ( std::abs( Q[ i ].Val - Q[ i ].interVal ) >
        1e-6 * std::max( 1.0 , std::abs( Q[ i ].interVal ) ) );
     const double blo = Q[ i - 1 ].rmin;
     const double bhi = Q[ i ].rmin;
     const bool bracket_has_room =
      ( bhi - blo ) > 1e-9 * std::max( 1.0 , bhi );
     static constexpr int max_bisect_retries = 100;

     if( gap_not_tight && bracket_has_room &&
         ( Q[ i ].bisect_retries < max_bisect_retries ) ) {
      interx = ( blo + bhi ) / 2;
      max = -Inf< double >();
      for( j = 0 ; j < isize ; j++ ) {
       someinter = Q[ i ].Cuts[ j ].q + interx * Q[ i ].Cuts[ j ].m;
       if( max <= someinter ) {
        max = someinter;
        maxpos = j;
        }
       }
      interxVal = Q[ i ].Cuts[ maxpos ].q + interx * Q[ i ].Cuts[ maxpos ].m;
      UpdCut( Q[ i ].Cuts[ maxpos ].q , Q[ i ].Cuts[ maxpos ].m , i );
      Q[ i ].bisect_retries++;
      }
     }

    //at this point we must check whether we stayed inside the subinterval,
    //otherwise we will take the closest endpoint as the value.

    if( interx <= Q[ i ].rmin &&
        interx >
         Q[ i - 1 ].rmin ) //if we are inside, the optimum is the one found
    {
     if( std::abs( Q[ i ].inter - interx ) >
         eps * interx / 100 ) //new value, reinitialize everything.
     {
      Q[ i ].solflag = 0;
      Q[ i ].Val = Inf< double >();
      }

     Q[ i ].inter = interx;
     Q[ i ].interVal = interxVal;

     }
    else {
     if( interx <= Q[ i - 1 ].rmin ) //if I am in the previous interval
     {
      if( std::abs( Q[ i - 1 ].inter - Q[ i - 1 ].rmin ) >
          eps * Q[ i - 1 ].rmin /
           100 ) //if it was not its optimal value, it gets reinitialized
      {
       Q[ i ].solflag = 0;
       Q[ i ].Val = Inf< double >();
       }

      if( i == 1 ) //otherwise we need to keep its value
      {
       Q[ i ].bestCutpos = maxpos;
       Q[ i ].infeasflag = 1;
       Q[ i ].interVal = Q[ i ].pCut.q + Q[ i - 1 ].rmin * Q[ i ].pCut.m;
       }
      else {
       Q[ i ].inter = Q[ i - 1 ].rmin;
       Q[ i ].interVal = Q[ i ].pCut.q + Q[ i - 1 ].rmin * Q[ i ].pCut.m;
       }
      }

     else //if I am in the following interval
     {
      if( std::abs( Q[ i ].inter - Q[ i ].rmin ) >
          eps * Q[ i ].rmin /
           100 ) //if it was not its optimal value, it gets reinitialized
      {
       Q[ i ].solflag = 0;
       Q[ i ].Val = Inf< double >();
       }

      Q[ i ].inter = Q[ i ].rmin;
      Q[ i ].interVal = Q[ i ].mCut.q + Q[ i ].inter * Q[ i ].mCut.m;
      }
     }
    } //if they were not all positive
   }  // if it had not already been excluded that the optimum was in this
      //  interval
   } //for all the subintervals

 // once all the LS have been carried out, we must determine which is the
 // minimum among the minima and return its position
 // it will be the most promising value, for which we will compute the DL
 // solution.
 // This could be done inside the loop; for now it is placed here to avoid
 // errors.
 // While scanning we can also do some branching: if for a given subinterval
 // the value found by the LS is >= ObjVal, i.e. the one currently considered
 // optimal,
 // we can eliminate that subinterval

 min = Inf< double >();
 // defensive default: if Q has no real subinterval (size <= 1), or every
 // Q[ i ].interVal fails the comparison below (e.g. because it is NaN),
 // the loop never assigns minpos; falling back to the last valid index
 // keeps Q[ minpos ] below in bounds instead of reading garbage
 minpos = ( Q.size() > 1 ) ? 1 : 0;

 // globalLB is the smallest lower bound among the subintervals, i.e. the
 // best statement that can be made about the whole domain at this
 // iteration; it is built from lbBound and NOT from interVal (see below)
 double globalLB = Inf< double >();

 for( i = 1 ; i < Q.size() ; i++ ) {
  // Refresh this subinterval's own bound FIRST: everything below --
  // which subinterval to explore next, whether it can be fathomed, and
  // the global bound -- has to read the value implied by the cuts as
  // they stand now, not the one left over from the previous iteration.
  //
  // lbBound is the minimum of the cut envelope over the WHOLE
  // subinterval [see cutEnvMin()], and that is the quantity all three
  // uses need. interVal, the model read at the single candidate point
  // inter, is not: it says nothing about the rest of the subinterval and
  // is routinely far above the envelope's minimum there, so a
  // subinterval whose interVal exceeds HeurVal can still contain a
  // better solution. (Observed: on Sunet flow 30 the subinterval holding
  // the optimal r_min had interVal = 110529 while its envelope dipped to
  // 83469, below the true optimum 86975.9; fathoming on interVal
  // discarded it anyway, and the run then "proved" the suboptimal
  // incumbent 103410 optimal.)
  if( Q[ i ].branchedflag == 0 ) {
   refresh_interval_bound(i);
   }
  // a fathomed subinterval keeps the lbBound it had when it was
  // fathomed, which was >= the HeurVal of that moment and hence >= the
  // current one, since HeurVal only ever improves: it stays correctly
  // fathomed and cannot drag globalLB down

  // Which subinterval to explore next is chosen on interVal, NOT on
  // lbBound -- deliberately, and not for lack of a tidier story.
  // Best-first on lbBound is what the textbook prescribes, since the
  // global bound is the minimum of lbBound and only rises when the
  // subinterval attaining it is refined. Measured here it is clearly
  // worse: the run then stops after 3-10 iterations, because approx
  // below is the selected subinterval's interVal and the
  // |ObjVal - approx| test fires at once on the subinterval that
  // selection just picked, whereas on interVal the search stays
  // productive for hundreds or thousands of iterations. On seven flows
  // it cost real bound quality -- cost266 45 11082.7 -> 10063.2,
  // janos-us 32 18287.7 -> 14925.4, w1_300_04 34 36470.7 -> 28371.3 --
  // every one of which came back exactly on reverting to interVal.
  // Change this only together with that stopping test
  // Best-first on lbBound: the global bound is the MINIMUM of lbBound
  // over the subintervals, so it only rises once the subinterval
  // attaining that minimum is refined -- exploring anything else leaves
  // it exactly where it was. This pairs with two things that have to
  // move with it, and is wrong without them: the Lagrangian is solved at
  // that subinterval's envelope minimiser [see Solve()], and the
  // |Val - lbBound| test there retires the subinterval instead of
  // stopping the whole search
  if( ( Q[ i ].branchedflag == 0 ) && ( min >= Q[ i ].interVal ) ) {
   min = Q[ i ].interVal;    // only a subinterval that is still alive can
   minpos = i;              // be handed back as the next one to explore
   }

  if( Q[ i ].lbBound < globalLB )
   globalLB = Q[ i ].lbBound;

  if( Q[ i ].lbBound >= HeurVal ) {
   Q[ i ].branchedflag = 1;
   branchcounter++;
   }
  }

 // BestLB tracks the best (highest) valid lower bound established so far.
 // globalLB is a valid lower bound on the optimum as of *this* iteration's
 // cuts, and since the optimum itself never moves, a bound established on
 // an earlier iteration stays valid too: only ever raise BestLB, never
 // lower it. (When every subinterval has been fathomed globalLB is +Inf,
 // and getLB() clips the result to HeurVal -- correctly reporting that the
 // incumbent has been proved optimal.)
 if( globalLB > BestLB )
  BestLB = globalLB;
 ApproxVal = Q[ minpos ].interVal;

 // nothing was selectable above: every subinterval is fathomed, so there
 // is nowhere left for Solve() to go [see noLiveSubInterval]
 noLiveSubInterval = ( min == Inf< double >() );


 //std::cout << "LB=" << BestLB << std::endl;
 //std::cout << "minpos=" << minpos << std::endl;

 if( corrflag == 0 )
  return( minpos );
 else
  return( minconflag );
 }


/*--------------------------------------------------------------------------*/

/// updates the pair of cuts (pCut, mCut) defining the optimum of Q[ i ]
/** Replaces either Q[ i ].pCut (if the new line has nonnegative slope
 * beta) or Q[ i ].mCut (if beta is negative) with the line of slope beta
 * and intercept alpha, unless that line already coincides with one of
 * the two currently stored cuts (in which case nothing is done). This is
 * the elementary step of the exact line search performed by
 * LineSearch(): pCut and mCut are, respectively, the best "ascending"
 * and "descending" supporting lines found so far, whose intersection is
 * refined at each call until it stabilizes. */

void BenBound::UpdCut( double alpha , double beta , int i )
{
 if( Q[ i ].pCut.m != beta || Q[ i ].pCut.q != alpha ) {
  if(
   Q[ i ].mCut.m != beta ||
   Q[ i ].mCut.q !=
    alpha ) //if it already matched one of the two, updating it is pointless
  {
   if( beta >= 0 ) {
    Q[ i ].pCut.q = alpha;
    Q[ i ].pCut.m = beta;
    }
   else {
    Q[ i ].mCut.q = alpha;
    Q[ i ].mCut.m = beta;
    }
   }
  }
 }
/*<modifies one of the two optimal cuts that currently define the
  solution, depending on the slope*/

/*--------------------------------------------------------------------------*/

/// returns the position, in Q[ i ].Cuts, of the highest cut at rmin
/** Evaluates every cut currently stored in Q[ i ].Cuts at the abscissa
 * Q[ i - 1 ].rmin (the left endpoint of subinterval i) and returns the
 * position of the one attaining the largest value there, i.e., the cut
 * that is "active" (part of the upper envelope) immediately to the
 * right of the previous subinterval; used by LineSearch() in the
 * special case where all of Q[ i ]'s cuts have positive slope. */

int BenBound::whchbest( int i )
{

 int j;
 double max = -Inf< double >();
 int maxpos;
 double interc;

 for( j = 0 ; j < Q[ i ].Cuts.size() ; j++ ) {
  interc = Q[ i ].Cuts[ j ].q + Q[ i - 1 ].rmin * Q[ i ].Cuts[ j ].m;

  if( interc >= max ) {
   max = interc;
   maxpos = j;
   }
  }

 //cout<<"this is the return value of LineSearch "<<maxpos<<endl;

 return( maxpos );
 }

/*--------------------------------------------------------------------------*/

/// initializes the search: sets up Q[] and the first cut(s)
/** Prepares the bounding procedure for a fresh Solve() call:
 *
 * - computes, via Limitrmin(), the interval [ limits[ 0 ] , limits[ 1 ] ]
 *   of values of r_min for which the Lagrangian subproblem is feasible;
 *   if the two bounds coincide, the whole problem collapses to a single
 *   point and is solved immediately (solvedflag = 1);
 *
 * - otherwise sets up the (initially trivial) partition Q = { Q[0], Q[1] }
 *   with Q[0].rmin/Q[1].rmin the left/right endpoints of the feasible
 *   range, and searches (by a geometric shrink controlled by myparam) for
 *   a point close to the left endpoint that is still feasible, used to
 *   initialize Q[1].inter;
 *
 * - tries to shrink the right endpoint Q[1].rmin towards the "critical"
 *   capacity crit_capc (the smallest link capacity beyond which lambda,
 *   the optimal Lagrangian multiplier, becomes 0, computed by
 *   Limitrmin()) via a binary search on the "is lambda == 0 optimal?"
 *   predicate (lagSol.is0opt()), since to its right the dual function is
 *   guaranteed nonincreasing and hence cannot improve on the value found
 *   at the shrunk endpoint;
 *
 * - (re)solves the Lagrangian subproblem at the (possibly shrunk) right
 *   endpoint Q[1].rmin and builds the corresponding left cut exactly as
 *   done in the main loop of Solve() (same arc-by-arc closed-form
 *   computation), storing it as both the first entry of Q[1].Cuts and as
 *   the initial pCut;
 *
 * - if that cut already has nonpositive slope, the right endpoint is
 *   itself the optimum and the procedure terminates immediately;
 *   otherwise Q[1].mCut is reset and the first call to LineSearch() (from
 *   Solve()) will locate the next candidate point. */

void BenBound::Inizial()
{
 int i;
 std::unique_ptr< double[] > limits;
 double lambda;
 double sqr;
 double barl;   //\bar{l}_ij
 double SPcost; //lambda barl + f_ij rmin + lambda L /rmin
 int feas = 1;
 int in0opt;
 double zetam;
 double zetap;
 double zetaunico;
 double d;
 double tildez;
 double discrim; //if <= 0 that arc gives a zero contribution
 double ms;      //helper for the computation, partial value of the slope
 double counter = 0;
 double pointeps = 1e-9;

 DCRLagrangianSolver::LAGStatus lgstat;
 DCRLagrangianSolver::LinearCut c;
 c.m = 0;
 c.q = 0;


 limits.reset(
  Limitrmin() ); //limit values for which feasibility of r_min is guaranteed
 // cout<<"limit values for rmin: "<<limits[0]<<"-"<<limits[1]<<endl;

 mystep = 0.9; // before it was 0.9
 /*cout<<"I am here"<<endl;*/

 if( BenStat == 0 ) {
  if( limits[ 0 ] == limits[ 1 ] ) {
   lagSol.updrmin( limits[ 1 ] );
   //  lambda = lagSol.getLambda();
   lagSol.Solve();
   if(oracle_failed()) return;
   counter_ite_Lag += lagSol.getNumIte();
   lgstat = lagSol.getStatus();
   lambda = lagSol.getLambda();

   SPLabels = lagSol.getSPLabels();
   ObjVal = lambda * Flow.burst / limits[ 0 ] - lambda * Flow.deadline +
            SPLabels[ Flow.sinknode ];

   rmin = limits[ 1 ];

   solvedflag = 1;

   //cout<<"solved because limitrmin values are equal"<<endl;
   }
  else //general case where a non-trivial interval of feasibility exists
  {

   Q.resize( 2 );

   Q[ 0 ].solflag = 0;
   Q[ 1 ].solflag = 0;
   Q[ 1 ].branchedflag = 0;
   Q[ 1 ].infeasflag = 0;
   Q[ 0 ].lbBound = -Inf< double >();  // no cuts yet: claim nothing
   Q[ 1 ].lbBound = -Inf< double >();


   Q[ 0 ].rmin = limits[ 0 ];
   Q[ 1 ].rmin = limits[ 1 ];

   // first we look for a left endpoint close to the one found, but guaranteed
   // to be feasible,
   //we save it for now in Q[1].inter.

   double
    temppoint;  // shrink the interval, using the last infeasible value as the
                // lower bound

   Q[ 1 ].inter = Q[ 0 ].rmin;

   //look for the other feasibility point

   while( feas != 0 ) {
    checkDeadline();
    temppoint = Q[ 1 ].inter;
    Q[ 1 ].inter =
     std::min( Q[ 1 ].rmin , myparam * Q[ 1 ].inter +
                             ( 1 - myparam ) * Q[ 1 ].rmin );
    // At a capacity-boundary solution, repeated interpolation can stop
    // one ulp below the only feasible endpoint. Test the endpoint itself
    // when floating-point interpolation no longer advances.
    if( Q[1].inter <= temppoint ) Q[1].inter = Q[1].rmin;
               // the left endpoint varies, the right one stays fixed at
               // Q[1].rmin (and rounding must not take the point past it)

    lagSol.updrmin( Q[ 1 ].inter );
    feas = lagSol.isFeasible();
    if(oracle_failed()) return;
    if( feas != 0 && Q[1].inter == Q[1].rmin ) {
     BenStat = Uncertified;
     return; // conflicting endpoint evaluations cannot prove infeasibility
    }
    counter++;
    //cout<<"searching multiple times?"<<endl;
    }

   // temppoint is limits[ 0 ], or the last point found infeasible
   if( temppoint != limits[ 0 ] )
    Q[ 0 ].rmin = infeasLeft( limits[ 0 ] , temppoint );

   //cout<<"temppoint = "<<Q[0].rmin<<endl;

   //////PRELIMINARY PHASE OF INTERVAL RESTRICTION.

   // crit_capc, the smallest capacity at which the subproblem is feasible,
   // can be below the feasible point Q[ 1 ].inter just found, and even below
   // Q[ 0 ].rmin = max( rate , burst / deadline ): it is used only if it is
   // to the right of Q[ 1 ].inter, as a search between them would end below
   // Q[ 0 ].rmin, giving Q[ 1 ] a right endpoint smaller than its left one.
   // What is to the right of the point r where lambda = 0 is optimal can be
   // cut away because for r' >= r the optimum is not below the cost of the
   // shortest path at r' with rates r', which is not below the one at r,
   // i.e., d( r ); this needs r to stay in the range, which it does
   if( ( crit_capc > Q[ 1 ].inter ) &&
       ( crit_capc < limits[ 1 ] ) )  // case where the critical point falls
                                      // inside the interval, let's start
                                      // from there!
   {

    //cout<<"I am here in crit_capc"<<endl;
    lagSol.updrmin( crit_capc );

    in0opt = lagSol.is0opt();
    if(oracle_failed()) return;

    if( in0opt ==
        0 ) //in this case we can already cut away everything to its right
    {
     /*cout<<"I am inside in0opt crit_cap"<<endl;*/
     double tempd = crit_capc;
     /*cout<<"starting from"<<crit_capc<<endl;*/
     double temps = Q[ 1 ].inter;
     double cent = ( tempd + temps ) / 2;

     while( tempd - temps >
            pointeps *
             temps ) //use an LS to find the first point for which lambda = 0
     {
      checkDeadline();
      lagSol.updrmin( cent );

      in0opt = lagSol.is0opt();
      if(oracle_failed()) return;

      if( in0opt == 0 )
       tempd = cent;
      else
       temps = cent;

      cent = ( tempd + temps ) / 2;
      }
     /*cout<<"Q[1].rmin = "<<tempd<<endl;*/
     Q[ 1 ].rmin = tempd;

     //cout<<"Q0rmin-Q1rmin = "<<Q[0].rmin<<Q[1].rmin<<endl;

     }
    else  // even if lambda != 0, we want to start the iteration just before
            // the critical point.
    {
     mystep = 0.75; //mystep = 0.75;
     // stop slightly before it to avoid computation errors
     Q[ 1 ].inter = std::max( crit_capc - 2 , Q[ 0 ].rmin );

     //cout<<"Q[1].inter  = "<<Q[1].inter<<endl;
     }
    } //critcap < Q[1].rmin
   else //otherwise let's still try to shrink the interval!
   {
    //cout<<"I am over here"<<endl;
    lagSol.updrmin( Q[ 1 ].rmin );

    in0opt = lagSol.is0opt();
    if(oracle_failed()) return;

    if( in0opt ==
        0 ) //in this case we can already cut away everything to its right
    {
     /*cout<<"I am inside in0opt"<<endl;*/

     //cout<<"entering the cut?"<<endl;
     /*cout<<"starting from"<<Q[1].rmin<<endl;*/
     double tempd = Q[ 1 ].rmin;
     double temps = Q[ 1 ].inter;
     double cent = ( tempd + temps ) / 2;

     while( tempd - temps >
            pointeps *
             temps ) //use an LS to find the first point for which lambda = 0
     {
      checkDeadline();
      lagSol.updrmin( cent );

      in0opt = lagSol.is0opt();
      if(oracle_failed()) return;

      if( in0opt == 0 )
       tempd = cent;
      else
       temps = cent;

      cent = ( tempd + temps ) / 2;
      }
     /*cout<<"Q[1].rmin = "<<tempd<<endl;*/

     Q[ 1 ].rmin = tempd;

     } //if it fails to do so, nothing happens

    } //critcap = Q[1].rmin

   /////COMPUTATION OF THE LEFT CUT AT THE RIGHT ENDPOINT OF THE INTERVAL

   /*<in any case, after having shrunk the interval, we start populating
     it with an extremal cut*/

   lagSol.updrmin( Q[ 1 ].rmin ); //left cut for Q[1]
   lagSol.Solve();
   if(oracle_failed()) return;

   counter_ite_Lag = lagSol.getNumIte();
   lgstat = lagSol.getStatus();
   lambda = lagSol.getLambda();

   //cout<<"the Lagrangian solution was at lambda = "<<lambda<<endl;
   if( lgstat == 0 ) //this should actually be guaranteed by Limitrmin.
   {

    SPLabels = lagSol.getSPLabels();

    ObjVal = lambda * Flow.burst / Q[ 1 ].rmin - lambda * Flow.deadline +
             SPLabels[ Flow.sinknode ];
    HeurVal = lagSol.getHeurVal();
    HeurSOLUTION = lagSol.getHeurRSOLS();

    //cout<<ObjVal<<HeurVal<<endl;

    //before the next line was *not* commented
    //if(abs(ObjVal - HeurVal) < eps*abs(ObjVal)) {solvedflag = 1;}

    //         cout<<"objval = "<<<<" Heurval ="<<lagSol.getHeurVal()<<endl;

    //left cut
    /// computation of the value taking into account the contribution of each
    /// arc
    // the intercepts are also summed arc by arc, since some of them cause
    // discontinuities.

    for( i = 0 ; i < numLinks ; i++ ) {
     const double m0 = c.m , q0 = c.q;

     if( Links[ i ].capacity >= Q[ 0 ].rmin ) {  // see Solve()
      if( SPLabels[ Links[ i ].endnode ] > 1e200 )
       SPLabels[ Links[ i ].endnode ] = 0;
      if( SPLabels[ Links[ i ].startnode ] > 1e200 )
       SPLabels[ Links[ i ].startnode ] = 0;

      sqr = sqrt( lambda * MTU / Links[ i ].cost ); //sqrt(lambda * L / f_ij)
      d = SPLabels[ Links[ i ].startnode ] -
          SPLabels[ Links[ i ].endnode ]; //d_i-d_j
      d += Links[ i ].fixed;  // see Solve()
      //cout<<"d = "<<d<<endl;
      if( d < 0 ) {
       if( lambda == 0 ) //first, simplified case
       {
        zetaunico = ( -d ) / Links[ i ].cost; //(d_j - d_i)/f_ij
        // std::cout << "zetaunico - Q[0].rmin = " << zetaunico - Q[0].rmin <<
        // std::endl;
        // std::cout << "zetaunico - Links[i].capacity = " << zetaunico -
        // Links[i].capacity << std::endl;
        // std::cout << "Links[i].capacity - Q[0].rmin = " << Links[i].capacity
        // - Q[0].rmin << std::endl;
        // std::cout << "zetaunico - Links[i].capacity = " << zetaunico -
        // Links[i].capacity << std::endl;
        // std::cout << "zetaunico - Q[1].rmin = " << zetaunico - Q[1].rmin <<
        // std::endl;
        // std::cout << "Q[1].rmin - Links[i].capacity = " << Q[1].rmin -
        // Links[i].capacity << std::endl;

        if( zetaunico - Q[ 0 ].rmin > zetaunico * eps &&
            zetaunico - Links[ i ].capacity < eps * Links[ i ].capacity &&
            zetaunico - Q[ 1 ].rmin < eps * zetaunico ) {
         ms = ( Links[ i ].cost * Q[ 0 ].rmin + d ) /
              ( Q[ 0 ].rmin - Q[ 1 ].rmin );
         c.m += ms;
         c.q += -ms * Q[ 1 ].rmin;
         }

        if( Links[ i ].capacity >= Q[ 0 ].rmin &&
            zetaunico - Links[ i ].capacity > eps * zetaunico &&
            Q[ 1 ].rmin > Links[ i ].capacity ) {
         if( zetaunico - Q[ 1 ].rmin > zetaunico * eps ) {
          ms = ( Links[ i ].cost * Links[ i ].capacity + d ) /
               ( Links[ i ].capacity - Q[ 1 ].rmin );
          c.m += ms;
          c.q += -ms * Q[ 1 ].rmin;
          }
         if( zetaunico - Q[ 1 ].rmin < Q[ 1 ].rmin * eps ) {
          ms = ( Links[ i ].cost * Q[ 0 ].rmin + d ) /
               ( Q[ 0 ].rmin - Q[ 1 ].rmin );
          c.m += ms;
          c.q += -ms * Q[ 1 ].rmin;
          }
         }
        } //lambda = 0
       else //general case
       {
        barl = MTU / Links[ i ].speed + Links[ i ].delay +
               Nodes[ Links[ i ].startnode ].delay;
        discrim =
         pow( lambda * barl + d , 2 ) - 4 * Links[ i ].cost * lambda * MTU;

        if( discrim > 0 ) //then zeta_\pm are well defined
        {
         zetap = ( -lambda * barl - d + sqrt( discrim ) ) /
                 ( 2 * Links[ i ].cost ); //larger root
         zetam = ( -lambda * barl - d - sqrt( discrim ) ) /
                 ( 2 * Links[ i ].cost ); //smaller root

         if(
          zetam - Links[ i ].capacity < eps * Links[ i ].capacity &&
          Links[ i ].capacity - sqr < eps * Links[ i ].capacity &&
          Q[ 1 ].rmin - Links[ i ].capacity >
           eps *
            Links[ i ]
             .capacity ) {  // && Q[p].inter - Links[i].capacity >
                            // eps*Links[i].capacity
          ms = ( Links[ i ].cost * Links[ i ].capacity +
                 lambda * MTU / Links[ i ].capacity + lambda * barl + d ) /
               ( Links[ i ].capacity - Q[ 1 ].rmin );
          c.m += ms;
          // c.q += (Links[i].cost * Links[i].capacity + lambda * MTU /
          // Links[i].capacity + lambda * barl + d) - ms * Links[i].capacity;
          c.q += -ms * Q[ 1 ].rmin;
          }

         if( sqr - Links[ i ].capacity < eps * sqr &&
             Links[ i ].capacity - zetap < eps * zetap &&
             Q[ 1 ].rmin >= Links[ i ].capacity ) {
          if( Q[ 1 ].rmin - zetap < Q[ 1 ].rmin * eps ) {
           if( std::abs( sqr - Q[ 1 ].rmin ) > eps * sqr ) {
            ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                   lambda * barl + d ) /
                 ( sqr - Q[ 1 ].rmin );
            if( Links[ i ].cost - ms > eps * Links[ i ].cost && ms >= 0.1 ) {
             tildez = sqrt( ( lambda * MTU ) / ( Links[ i ].cost - ms ) );
             c.q += Links[ i ].cost * tildez + lambda * MTU / tildez +
                    lambda * barl + d - tildez * ms;
             c.m += ms;
             }
            else {
             c.q +=
              ( Links[ i ].cost * Links[ i ].capacity +
                lambda * MTU / Links[ i ].capacity + lambda * barl + d ) -
              ms * Links[ i ].capacity;
             c.m += ms;
             }
            }
           }
          else {
           if( std::abs( sqr - Q[ 1 ].rmin ) > eps * sqr ) {
            ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                   lambda * barl + d ) /
                 ( sqr - Q[ 1 ].rmin );
            if( Links[ i ].cost - ms > eps * Links[ i ].cost && ms >= 0.1 ) {
             ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                    lambda * barl + d ) /
                  ( sqr - Q[ 1 ].rmin );
             c.m += ms;
             tildez = sqrt( ( lambda * MTU ) / ( Links[ i ].cost - ms ) );
             c.q += Links[ i ].cost * tildez + lambda * MTU / tildez +
                    lambda * barl + d - tildez * ms;
             }
            }
           }
          }

         if( Links[ i ].capacity - zetap > eps * Links[ i ].capacity ) {
          if( Links[ i ].capacity - Q[ 1 ].rmin >
              eps * Links[ i ].capacity ) {
           if( std::abs( sqr - Q[ 1 ].rmin ) > eps * sqr ) {
            ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                   lambda * barl + d ) /
                 ( sqr - Q[ 1 ].rmin );
            if( Links[ i ].cost - ms > eps * Links[ i ].cost && ms >= 0.1 ) {
             c.m += ms;
             tildez = sqrt( ( lambda * MTU ) / ( Links[ i ].cost - ms ) );
             c.q += Links[ i ].cost * tildez + lambda * MTU / tildez +
                    lambda * barl + d - tildez * ms;
             }
            }
           }
          else {
           if( std::abs( sqr - Q[ 1 ].rmin ) > eps * sqr ) {
            ms = ( Links[ i ].cost * sqr + lambda * MTU / sqr +
                   lambda * barl + d ) /
                 ( sqr - Q[ 1 ].rmin );
            if( Links[ i ].cost - ms > eps * Links[ i ].cost && ms >= 0.1 ) {
             c.m += ms;
             tildez = sqrt( ( lambda * MTU ) / ( Links[ i ].cost - ms ) );
             c.q += Links[ i ].cost * tildez + lambda * MTU / tildez +
                    lambda * barl + d - tildez * ms;
             }
            }
           }
          }
         }  // if the points where the arc's contribution vanishes are well
           // defined
        //otherwise the contribution will be zero.
        } //case lambda > 0
       } //if d < 0
      } //only the arcs with capacity greater than the minimum feasible one!

     if( Links[ i ].capacity >= Q[ 0 ].rmin ) {  // see Solve()
      const double dd = SPLabels[ Links[ i ].startnode ] -
                        SPLabels[ Links[ i ].endnode ];
      if( ! line_below( Links[ i ] , Nodes , MTU , lambda , dd , Q[ 0 ].rmin ,
                        Q[ 1 ].rmin , c.m - m0 , c.q - q0 ) ) {
       c.m = m0;
       c.q = q0 + std::min( 0.0 , arc_cost( Links[ i ] , Nodes , MTU ,
                                            Q[ 0 ].rmin , lambda ) + dd );
       }
      }
     } //for all the arcs.

    //finally we have to sum the contributions of the function g(z).

    ms = -lambda * Flow.burst / pow( Q[ 1 ].rmin , 2 );
    c.m += ms;
    c.q += lambda * Flow.burst / Q[ 1 ].rmin - lambda * Flow.deadline +
           SPLabels[ Flow.sinknode ] -
           Q[ 1 ].rmin * ms; //g(r_min) - r_min * ms
    // cout<<"Q[1].rmin = "<<Q[1].rmin<<" SpLabels[sinknode] =
    // "<<SPLabels[Flow.sinknode]<<endl;
    // cout<<"ms ="<<ms<<" c.m ="<<c.m<<" c.q ="<<c.q<<endl;

    //end of left cut computation, let's store it.

    Q[ 1 ].Cuts.push_back( c );
    ++f_generated_cuts;

    Q[ 1 ].pCut.q =
     c.q; ///one of the cuts that defines the current point from which
    Q[ 1 ].pCut.m = c.m; // the LS starts
    }
   else
    throw( std::logic_error( "BenBound::Inizial: no cut defines the "
                             "starting point" ) );

   if(
    Q[ 1 ].pCut.m <=
    0 )  // if the slope at the endpoint is already negative we are already at
         // the optimum!
   {
    //cout<<"am I in the case pcut.m<0?"<<endl;
    Q[ 1 ].solflag = 1;

    solvedflag = 0;

    //cout<<"solved because the slope at the endpoint is negative"<<endl;

    ObjVal = lambda * Flow.burst / Q[ 1 ].rmin - lambda * Flow.deadline +
             SPLabels[ Flow.sinknode ];

    ApproxVal = ObjVal;

    rmin = Q[ 1 ].rmin;

    HeurVal = lagSol.getHeurVal();
    HeurSOLUTION = lagSol.getHeurRSOLS();
    }
   // otherwise we initialize Q[1].interval with its value and pass everything
   // to solve

   Q[ 1 ].mCut.q = 0;
   Q[ 1 ].mCut.m = 0; //give it a recognizable initialization
   Q[ 1 ].bisect_retries = 0;

   } //if a non-trivial interval of feasibility existed
  } //if Benstat = 0
 //cout<<"solved flag = "<<solvedflag<<endl;
 //exit(1);
 }


/*--------------------------------------------------------------------------*/


/// computes the feasible range of r_min, and the "critical" capacity
/** Finds [ bounds[ 0 ] , bounds[ 1 ] ], a valid interval of values of
 * r_min for which the Lagrangian subproblem (solved by lagSol) is
 * feasible. Note that feasibility is *not* monotone in r_min: too small
 * a r_min makes the transmission-delay term MTU / r_min too large to
 * meet the deadline, while too large a r_min excludes links whose
 * capacity is below r_min from the (reduced) graph used by the shortest
 * path subproblem, up to possibly disconnecting it; hence feasibility
 * only holds on a "window" of r_min values, bracketed by the (sorted)
 * link capacities.
 *
 * The array of link capacities caps[] is first sorted (capSort()); a
 * linear scan from the smallest capacity upwards then finds crit_capc,
 * the smallest capacity value at which the subproblem is feasible
 * (skipping over ties): bounds[0] is set to
 * max( Flow.rate , Flow.burst / Flow.deadline ), a valid lower bound on
 * any feasible r_min. Starting from that point, a binary search over the
 * remaining (sorted) capacities then finds bounds[1], the largest
 * capacity value up to which feasibility persists (if feasibility
 * already holds at the very largest capacity, bounds[1] is simply set
 * to it without a binary search).
 *
 * Sets BenStat to OK if a feasible range was found, or to Infeasible
 * (returning nullptr) if the Lagrangian subproblem is infeasible even
 * at the largest capacity. */

double * BenBound::Limitrmin()
{
 int i , j = 0;
 int dx , sx , cent;
 int feas; //feasibility check
 //double rp, rm;

 sx = 0;
 dx = numLinks - 1;
 cent = ( dx + sx ) / 2;
 caps = new double[ numLinks ];

 for( i = 0 ; i < numLinks ; i++ )
  caps[ i ] = Links[ i ].capacity;

 capSort( sx , dx );

 ////DEBUG_DATA
 // double* red_caps = new double[numLinks];

 // red_caps[0] = caps[0];
 // j = 0;

 // for(i = 0; i < numLinks; i++){

 //   if(caps[i] != red_caps[j]){
 //     red_caps[j+1] = caps[i];
 //     j++;
 //   }
 // }
 // cout<<"types of caps:";
 // for(i = 0; i < j+1; i++) cout<<", "<<red_caps[i];

 // cout<<";"<<endl;
 // j = 0;
 //END_DEBUG_DATA

 ///It is not true that if there is no solution for the minimum capacity,
 //then the problem is necessarily empty (Waxman100_4).
 // so we take as the left endpoint the value max{Flow.rate,
 // Flow.burst/Flow.deadline}

 lagSol.LoadProblem( numNodes , numLinks , Flow , Links , Nodes , MTU ,
                     caps[ 0 ] );
 feas = lagSol.isFeasible();
 if(oracle_failed()) return nullptr;
 /*
    if(feas == 1){
      lagSol.updrmin(std::max(Flow.rate, Flow.burst/Flow.deadline));
      feas = lagSol.isFeasible();
    }
  */

 // caps[] holds numLinks entries (indices 0 .. numLinks - 1, i.e. 0 .. dx):
 // the loop condition must therefore guard on "j < dx", not "j < numLinks",
 // since the body increments j *before* indexing caps[ j ]. With the
 // off-by-one that used to be here, an instance whose Lagrangian
 // subproblem is infeasible at every single capacity (feas stays nonzero
 // through the last valid index, numLinks - 1) drove j one step further,
 // to numLinks, and read caps[ numLinks ] / used it via updrmin(): one
 // double past the end of the "new double[ numLinks ]" block allocated
 // above. That is a heap out-of-bounds read, so whatever happened to sit
 // in the adjacent heap memory (which differs from run to run depending
 // on allocator/ASLR state, not on the instance data) was fed to
 // isFeasible() as if it were a real capacity; on the runs where that
 // garbage looked "feasible", crit_capc below was set from it instead of
 // correctly falling through to the BenStat = Infeasible branch, silently
 // corrupting the whole Inizial()/line-search window that crit_capc seeds
 // for this flow -- while a different run, with different garbage, could
 // still stumble onto a correct answer, exactly the non-reproducibility
 // this hunts
 while( feas != 0 && j < dx ) {
  checkDeadline();
  j++;

  if( caps[ j ] != caps[ j - 1 ] ) //same rmin implies same result
  {
   lagSol.updrmin( caps[ j ] );
   feas = lagSol.isFeasible();
   if(oracle_failed()) return nullptr;
   }
  }

 crit_capc = caps[ j ];

 if( feas == 0 ) {
  BenStat = OK;
  auto bounds = std::make_unique< double[] >( 2 );

  if( Flow.rate < Flow.burst / Flow.deadline )
   bounds[ 0 ] =
    Flow.burst /
    Flow.deadline; //in any case this is the lower bound for r_min;
  else
   bounds[ 0 ] = Flow.rate;

  lagSol.updrmin( caps[ dx ] );
  feas = lagSol.isFeasible();
  if(oracle_failed()) return nullptr;

  if( feas == 0 ) //if it is fine for the last capacity we have the range;
  {
   bounds[ 1 ] = caps[ dx ];

   return bounds.release();
   }
  else  // otherwise binary search over the capacity vector to find the
          // minimum one
  {
   sx = j; //starting from the lower bound;

   //FIXME: this could be improved, observing that capacities often repeat
   //and by doing a check on sx+1, since often only one feasible value exists.
   while( dx - sx > 1 ) {
    checkDeadline();
    cent = ( sx + dx ) / 2;
    lagSol.updrmin( caps[ cent ] );
    feas = lagSol.isFeasible();
    if(oracle_failed()) return nullptr;

    if( feas == 0 )
     sx = cent;
    else
     dx = cent;
    }

   lagSol.updrmin( caps[ dx ] );
   feas = lagSol.isFeasible();
   if(oracle_failed()) return nullptr;
   if( feas == 0 ) {
    bounds[ 1 ] = caps[ dx ];
    }
   /*lagSol.updrmin(caps[dx]+1);
        feas = lagSol.isFeasible();
        if(feas==0)
        {
          cout<<"limitrmin"<<endl;
          exit(1);
        } }*/


   else {
    bounds[ 1 ] = caps[ sx ];
    }

   /* lagSol.updrmin(caps[sx]+1);
          feas = lagSol.isFeasible();
          if(feas==0)
          {
            cout<<"sx limitrmin"<<endl;
            exit(1);
          } }*///the doubt remains that in these cases there could be
                //  some margin left

   /**FIXME: if the SPT becomes disconnected when r_min equals a certain
          capacity, it is clear that we cannot go any higher, but if the
          Lagrangian simply becomes infeasible, is it equally clear that,
          in the large gap between the last feasible capacity
          and the first infeasible one, there are no salvageable values?*/

   return bounds.release();
   }

  } //if the problem is feasible

 else {
  BenStat = Infeasible;
  return( NULL );
  }
 }

/*--------------------------------------------------------------------------*/

/// recursively sorts caps[ sx .. dx ] in nondecreasing order
/** Randomized recursive quicksort (a random pivot in [ sx , dx ] is
 * chosen at each call to avoid worst-case behaviour on already-sorted
 * input) of the array of link capacities caps[], used by Limitrmin() to
 * enable a binary search over the feasibility of the Lagrangian
 * subproblem as a function of r_min. */

double BenBound::infeasLeft( double lo , double t ) const
{
 double c = -Inf< double >();  // the largest capacity below t
 for( int i = 0 ; i < numLinks ; ++i )
  if( ( Links[ i ].capacity < t ) && ( Links[ i ].capacity > c ) )
   c = Links[ i ].capacity;
 return( ( c >= lo ) ? c : t );
 }

/*--------------------------------------------------------------------------*/

void BenBound::capSort( int sx , int dx ) //Randomized recursive quicksort.
{
 int pivot , rango;
 srand( (unsigned)time( NULL ) );

 if( sx < dx ) {
  pivot = rand() % ( dx - sx ) + sx;

  rango = Distrib( sx , pivot , dx );
  capSort( sx , rango - 1 );
  capSort( rango + 1 , dx );
  }
 }

/*--------------------------------------------------------------------------*/

/// Lomuto/Hoare-style partition of caps[ sx .. dx ] around caps[ pv ]
/** Partition step of capSort()'s quicksort: moves the pivot element
 * caps[ pv ] to the end of the range, then partitions caps[ sx .. dx ]
 * so that all elements <= the pivot come before it and all elements
 * >= the pivot come after it, finally placing the pivot in its sorted
 * position and returning that position. */

int BenBound::Distrib( int sx , int pv , int dx )  // private method for
                                                   // quicksort
{
 int i , j;

 if( pv != dx )
  Swap( pv , dx );

 i = sx;
 j = dx - 1;

 while( i <= j ) {
  while( i <= j && caps[ i ] <= caps[ dx ] )
   i++;

  while( i <= j && caps[ j ] >= caps[ dx ] )
   j--;

  if( i < j )
   Swap( i , j );
  }

 if( i != dx )
  Swap( i , dx );

 return( i );
 }

/*--------------------------------------------------------------------------*/

/// swaps caps[ a ] and caps[ b ]

void BenBound::Swap( int a , int b ) //private method for quicksort
{
 double temp;

 temp = caps[ a ];
 caps[ a ] = caps[ b ];
 caps[ b ] = temp;
 }

/*--------------------------------------------------------------------------*/

/// releases all dynamically allocated memory and clears container members

void BenBound::clean_up()
{
 if( Links != 0 ) {
  delete[] Links;
  Links = 0;
  }
 if( Nodes != 0 ) {
  delete[] Nodes;
  Nodes = 0;
  }
 if( caps != 0 ) {
  delete[] caps;
  caps = 0;
  }

 for( int i = 0 ; i < Q.size() ; i++ )
  Q[ i ].Cuts.clear();
 Q.clear();

 xPlot.clear();

 SOLUTION.clear();
 HeurSOLUTION.clear();
 }

/*--------------------------------------------------------------------------*/

// empties Q and gives the bounds, the counters and the flags of the search
// their values before any Solve(), for the instance currently loaded

void BenBound::reset_search( void )
{
 f_cut_budget_reached = false;
 f_continue_solve = false;
 f_probe_cache.clear();
 f_probe_cache_hits = f_envelope_cache_hits = f_envelope_recomputations = 0;
 for( int i = 0 ; i < Q.size() ; i++ )
  Q[ i ].Cuts.clear();
 Q.clear();

 ObjVal = Inf< double >();
 HeurVal = Inf< double >();
 HeurSOLUTION.assign( numLinks , 0.0 );
 BestUB = Inf< double >();
 BestUBrmin = -1;
 BestLB = -Inf< double >();
 ApproxVal = -Inf< double >();
 solvedflag = 0;
 counter_ite_Ben = 0;
 counter_ite_Lag = 0;
 is_convex_iteration = false;
 degenerate_streak = 0;
 unsortedSplits = 0;
 }


/*--------------------------------------------------------------------------*/
/*-------------------------- End File BenBound.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
