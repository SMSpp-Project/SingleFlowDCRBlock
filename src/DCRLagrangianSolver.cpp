/*--------------------------------------------------------------------------*/
/*-------------------------- File DCRLagrangianSolver.cpp ------------------*/
/*--------------------------------------------------------------------------*/

/** @file
 * Implementation of the DCRLagrangianSolver class [see
 * DCRLagrangianSolver.h], which computes the Lagrangian dual of the
 * Single-Flow Single-Path SRP Delay Constrained Routing problem, for a
 * given minimum per-hop rate r_min, by a two-cut line search over the
 * Lagrangian multiplier driving repeated Shortest Path Tree solves.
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

#include "DCR.h"
#include "SPT.h"
#include "DCRLagrangianSolver.h"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
#include <stdexcept>


/*--------------------------------------------------------------------------*/
/*--------------------- IMPLEMENTATION OF DCRLagrangianSolver---------------*/
/*--------------------------------------------------------------------------*/
// Solves, by a two-cut line search, the Lagrangian dual of DCR w.r.t. the
// delay constraint. The class keeps a copy of the network structure on
// which arcs can be closed/reopened via the ModCaps vector; out of this it
// builds a "reduced graph" that discards all arcs whose capacity is below
// r_min (given as input at load time), and out of the reduced graph it
// builds the simplified arc list that is actually fed to the SPT solver.

/*--------------------------------------------------------------------------*/
/*--------------------------- PUBLIC METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTRUCTOR --------------------------------*/
/*--------------------------------------------------------------------------*/
// constructs an "empty" solver: all fields are given their default/neutral
// value, and all the vectors used to store the reduced graph and the
// solution are given a placeholder size of 1; the object becomes usable
// only after LoadProblem() has been called.

DCRLagrangianSolver::DCRLagrangianSolver( void )
{
 eps = 1e-10; //Eps<double>();
 //cout<<"precision: "<<eps<<endl;
 ObjVal = -Inf< double >();
 InterVal = 0;
 lambda = 0;
 HeurVal = 0;

 maxCutSize = 50;

 LimitVal = 0;
 cardRedGraph = 0;

 num_ite = 0;

 lagstat = Error;
 solvedflag = 0;
 inizialflag = 0;
 reoptflag = 0;

 timer = 0;
 RedGraLinks.resize( 1 );
 RedGraPos.resize( 1 );
 Linksp.resize( 1 );
 Links = 0;
 Nodes = 0;
 ModCaps.resize( 1 );
 //XSol = 0;
 numHops = 0;
 RSol.resize( 1 );
 RSolCosts.resize( 1 );
 SPLabels.resize( 1 );
 Cuts.resize( 1 );
 solneg.resize( 1 );
 solpos.resize( 1 );
 checkSolPos.resize( 1 );
 checkSolNeg.resize( 1 );
 OptPath.resize( 1 );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------------LOAD DATA ------------------------------*/
/*--------------------------------------------------------------------------*/
// loads a full instance (network + single flow + r_min) from memory: see
// LoadProblem() in DCRLagrangianSolver.h

void DCRLagrangianSolver::LoadProblem( int nnodes , int nlinks ,
                                       DCR::DCRFlow flow ,
                                       DCR::DCRLink * links ,
                                       DCR::DCRNode * nodes , double mtu ,
                                       double r_min )
{

 clean_up();

 // once any data from previous calls has been cleared, save the new
 // data and reset all the solution/status flags - - - - - - - - - - -
 numNodes = nnodes;
 branchP.clear();
 branchM.clear();
 numLinks = nlinks;
 MTU = mtu;
 rmin = r_min;
 ObjVal = -Inf< double >();
 lambda = 0;
 HeurVal = Inf< double >();  // no delay-feasible solution found yet

 num_ite = 0;

 inizialflag = 0;
 solvedflag = 0;
 reoptflag = 0;
 nonposflag = 0;
 copyDataArray( flow , links , nodes );

 RSOLS.resize( nlinks );
 HeurRSOLS.assign( nlinks , 0.0 );

 checkWarmKey();
 }

/*--------------------------------------------------------------------------*/

// loads a new flow while keeping the previously loaded network data: see
// LoadProblem( DCR::DCRFlow ) in DCRLagrangianSolver.h

void DCRLagrangianSolver::LoadProblem( DCR::DCRFlow flow )
{
 branchP.clear();
 branchM.clear();

 ////FIXME: should this reopen all the arcs that have been closed?
 //currently it does; comment out the assignment to ModCaps in the
 //second for loop below if this is not desired.
 int i;

 ///since clean_up() cannot be called here (it would destroy the
 //network structure), only what is strictly necessary is cleared:
 for( i = 0 ; i < Cuts.size() ; i++ ) {
  Cuts[ i ].RSol.clear();
  }

 Cuts.clear();


 /// install the new data and reset the solution/status flags
 ObjVal = -Inf< double >();
 lambda = 0;
 HeurVal = Inf< double >();
 HeurRSOLS.assign( numLinks , 0.0 );

 inizialflag = 0;
 solvedflag = 0;
 reoptflag = 0;

 num_ite = 0;

 ModCaps.resize( numLinks );

 Flow = flow;
 checkWarmKey();

 for( i = 0 ; i < numLinks ; i++ ) {
  Links[ i ].cost = Flow.costs[ i ];
  ModCaps[ i ] = Links[ i ].capacity; //reopens all the arcs
  }
 }
/*--------------------------------------------------------------------------*/
/*----------------------------------MODIFIERS-------------------------------*/
/*--------------------------------------------------------------------------*/
// changes r_min without reloading the rest of the problem data: see
// updrmin() in DCRLagrangianSolver.h

void DCRLagrangianSolver::updrmin( double r_min )

{

 // if(rmin-r_min > 0)
 //cout<<"it has decreased!"<<endl;

 if( rmin != r_min ||
     solvedflag ==
      0 ) //otherwise the problem had already been solved for this rmin
 {
  lambda = 0;
  branchP.clear();
  branchM.clear();
  inizialflag = 0;

  solvedflag = 0;
  reoptflag = 1; //try Reopt() in Solve()

  ObjVal = -Inf< double >();
  HeurVal = Inf< double >();
  HeurRSOLS.assign( numLinks , 0.0 );

  /*  for(int i = 0; i < Cuts.size(); i++)
     cout<<"slope of cut: "<<i<<" = "<<Cuts[i].c.m;

   cout<<endl;*/

  //discard the arcs used for SP and the reduced-graph structure
  /* ModCaps.clear();
     SPLabels.clear();
     RedGraLinks.clear();
     RedGraPos.clear();
     RSol.clear();
     RSolCosts.clear();
     Linksp.clear();*/

  rmin = r_min;
  }
 //else reoptflag = 0;
 // cout<<"lambda after updrmin"<<lambda<<endl;
 //one could require else solvedflag = 1, but it should already have
 // remained so from the previous iteration.
 }

/*--------------------------------------------------------------------------*/

void DCRLagrangianSolver::closeArcs( std::vector< int > arcs , int na )
{
 branchP.clear();
 branchM.clear();
 int i;

 inizialflag = 0;

 for( i = 0 ; i < na ; i++ )
  ModCaps[ arcs[ i ] ] = 0;

 //we avoid modifying the capacities in Links, because in that case
 //we would lose the information about what that capacity used to be,
 //which would make it impossible to later reopen the closed arcs.
 //The ModCaps vector keeps track of every modification to the capacities.
 }

/*--------------------------------------------------------------------------*/
// reopens a set of previously closed arcs, restoring the original capacity
// stored in Links into the corresponding entry of ModCaps

void DCRLagrangianSolver::openArcs( int * arcs , int na )
{
 branchP.clear();
 branchM.clear();
 int i;

 inizialflag = 0;

 for( i = 0 ; i < na ; i++ )
  ModCaps[ arcs[ i ] ] = Links[ arcs[ i ] ].capacity;
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- GET METHODS-----------------------------------*/
/*--------------------------------------------------------------------------*/
// The idea behind this method is that checking feasibility of the
// Lagrangian relaxation only requires the initialization phase of the
// problem; hence, if only this is of interest and the answer turns out to
// be positive, we avoid generating all the information that solving the
// full problem would produce.
bool DCRLagrangianSolver::isFeasible( void )
{
 if(reopt_enabled && rmin>0) {
  ++restart_stats.feasibility_checks;
  checkDeadline();setReducedGraph();
  std::vector<SPT::SPTLink> delay;
  for(int a=0;a<cardRedGraph;++a) {
   const auto & e=RedGraLinks[a];
   delay.push_back({e.startnode,e.endnode,MTU/e.capacity+MTU/e.speed+e.delay+
                    Nodes[e.startnode].delay,0});
  }
  SPT feasibility;feasibility.setDeadline(getDeadline());
  feasibility.LoadProblem(numNodes,cardRedGraph,delay,Flow.sourcenode,Flow.sinknode);
  feasibility.Solve();
  const long double d=static_cast<long double>(feasibility.getDistance())+
                      static_cast<long double>(Flow.burst)/rmin;
  const long double reserve=128*std::numeric_limits<double>::epsilon()*(numNodes+numLinks+1)*
                            std::max({1.0L,std::abs(d),std::abs(static_cast<long double>(Flow.deadline))});
  if(feasibility.getStatus()==SPT::Infeasible ||
     (feasibility.getStatus()==SPT::OK && d-reserve>Flow.deadline)) {
   lagstat=Infeasible;inizialflag=solvedflag=0;labels_pending=false;
   ++restart_stats.feasibility_rejections;
   // Historical API: ZERO means feasible, ONE means infeasible.
   return true;
  }
  // Keep the legacy initialization for feasible and rounded-boundary
  // points: callers also consume its cuts, labels and rate witnesses.
 }
 Inizial();

 inizialflag = 1; //signals that the problem has already been initialized,
 //so that, should it later be solved again with the same data, this
 //phase can be skipped.

 if( lagstat == 0 )
  return( 0 );
 else
  return( 1 );
 }

/*--------------------------------------------------------------------------*/
// solves SP for lambda = 0 and, if needed, for a small lambda = eps; by
// comparing the two objective values it is decided whether lambda = 0 is
// already the optimal multiplier (see is0opt() in DCRLagrangianSolver.h)

bool DCRLagrangianSolver::is0opt( void )
{
 std::vector< int > path;
 double beta_0 = Flow.burst / rmin - Flow.deadline;
 double alpha = 0;     //initialized
 double beta = beta_0; //to the constant term.
 double nulobj = 0;
 double epsobj = 0;
 int i;

 // solve the Shortest Path Tree subproblem at lambda = 0 - - - - - - - -

 lambda = 0;

 setReducedGraph();

 setSPTcosts();

 // the reduced graph has just been rebuilt for rmin: the SPT has to be
 // given it, not only its costs, which it would read as those of the arcs
 // of the reduced graph it last had
 spt.LoadProblem( numNodes , cardRedGraph , Linksp , Flow.sourcenode ,
                  Flow.sinknode );
 if(!solveSPT()) return false; //solve SP with this new lambda.

 nhops = spt.getNHops();

 path.resize( nhops );
 path = spt.getPath(); //path holds the arc indices of the optimal SP tour.

 for( i = 0 ; i < nhops ; i++ ) //compute the values of beta and alpha.
 {
  beta += MTU / Linksp[ path[ i ] ].rstar +
          MTU / RedGraLinks[ path[ i ] ].speed +
          RedGraLinks[ path[ i ] ].delay +
          Nodes[ RedGraLinks[ path[ i ] ].startnode ].delay;
  alpha += RedGraLinks[ path[ i ] ].cost * Linksp[ path[ i ] ].rstar +
            RedGraLinks[ path[ i ] ].fixed;
  }

 if( beta <= 0 ) {
  //the path is already delay-feasible: save it as a heuristic solution
  if( HeurVal >= alpha ) {
   HeurVal = alpha;

   HeurRSOLS.assign( numLinks , 0.0 );
   for( int hi = 0 ; hi < nhops ; hi++ )
    HeurRSOLS[ RedGraPos[ path[ hi ] ] ] = Linksp[ path[ hi ] ].rstar;
   }

  return( 0 ); //then lambda = 0 is optimal
  }
 else //otherwise try with a small lambda = eps - - - - - - - - - - - - -
 {
  nulobj = alpha;
  lambda = 1e-6;

  alpha = 0;
  beta = beta_0;

  setSPTcosts();

  spt.updCosts( Linksp );
  if(!solveSPT()) return false; //solve SP with this new lambda.

  nhops = spt.getNHops();

  path.resize( nhops );
  path = spt.getPath(); //path holds the arc indices of the optimal SP tour.

  for( i = 0 ; i < nhops ; i++ ) //compute the values of beta and alpha.
  {
   beta += MTU / Linksp[ path[ i ] ].rstar +
           MTU / RedGraLinks[ path[ i ] ].speed +
           RedGraLinks[ path[ i ] ].delay +
           Nodes[ RedGraLinks[ path[ i ] ].startnode ].delay;
   alpha += RedGraLinks[ path[ i ] ].cost * Linksp[ path[ i ] ].rstar +
            RedGraLinks[ path[ i ] ].fixed;
   }

  epsobj = alpha + lambda * beta;

  //cout<< " value at eps "<<epsobj<< " value at 0 "<<nulobj<<endl;

  // if the Lagrangian value increases with lambda, lambda = 0 is NOT
  // optimal (the dual function is still rising); otherwise it is
  if( epsobj > nulobj )
   return( 1 );
  else
   return( 0 );
  }
 }

/*--------------------------------------------------------------------------*/

double DCRLagrangianSolver::getLambda( void )
{
 //cout<<"the lambda passed by the lagrangian is"<<lambda<<endl;
 return( lambda );
 }

/*--------------------------------------------------------------------------*/


// returns the convex combination of the positive- and negative-slope
// rate solutions that (approximately) zeroes out the delay slack: the
// combination weight molt is chosen so that betaneg and betapos, the
// slopes of the two solutions, average out to (approximately) zero
std::vector< double > DCRLagrangianSolver::getCheckSol( void )
{
 double molt;
 std::vector< double > checkSol;
 int i;


 if( nonposflag == 0 )
  molt = betaneg / ( betaneg - betapos );
 else
  molt = 0;

 //molt = 0;

 checkSol.resize( solneg.size() );

 // cout<<"solution of size"<< checkSol.size();

 for( i = 0 ; i < checkSol.size() ; i++ )
  checkSol[ i ] = ( 1 - molt ) * solpos[ i ] + (molt)*solneg[ i ];

 return( checkSol );
 }


/*--------------------------------------------------------------------------*/

std::vector< int > DCRLagrangianSolver::getCheckSolPos()
{
 return( checkSolPos );
 }


/*--------------------------------------------------------------------------*/

std::vector< int > DCRLagrangianSolver::getCheckSolNeg()
{
 return( checkSolNeg );
 }


/*--------------------------------------------------------------------------*/

double
DCRLagrangianSolver::getInterVal( void ) //shouldn't really be necessary
{
 return( InterVal );
 }

/*--------------------------------------------------------------------------*/

double DCRLagrangianSolver::getOptBeta()
{
 return( optBeta );
 }

/*--------------------------------------------------------------------------*/

double DCRLagrangianSolver::getObjVal( void )
{
 return( ObjVal );
 }

/*--------------------------------------------------------------------------*/

std::vector< double > DCRLagrangianSolver::getSPLabels( void )
{
 if(labels_pending) { SPLabels=spt.getLabel();labels_pending=false; }
 return( SPLabels );
 }

/*--------------------------------------------------------------------------*/

int DCRLagrangianSolver::getnumHops()
{
 return( numHops );
 }

/*--------------------------------------------------------------------------*/


std::vector< int > DCRLagrangianSolver::getPath()
{
 return( OptPath );
 }


/*--------------------------------------------------------------------------*/

std::vector< double > DCRLagrangianSolver::getRSol()
{
 return( RSol );
 }

/*--------------------------------------------------------------------------*/

std::vector< double > DCRLagrangianSolver::getRSolCosts()
{
 return( RSolCosts );
 }


/*--------------------------------------------------------------------------*/


std::vector< int > DCRLagrangianSolver::getRedGraphPos()
{
 return( RedGraPos );
 }

/*--------------------------------------------------------------------------*/

int DCRLagrangianSolver::getCardRedGraph()
{
 return( cardRedGraph );
 }


/*--------------------------------------------------------------------------*/


std::vector< int > DCRLagrangianSolver::getComplGraph()
{
 return( ComplGraph );
 }


/*--------------------------------------------------------------------------*/

double DCRLagrangianSolver::getHeurVal()
{
 return( HeurVal );
 }

/*--------------------------------------------------------------------------*/
/* vector<DCRLagrangianSolver::Cut_Val> DCRLagrangianSolver::getCuts(void)
   {
        return(Cuts);
   }*/


/*--------------------------------------------------------------------------*/


double DCRLagrangianSolver::DCRgetTime( void )
{
 return( timer ? timer->Read() : 0 );
 }


/*--------------------------------------------------------------------------*/

DCRLagrangianSolver::LAGStatus DCRLagrangianSolver::getStatus( void )
{
 return( lagstat );
 }

/*--------------------------------------------------------------------------*/

int DCRLagrangianSolver::getNumIte( void )
{
 return( num_ite );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- SET TIME METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void DCRLagrangianSolver::DCRsetTime( bool timeON )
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

void DCRLagrangianSolver::DCRstartTime( void )
{
 if( ! timer )
  throw( std::logic_error( "DCRLagrangianSolver::DCRstartTime: no timer "
                           "was set" ) );

 timer->Start();
 }

/**< If timer was set or re-set, starts or re-starts timer ticking. */


/*--------------------------------------------------------------------------*/

void DCRLagrangianSolver::DCRstopTime( void )
{
 if( ! timer )
  throw( std::logic_error( "DCRLagrangianSolver::DCRstopTime: no timer "
                           "was set" ) );

 timer->Stop();
 }

/**< If timer was set, stops timer ticking. */

/*--------------------------------------------------------------------------*/

void DCRLagrangianSolver::DCRsetTimeLimit( long secs )
{
 tlimit = secs;
 }

/**< Sets a time limit for the solver.
 * \param secs long expressing timelimit in seconds */

/*--------------------------------------------------------------------------*/
/*----------------------------------SOLVE-----------------------------------*/
/*--------------------------------------------------------------------------*/

void DCRLagrangianSolver::Solve( void )
{
 if(reopt_enabled) { solve_reoptimized();return; }
 checkDeadline();
 int i;
 int opt = 1; //signals whether Reopt() has replaced the initialization
 std::vector< int > path;


 double releps; //max between ObjVal and 1, for the relative precision.

 double alpha;
 double beta;
 double beta_o =
  Flow.burst / rmin - Flow.deadline; //to avoid recomputing this value

 reoptflag = 0; //DEBUG: disables reoptimization
 //inizialflag == 0;

 // if a warm-start is requested, try Reopt() first; it may or may not
 // succeed in producing a valid pCut/mCut pair without a full Inizial()
 if( reoptflag == 1 ) {
  opt = Reopt();
  }

 //cout<<"opt = "<<opt<<" inizialflag = "<<inizialflag<<endl;
 if( opt == 1 ) {
  // Reopt() did not warm-start (or was not attempted): a full
  // initialization is needed, unless it was already performed (e.g.
  // by a previous call to isFeasible() on the same data)
  if( inizialflag == 0 ) {
   Inizial();
   if(lagstat == Error) return;
   inizialflag = 1;
   }
  }
 else {
  // Reopt() succeeded: pCut/mCut/lambda are already set up, we only
  // need the reduced graph to be current for the line search below
  setReducedGraph();
  //setSPTcosts();
  // spt.LoadProblem(numNodes, cardRedGraph, Linksp, Flow.sourcenode,
  // Flow.sinknode);
  }
 //cout<<"initialized"<<endl;
 //cout<<"lagstat ="<<lagstat<<endl;

 // two-cut line search: iterate as long as the problem is known to be
 // feasible and not already solved - - - - - - - - - - - - - - - - - -
 // use_bisection, set at the end of an iteration, forces the *next* one
 // to evaluate at the plain bisection midpoint of [ pLambda , mLambda ]
 // instead of the naive line-intersection lambda: see the note on
 // pLambda / mLambda in the header for why this fallback exists.
 // bisect_retries counts how many times this has fired so far, capped at
 // max_bisect_retries: bracket_has_room already bounds this to at most
 // ~60 halvings on its own relative-precision grounds, so the cap is a
 // pure safety margin against a case that unexpectedly fails to shrink,
 // preventing an unbounded blow-up in solve time on larger instances
 bool use_bisection = false;
 int bisect_retries = 0;
 static constexpr int max_bisect_retries = 100;
 if( lagstat == OK && solvedflag != 1 ) {
  do {
   checkDeadline();
   ////variables to save the new cut: generated at every iteration
   ///because extending their lifetime would cause a deterioration of
   //the data previously stored in the Cuts vector.

   DCRLagrangianSolver::Cut_Val
    cut; //cut and solution to be inserted into the saved cuts

   // vector<double> tempRsol;  //generated solutions to be saved together with
   // the cuts
   // cout<<"beta_0 = "<<beta<<" "<<betainizial<<" "<<Flow.burst / rmin -
   // Flow.deadline<<endl;
   //intercept and slope of the new cut
   alpha = 0;     //initialized
   beta = beta_o; //to the constant term.

   if( use_bisection ) {
    // the previous iteration's naive intersection converged to a lambda
    // where beta is not actually close to 0: fall back to plain
    // bisection of the true [ pLambda , mLambda ] bracket for this one
    // trial, in case the spurious convergence was only an artifact of a
    // loose bracket rather than a genuine gap (see the note on
    // pLambda / mLambda)
    lambda = ( pLambda + mLambda ) / 2;
    use_bisection = false;
    }
   else
    lambda =
     ( mCut.q - pCut.q ) /
     ( pCut.m -
       mCut.m ); //lambda is set to the intersection point of the two cuts.

   if( lambda <
       0 ) //also add to the line search the linear constraint lambda = 0;
   {
    lambda = 0; /*cout<<"I am forcing lambda = 0";*/
    }

   //cout<<"inside lagrange, how does lambda evolve?"<<lambda<<endl;
   InterVal =
    mCut.q +
    lambda *
     mCut
      .m;  // old line (either one, it makes no difference) evaluated at the
           // new point.
          //cout<<"InterVal = "<<InterVal<<endl;
          //vector<double> tempRsol;

   //cout<<"1beta_0 ="<<beta_o<<endl;
   setSPTcosts(); //new lambda, new costs.
   spt.updCosts( Linksp );
   if(!solveSPT()) return; //solve SP with this new lambda.

   nhops = spt.getNHops();

   path.resize( nhops );
   cut.RSol.resize( nhops );
   //tempRsol.resize(nhops);


   // cout<<"2beta_0 ="<<beta_o<<endl;
   path = spt.getPath(); //path holds the arc indices of the optimal SP tour.

   for( i = 0 ; i < nhops ; i++ ) //compute the new values of beta and alpha.
   {
    beta += MTU / Linksp[ path[ i ] ].rstar +
            MTU / RedGraLinks[ path[ i ] ].speed +
            RedGraLinks[ path[ i ] ].delay +
            Nodes[ RedGraLinks[ path[ i ] ].startnode ].delay;
    alpha += RedGraLinks[ path[ i ] ].cost * Linksp[ path[ i ] ].rstar +
            RedGraLinks[ path[ i ] ].fixed;
    //tempRsol[i] = Linksp[path[i]].rstar;
    cut.RSol[ i ] = Linksp[ path[ i ] ].rstar;
    }

   optBeta = beta;

   if( beta < -1e-20 ) {
    // this path is delay-feasible at lambda, but lambda is whatever the
    // shortest-path line search's own trial happened to be, not tuned
    // for this specific, now-fixed path at all: squeeze out the slack
    // (see tightenPath()) before deciding whether it improves on
    // HeurVal, so a path is never passed over in favour of a costlier
    // one purely because the *other* one's lambda got closer to its own
    // delay-tight point
    double t_alpha = alpha , t_beta = beta;
    std::vector< double > t_rstar( nhops );
    for( int hi = 0 ; hi < nhops ; hi++ )
     t_rstar[ hi ] = Linksp[ path[ hi ] ].rstar;
    tightenPath( path , nhops , t_alpha , t_beta , t_rstar );

    if( t_alpha <= HeurVal ) {
     HeurVal = t_alpha;

     // save the routing that attains this HeurVal *now*, from the path/
     // nhops of *this* iteration: HeurRSOLS must not be filled in after
     // the do-while loop below exits, the way RSOLS is, because a later
     // iteration can overwrite path/nhops with a different (possibly
     // delay-infeasible) routing before the loop ends, leaving HeurVal
     // and the routing that justifies it permanently out of sync
     HeurRSOLS.assign( numLinks , 0.0 );
     for( int hi = 0 ; hi < nhops ; hi++ )
      HeurRSOLS[ RedGraPos[ path[ hi ] ] ] = t_rstar[ hi ];
     }
    } //save the best delay-feasible primal solution found so far

   /*
         /////save the data for the CHECK against CPLEX!!!!
         if(beta < 0)
         {
           solneg.resize(nhops);

           checkSolNeg.resize(nhops);

           for(i = 0; i < nhops; i++)
           {
            solneg[i] = Linksp[path[i]].rstar;
            checkSolNeg[i] = RedGraPos[path[i]];
           }
           betaneg = beta;
         }
         else
         {
           solpos.resize(nhops);
           checkSolPos.resize(nhops);

           for(i = 0; i < nhops; i++)
            {
              solpos[i] = Linksp[path[i]].rstar;
             checkSolPos[i] = RedGraPos[path[i]];
           }
           betapos = beta;

         }
         ///end of the saving, comment out in the future to save memory
    */
   cut.c.m = beta;
   cut.c.q = alpha;

   cut.RSolsize = nhops;
   cut.rmin = rmin;

   if( Cuts.size() < maxCutSize )
    Cuts.push_back( cut ); //save the new cut

   UpdCut( alpha , beta ,
          lambda ); //update the value of one of the two optimal cuts.
   capturePair( beta >= 0 );

   ObjVal =
    alpha +
    lambda *
     beta;  // new line evaluated at the point, i.e. the objective function
            // value.

   if( InterVal > 1 )
    releps = InterVal;
   else
    releps = 1;

   //cout<<"in solve absolute difference"<<(InterVal - ObjVal)<<endl;
   //cout<<"relative threshold"<<eps*releps<<endl<<endl;
   num_ite++;

   // the two-cut model (InterVal) and the fresh evaluation (ObjVal) can
   // agree -- satisfying the convergence test below -- even though beta
   // is nowhere near 0: e.g. once every arc on the shortest path has its
   // rate clamped at its own capacity, lambda no longer moves (alpha,
   // beta) at all, so re-evaluating there trivially "confirms" a bracket
   // that was never actually narrowed onto the true beta == 0 crossing
   // (see the note on pLambda / mLambda). Detect this and, as long as the
   // true bracket still has room, retry once at its plain bisection
   // midpoint instead of accepting the spurious convergence -- this
   // recovers cases where the bracket was simply too loose; a further
   // "converged with room left" event on the very next iteration (the
   // bracket having genuinely halved) instead signals that the gap is
   // real (typically a discontinuous switch to a cheaper-but-infeasible
   // shortest path) and there is nothing more bisection can do about it
   if( ( InterVal - ObjVal ) <= eps * releps ) {
    const bool beta_not_tight =
     std::abs( beta ) > 1e-6 * std::max( 1.0 , std::abs( Flow.deadline ) );
    const bool bracket_has_room =
     std::abs( pLambda - mLambda ) >
     1e-9 * std::max( 1.0 , std::abs( mLambda ) );
    use_bisection = beta_not_tight && bracket_has_room &&
                    ( bisect_retries < max_bisect_retries );
    if( use_bisection )
     bisect_retries++;
    }

   } while(
   ( ( InterVal - ObjVal ) >
     ( eps *
       releps ) ) ||  /// gap > epsilon * max{1,InterVal}: convergence test
                      /// of the line search
   use_bisection );

  //cout<<" eps = "<<eps<<endl;
  //cout<<"in solve relative difference"<<(InterVal - ObjVal)/InterVal<<endl;
  //cout<<endl<<endl<<"beta = "<<beta<<endl<<endl;
  //cout<<endl<<endl<<"alpha = "<<alpha<<endl<<endl;

  //cout<<"number of line search iterations"<<counter<<endl;
  //cout<<"past the iteration?"<<endl;

  // save the node potentials (dual solution) of the last SP solve - - - -
  SPLabels.resize( numNodes );

  std::vector< double > labels;

  labels = spt.getLabel(); //save the potentials.

  for( i = 0 ; i < numNodes ; i++ )
   SPLabels[ i ] = labels[ i ];

  //cout<<"print?"<<endl;

  RSol.resize( nhops );
  RSolCosts.resize( nhops );

  for( i = 0 ; i < numLinks ; i++ )
   RSOLS[ i ] = 0.0;

  for( i = 0 ; i < nhops ;
       i++ ) //save the (r_ij, f_ij) pairs of the optimal solution
  {
   RSol[ i ] = Linksp[ path[ i ] ].rstar;
   //std::cout << i << "," << RSol[i] << std::endl;
   RSolCosts[ i ] = Linksp[ path[ i ] ].cost;
        }

  // also fill in RSOLS, the rate solution indexed over *all* the arcs
  // of the (unreduced) network, leaving 0 wherever an arc is unused.
  // path[ j ] is an index into the REDUCED graph (Linksp / RedGraLinks,
  // sized cardRedGraph: only the arcs whose capacity supports the current
  // rate); it must be translated back to the original arc index via
  // RedGraPos[] before comparing against i, which ranges over the full,
  // unreduced graph -- comparing i directly to path[ j ] matches an
  // original arc index against a reduced-graph one, which are unrelated
  // numbering spaces, and reports essentially arbitrary arcs as "used"
  for( int i = 0 ; i < numLinks ; i++ )
   for( int j = 0 ; j < nhops ; j++ )
    if( i == RedGraPos[ path[ j ] ] )
     RSOLS[ i ] = RSol[ j ];


  numHops = nhops;
  solvedflag = 1;

  if( warmOn )
   recordWarm();

  } //if it had not already been solved and is not already deemed infeasible
 //if(solvedflag == 1)
 //cout<<"number of saved cuts"<<Cuts.size()<<endl;
 //cout<<"optimal lambda: "<<lambda<<" solved with status: "<<lagstat<<endl;

 path.clear();
 //cout<<"I did not perform the iteration"<<endl;
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ DESTRUCTOR --------------------------------*/
/*--------------------------------------------------------------------------*/
// destructor of DCRLagrangianSolver: just calls clean_up()

DCRLagrangianSolver::~DCRLagrangianSolver()
{
 clean_up();
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/
// deep-copies the network and flow data into the internal Links/Nodes
// arrays, and initializes ModCaps to the original arc capacities: see
// copyDataArray() in DCRLagrangianSolver.h

void DCRLagrangianSolver::copyDataArray( DCR::DCRFlow flow ,
                                         DCR::DCRLink * links ,
                                         DCR::DCRNode * nodes )
{
 int i;
 Links = new DCR::DCRLink[ numLinks ];
 ModCaps.resize( numLinks );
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
  ModCaps[ i ] = Links[ i ].capacity;
  }

 //cout<<"a capacity="<<Links[0].capacity<<endl;
 //cout<<"a cost="<<Links[0].cost<<endl;
 for( i = 0 ; i < numNodes ; i++ ) {
  Nodes[ i ].delay = nodes[ i ].delay;
  }
 }


/*--------------------------------------------------------------------------*/

// computes the trivial worst-case upper bound LimitVal: see getLimitVal()
// in DCRLagrangianSolver.h
void DCRLagrangianSolver::getLimitVal( void )
{
 int i;

 LimitVal = 0;

 for( i = 0 ; i < cardRedGraph ; i++ ) {
  if( RedGraLinks[ i ].cost > 0 )
   LimitVal +=
    RedGraLinks[ i ].cost *
    RedGraLinks[ i ].capacity; //saturate all the positive-cost arcs
  if( RedGraLinks[ i ].fixed > 0 )
   LimitVal += RedGraLinks[ i ].fixed;
  } //and sum up their costs.
 }
/*upper bound on the value of any feasible solution*/

/*--------------------------------------------------------------------------*/
// returns the Lagrangian cost of reserving rate r on arc lindex of the
// reduced graph, at the current lambda: see getCost() in
// DCRLagrangianSolver.h

double DCRLagrangianSolver::getCost( double r , int lindex )
{
 double c;
 double barl = MTU / RedGraLinks[ lindex ].speed +
               RedGraLinks[ lindex ].delay +
               Nodes[ RedGraLinks[ lindex ].startnode ].delay;
 c = lambda * barl + RedGraLinks[ lindex ].cost * r + lambda * MTU / r;

 return( c );
 }
/*<returns the costs for the arc lindex of SP as a function of r^*_ij,
  passed as input as r*/

/*--------------------------------------------------------------------------*/

// tries to warm-start the line search from the cached cuts after r_min has
// changed: see Reopt() in DCRLagrangianSolver.h
int DCRLagrangianSolver::Reopt( void )
{

 /*FIXME: find values of lambda for which the intersection between the
     cuts lies below the objective function value.
     Are we sure the cuts are saved in a safe way? (it would seem so)*/

 int isnegcut = 1; //flag telling whether a negative-slope cut is available
 int negpos;       //position of the negative-slope cut in Cuts
 int isposcut = 1; //same for positive-slope cuts
 int pospos;
 double epsrel; //factor for the relative precision
 int i , k;
 int delflag = 0; //flag for discarding solutions that are no longer feasible
 double someinter;
 double value;
 double approx;
 double min = Inf< double >();
 int minpos;
 int counterdeleted = 0;
 int maxiter = 0;

 //cout<<"cuts present"<<Cuts.size()<<endl;
 if( Cuts.size() <= 1 )
  return( 1 ); //a single cut, or none, is too little to reoptimize on

 for( i = 0 ; i < Cuts.size() ; i++ )  // check which solutions are still
                                       // feasible
 {
  //cout<<"nhops of the solution of cut "<<i<<" = "<<Cuts[i].RSolsize<<endl;
  for( k = 0 ; k < Cuts[ i ].RSolsize ; k++ ) {
   if( Cuts[ i ].RSol[ k ] <
       rmin ) //it is enough that this happens for a single r_ij
   {
    //cout<<Cuts[i].RSol[k]<<"-"<<rmin<<endl;
    delflag = 1; //in which case the solution is no longer feasible
    }
   }
  if( delflag == 1 ) {
   counterdeleted++;
   Cuts.erase( Cuts.begin() + i ); //so the cut is discarded
   i--;
   delflag = 0;
   }
  else //if the cut is still valid, check its slope
  //FIXME: a sensitivity margin could be added here
  {
   //correct the slope of the cut for the new value of rmin
   Cuts[ i ].c.m =
    Cuts[ i ].c.m - Flow.burst / Cuts[ i ].rmin + Flow.burst / rmin;
   //and record that the correction for this cut has been applied
   Cuts[ i ].rmin = rmin;

   if( Cuts[ i ].c.m < 0 ) {
    isnegcut = 0;
    negpos = i;
    }
   else {
    if( Cuts[ i ].c.m >= 0 ) //should be redundant
    {
     isposcut = 0;
     pospos = i;
     }
    }
   }
  }
 //cout<<"cuts deleted"<<counterdeleted<<endl;
 if( Cuts.size() <= 1 )
  return( 1 );
 //cout<<"there remain "<<Cuts.size()<<endl;

 if( isnegcut == 1 || isposcut == 1 )
  return( 1 ); //if no positive- or no negative-slope cut survived, give up

 ////line search for the optimal intersection among the still-feasible cuts

 pCut.m = Cuts[ pospos ].c.m;
 pCut.q = Cuts[ pospos ].c.q;
 mCut.m = Cuts[ negpos ].c.m;
 mCut.q = Cuts[ negpos ].c.q;

 do {
  checkDeadline();
  lambda = ( mCut.q - pCut.q ) / ( pCut.m - mCut.m );

  ////FIXME: understand why this happens!!!!!!!
  if( lambda < 0 ||
      std::abs( pCut.m - mCut.m ) < 1e-20 ) { //cout<<"Bug in reopt"<<endl;
   lambda = 0;
   return( 1 );
   }
  approx = mCut.q + lambda * mCut.m;

  for( i = 0 ; i < Cuts.size() ;
       i++ ) //to compute the function value at that lambda,
  {          //find which cut gives the lowest value.
   someinter = Cuts[ i ].c.q + lambda * Cuts[ i ].c.m;

   if( min >= someinter ) {
    min = someinter;
    minpos = i;
    }
        }

  value = Cuts[ minpos ].c.q + lambda * Cuts[ minpos ].c.m;

  UpdCut( Cuts[ minpos ].c.q , Cuts[ minpos ].c.m , lambda );

  if( approx > 1 )
   epsrel = approx;
  else
   epsrel = 1;

  //cout<<"here is the loop"<<endl;
  maxiter++;
  //cout<<"approx - value"<<approx - value<<endl;
  } while( approx - value > eps * epsrel &&
          maxiter <= 30 ); // convergence test, capped at 30 iterations
 //FIXME: loops with garr199904, launched by BenBound, at flow 78
 // cout<<"approx || value : "<<approx<<"||"<<value<<endl;
 //cout<<"niter = "<<maxiter<<endl;
 if( maxiter >= 30 ) {
  std::cout << "watch out, reopt has gone into a loop" << std::endl;
  return( 1 ); // did not converge: fall back to a full Inizial()
  }
 // cout<<"reopt ends with value = "<<value<<endl;
 //cout<<"public cuts:"<<pCut.m<<"||"<<mCut.m<<endl;
 return( 0 );
 }

/*--------------------------------------------------------------------------*/

// initializes the line search: builds the reduced graph, solves the
// Shortest Path Tree subproblem at lambda = 0 and, depending on the sign
// of the resulting delay slack, either declares that lambda = 0 is
// already optimal or searches (by doubling lambda) for a first
// negative-slope cut; sets lagstat accordingly. See Inizial() in
// DCRLagrangianSolver.h
void DCRLagrangianSolver::Inizial( void )
{
 int i , j;
 std::vector< int > path;
 // vector<double> tempRsol;
 double beta_0 = Flow.burst / rmin - Flow.deadline;
 double alpha = 0;     //initialized
 double beta = beta_0; //to the constant term.

 hasPPair = hasMPair = false;
 branchP.clear();
 branchM.clear();

 lambda = 0; // the first trial of the two-cut search is always at
             // lambda = 0, made explicit here (rather than relying on the
             // caller to have left it there) since it is recorded as
             // pLambda below

 //cout<<"beta = "<<beta<<endl;
 setReducedGraph(); //work on the reduced graph.

 setSPTcosts();

 //cout<<"cardRedGraph="<<cardRedGraph<<endl;
 //cout<<Flow.sourcenode<<Flow.sinknode<<endl;

 spt.LoadProblem( numNodes , cardRedGraph , Linksp , Flow.sourcenode ,
                  Flow.sinknode );
 if(!solveSPT()) return;

 spstat = spt.getStatus();
 //cout<<"spstat is "<<spstat<<endl;
 if(
  spstat ==
  0 ) //the reduced graph has no negative-cost cycle and is not disconnected.
 {
  getLimitVal();

  nhops = spt.getNHops();
  path.resize( nhops );
  path = spt.getPath(); //path holds the arc indices of the optimal SP tour

  // cout<<"path in the lagrangian and respective rstar: ";

  for( i = 0 ; i < nhops ; i++ ) //compute the values of beta and alpha.
  {
   beta += MTU / Linksp[ path[ i ] ].rstar +
           MTU / RedGraLinks[ path[ i ] ].speed +
           RedGraLinks[ path[ i ] ].delay +
           Nodes[ RedGraLinks[ path[ i ] ].startnode ].delay;
   alpha += RedGraLinks[ path[ i ] ].cost * Linksp[ path[ i ] ].rstar +
            RedGraLinks[ path[ i ] ].fixed;
   // cout<<"barl in lagr for arc "<<i<<" is "<<MTU /
   // RedGraLinks[path[i]].speed + RedGraLinks[path[i]].delay +
   // Nodes[RedGraLinks[path[i]].startnode].delay<<endl;
   // cout<<"and its rstar is "<<Linksp[path[i]].rstar<<endl;
   }
  // cout<<endl;
  //cout<<"alpha= "<<alpha<<endl;
  //cout<<"beta = "<<beta<<endl;

  UpdCut( alpha , beta , lambda ); //update the first optimal cut.
  capturePair( beta >= 0 );

  /////check whether 0 is already the optimal lambda
  if( beta <= 0 ) {
   DCRLagrangianSolver::Cut_Val cut;
   //cout<<"negative slope"<<endl;
   lagstat = OK;
   InterVal = alpha;
   ObjVal = alpha;
   lambda = 0;
   optBeta = beta;

   HeurVal =
    alpha; // save the objective function value at this beta<=0 solution

   cut.RSol.resize( nhops );
   path.resize( nhops );
   OptPath.resize( nhops );

   path = spt.getPath();


   RSol.resize( nhops );
   RSolCosts.resize( nhops );

   /*
          ////SAVE THE DATA FOR THE CHECK AGAINST CPLEX
          solneg.resize(nhops);
          checkSolNeg.resize(nhops);

          for(i = 0; i < nhops; i++)
           {
            solneg[i] = Linksp[path[i]].rstar;
            checkSolNeg[i] = RedGraPos[path[i]];
           }

          betaneg = beta;
          nonposflag = 1;
          //end of saving
    */

   for( i = 0 ; i < nhops ;
        i++ ) //save the (r_ij, f_ij) pairs of the optimal solution
   {
    RSol[ i ] = Linksp[ path[ i ] ].rstar;
    cut.RSol[ i ] = Linksp[ path[ i ] ].rstar;
    RSolCosts[ i ] = Linksp[ path[ i ] ].cost;
    OptPath[ i ] = path[ i ];
         }

   for( i = 0 ; i < numLinks ; i++ )
    RSOLS[ i ] = 0.0;

   // path[ j ] is a reduced-graph index: translate it back to the
   // original arc index via RedGraPos[] before comparing against i,
   // exactly as in the analogous loop at the end of Solve()
   for( int i = 0 ; i < numLinks ; i++ )
    for( int j = 0 ; j < nhops ; j++ )
     if( i == RedGraPos[ path[ j ] ] )
      RSOLS[ i ] = RSol[ j ];

   // this beta <= 0 solution is delay-feasible by construction, and it is
   // exactly the one HeurVal above was just set from: HeurRSOLS must be
   // kept in lockstep with it, the same as RSOLS is with the (possibly
   // different, not necessarily feasible) value returned by getRSOLS()
   HeurRSOLS = RSOLS;

   cut.RSolsize = nhops;
   cut.c.m = beta;
   cut.c.q = alpha;

   cut.rmin = rmin;

   if( Cuts.size() < maxCutSize )
    Cuts.push_back( cut ); //save the negative-slope cut.

   SPLabels.resize( numNodes );
   std::vector< double > labels;

   labels = spt.getLabel(); //save the potentials.

   for( i = 0 ; i < numNodes ; i++ )
    SPLabels[ i ] = labels[ i ];

   solvedflag = 1;
   }
  else //////search for a negative-slope cut, since beta > 0 at lambda = 0
  {
   //cout<<"searching for the cut with negative slope"<<endl;
   lambda = 1;

   // the multiplier suggested by the critical pairs of the points solved
   // earlier, if asked to (it is only the first trial of the search)
   if( warmOn ) {
    ++warmTried;
    const double hint = warmHint();
    if( hint > 0 ) {
     lambda = hint;
     ++warmUsed;
     }
    }

   // repeatedly double lambda and re-solve SP, until either a
   // delay-feasible (beta <= 0) path is found, the running
   // Lagrangian value exceeds the trivial upper bound LimitVal
   // (declaring infeasibility), or SP itself fails
   while( beta > 0 && ObjVal <= LimitVal && spstat == 0 ) {
    checkDeadline();
    alpha = 0; //initialized at every iteration
    beta = beta_0;

    setSPTcosts();
    spt.updCosts( Linksp );
    if(!solveSPT()) return;
    spstat = spt.getStatus();
    nhops = spt.getNHops();

    path.resize( nhops );
    path = spt.getPath(); //path holds the arc indices of the optimal SP tour
    //cout<<path[0]<<path[1]<<endl;
    for( i = 0 ; i < nhops ; i++ ) //compute the values of beta and alpha.
    {
     beta += MTU / Linksp[ path[ i ] ].rstar +
             MTU / RedGraLinks[ path[ i ] ].speed +
             RedGraLinks[ path[ i ] ].delay +
             Nodes[ RedGraLinks[ path[ i ] ].startnode ].delay;
     alpha += RedGraLinks[ path[ i ] ].cost * Linksp[ path[ i ] ].rstar +
            RedGraLinks[ path[ i ] ].fixed;
     }

    //cout<<"beta = "<<beta<<endl;
    //cout<<"ObjVal ="<<ObjVal<<endl;

    // a delay-feasible path found on the way is a primal solution as well
    // (only with the warm start, so that without it nothing changes)
    if( warmOn && ( spstat == 0 ) && ( beta < -1e-20 ) )
     keepFeasible( path , nhops , alpha , beta );

    ObjVal = alpha + lambda * beta;
    lambda = 2 * lambda; //other growth sequences could be chosen as well
    } // while searching for a negative beta

   DCRLagrangianSolver::Cut_Val cut;
   //tempRsol.resize(nhops);
   cut.RSol.resize( nhops );

   for( i = 0 ; i < nhops ; i++ ) {
    //tempRsol[i] = Linksp[path[i]].rstar;
    cut.RSol[ i ] = Linksp[ path[ i ] ].rstar;
    }

   /*/
          ////SAVE THE DATA FOR THE CHECK AGAINST CPLEX
          solneg.resize(nhops);
          checkSolNeg.resize(nhops);

          for(i = 0; i < nhops; i++)
           {
            solneg[i] = Linksp[path[i]].rstar;
            checkSolNeg[i] = RedGraPos[path[i]];
           }

          betaneg = beta;
          nonposflag = 1;
          //end of the saving
    */

   cut.c.m = beta;
   cut.c.q = alpha;

   /*for(i = 0; i < nhops; i++)
           cut.RSol[i] = tempRsol[i];*/

   cut.RSolsize = nhops;
   cut.rmin = rmin;

   if( Cuts.size() < maxCutSize )
    Cuts.push_back( cut ); //save the negative-slope cut.

   // lambda has already been doubled (line above) past the value that
   // actually produced this (alpha, beta): halve it back to record the
   // multiplier that was really used
   UpdCut( alpha , beta , lambda / 2 ); //update the second optimal cut.
   capturePair( beta >= 0 );
   //cout<<"LimitVal="<<LimitVal<<endl;
   //cout<<"ObjVal="<<ObjVal<<endl;

   if( ObjVal > LimitVal ) {
    lagstat = Infeasible;
    } // then the Lagrangian relaxation is empty. ?? but if we
     //started with a cut, there should be at least one point;
     //this may signal an increasing function
   else
    lagstat = OK;
   }
  //cout<<"beta = "<<beta<<endl;
  } // if SP succeeded
 else
  lagstat = Infeasible;
 path.clear();
 }


/*--------------------------------------------------------------------------*/

/// /FIXME: it would be better to do this with a single scan, but it is only
/// done once
// (re)builds the reduced graph, keeping only the arcs whose (working)
// capacity is >= rmin: see setReducedGraph() in DCRLagrangianSolver.h
void DCRLagrangianSolver::setReducedGraph()
{
 int i , j = 0 , h = 0;
 cardRedGraph = 0; //for the subsequent calls

 for( i = 0 ; i < numLinks ; i++ ) {
  if( rmin <=
      ModCaps[ i ] ) //these are the ones we will work on (r_min <= c_ij)
   cardRedGraph++;
  }

 //FIXME: do I really need RedGraLinks, now that I save its positions?
 Linksp.resize( cardRedGraph );
 RedGraLinks.resize( cardRedGraph );
 RedGraPos.resize( cardRedGraph );
 //ComplGraph.resize(numLinks - cardRedGraph);

 for( i = 0 ; i < numLinks ; i++ ) {
  if( rmin <=
      ModCaps[ i ] ) //otherwise SP must not consider them (i.e. x_ij = 0).
  {
   RedGraLinks[ j ].startnode = Links[ i ].startnode;
   RedGraLinks[ j ].endnode = Links[ i ].endnode;
   RedGraLinks[ j ].capacity = Links[ i ].capacity;
   RedGraLinks[ j ].speed = Links[ i ].speed;
   RedGraLinks[ j ].delay = Links[ i ].delay;
   RedGraLinks[ j ].cost = Links[ i ].cost;
   RedGraLinks[ j ].fixed = Links[ i ].fixed;
   Linksp[ j ].startnode = Links[ i ].startnode;
   Linksp[ j ].endnode = Links[ i ].endnode;
   RedGraPos[ j ] = i;
   j++;
   }
  /* else
       {
         ComplGraph[h] = i;
         h++;
      }*/
  }
 sp_cutoff_routes.clear();
 if(reopt_enabled) {
  std::vector<int> local(numLinks,-1);
  for(int a=0;a<cardRedGraph;++a)local[RedGraPos[a]]=a;
  for(const auto & p:warmPts) for(const auto * w:{&p.p,&p.m}) {
   int vertex=Flow.sourcenode;std::vector<int> path;
   for(int a:w->arcs) {
    if(a<0 || a>=numLinks || local[a]<0 || Links[a].startnode!=vertex) {path.clear();break;}
    path.push_back(local[a]);vertex=Links[a].endnode;
   }
   // Rates distinguish lambda cuts, but not shortest-path cutoffs. Map
   // and deduplicate the route ONCE per reduced graph, outside the often
   // very long multiplier search used by feasibility initialization.
   if(!path.empty() && vertex==Flow.sinknode &&
      std::find(sp_cutoff_routes.begin(),sp_cutoff_routes.end(),path)==sp_cutoff_routes.end())
    sp_cutoff_routes.push_back(std::move(path));
  }
 }
 }

/*--------------------------------------------------------------------------*/
// for the current lambda, computes the locally optimal rate r* and the
// corresponding Lagrangian cost of every arc of the reduced graph: see
// setSPTcosts() in DCRLagrangianSolver.h

void DCRLagrangianSolver::setSPTcosts()
{
 int i;
 double sqr;

 for( i = 0 ; i < cardRedGraph ; i++ ) {
  ///choice of the costs according to the various cases, see paragraph 2.
  //cout<<"set STPcost"<<endl;
  if( RedGraLinks[ i ].cost <= 0 ) {
   // non-positive-cost arc: the Lagrangian cost is non-increasing in r,
   // so the minimum over [rmin, capacity] is at r* = capacity (for a
   // zero cost and lambda = 0, sqrt( lambda * MTU / cost ) is a NaN)
   Linksp[ i ].rstar = RedGraLinks[ i ].capacity;
   Linksp[ i ].cost = getCost( RedGraLinks[ i ].capacity , i );
   }
  else {
   // non-negative-cost arc: the unconstrained minimizer of
   // cost*r + lambda*MTU/r is sqrt(lambda*MTU/cost); clip it to
   // the feasible range [rmin, capacity]
   sqr = sqrt( lambda * MTU / RedGraLinks[ i ].cost );

   if( sqr < rmin ) {
    Linksp[ i ].rstar = rmin;
    Linksp[ i ].cost = getCost( rmin , i );
    }
   else {
    if( RedGraLinks[ i ].capacity < sqr ) {
     Linksp[ i ].rstar = RedGraLinks[ i ].capacity;
     Linksp[ i ].cost = getCost( RedGraLinks[ i ].capacity , i );
     }
    else { //cout<<"I choose"<<sqr<<endl;
     Linksp[ i ].rstar = sqr;
     Linksp[ i ].cost = getCost( sqr , i );
     } //case rmin < sqr < c_ij
    }
   } //end of the case split on the sign of the cost.
  // the fixed cost of using the arc, whatever its rate, simply adds to its
  // Lagrangian cost (and does not change the optimal rate)
  Linksp[ i ].cost += RedGraLinks[ i ].fixed;
  } //for all reduced graph arcs
 }

/*--------------------------------------------------------------------------*/
// releases all dynamically allocated memory and resets the solution data:
// see clean_up() in DCRLagrangianSolver.h

void DCRLagrangianSolver::clean_up()
{
 int i;
 labels_pending=false;
 sp_cutoff_routes.clear();

 if( Links != 0 ) {
  delete[] Links;
  Links = 0;
  }
 if( Nodes != 0 ) {
  delete[] Nodes;
  Nodes = 0;
  }
 //if(timer != 0) {delete [] timer; timer = 0;}
 ModCaps.clear();
 SPLabels.clear();
 RedGraLinks.clear();
 RedGraPos.clear();
 RSol.clear();
 RSolCosts.clear();
 Linksp.clear();
 solpos.clear();
 solneg.clear();
 checkSolPos.clear();
 checkSolNeg.clear();
 OptPath.clear();
 RSOLS.clear();
 HeurRSOLS.clear();

 for( i = 0 ; i < Cuts.size() ; i++ ) {
  Cuts[ i ].RSol.clear();
  }

 Cuts.clear();
 }

/*--------------------------------------------------------------------------*/
/*----------------------------------MODIFIERS-------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ WARM START --------------------------------*/
/*--------------------------------------------------------------------------*/
// see setWarmStart() in DCRLagrangianSolver.h

void DCRLagrangianSolver::capturePair( bool positive )
{
 if( ! warmOn && ! collectBranchPaths && !reopt_enabled )
  return;

 // the last shortest path solve is the one the cut being stored comes from
 const std::vector< int > path = spt.getPath();
 WarmPair w;
 w.arcs.reserve( path.size() );
 w.rates.reserve( path.size() );
 for( int k : path ) {
  w.arcs.push_back( RedGraPos[ k ] );
  w.rates.push_back( Linksp[ k ].rstar );
  }

 if( collectBranchPaths ) {
  ( positive ? branchP : branchM ) = w.arcs;
  ( positive ? branchRatesP : branchRatesM ) = w.rates;
  }

 if( ! warmOn && !reopt_enabled )
  return;

 if( positive ) {
  pPair = std::move( w );
  hasPPair = true;
  }
 else {
  mPair = std::move( w );
  hasMPair = true;
  }
 }

/*--------------------------------------------------------------------------*/

bool DCRLagrangianSolver::getBranchPaths( std::vector< int > & plus ,
                                         std::vector< int > & minus ) const
{
 if( ! collectBranchPaths || ( lagstat != OK ) )
  return( false );
 if( lambda == 0 ) {
  // beta == 0 is stored on the nonnegative-slope side.
  plus = minus = branchM.empty() ? branchP : branchM;
  return( ! plus.empty() );
  }
 if( branchP.empty() || branchM.empty() )
  return( false );
 plus = branchM;
 minus = branchP;
 return( true );
}

void DCRLagrangianSolver::getBranchRates( std::vector< double > & plus ,
                                         std::vector< double > & minus ) const
{
 if( lambda == 0 )
  plus = minus = branchM.empty() ? branchRatesP : branchRatesM;
 else {
  plus = branchRatesM;
  minus = branchRatesP;
  }
}

/*--------------------------------------------------------------------------*/

bool DCRLagrangianSolver::evalPair( const WarmPair & w , double & alpha ,
                                    double & beta ) const
{
 alpha = 0;
 beta = Flow.burst / rmin - Flow.deadline;
 if(w.arcs.size()!=w.rates.size() || w.arcs.empty()) return false;
 std::vector<bool> seen(numNodes,false);int vertex=Flow.sourcenode;
 for( std::size_t k = 0 ; k < w.arcs.size() ; ++k ) {
  const int a = w.arcs[ k ];
  if( ( a < 0 ) || ( a >= numLinks ) )
   return( false );
  const double r = w.rates[k];
  if(!(r>0) || r<rmin || r>ModCaps[a] || Links[a].startnode!=vertex ||
     vertex<0 || vertex>=numNodes || seen[vertex])
   return( false );
  seen[vertex]=true;vertex=Links[a].endnode;
  alpha += Links[ a ].cost * r + Links[ a ].fixed;
  beta += MTU / r + MTU / Links[ a ].speed + Links[ a ].delay +
          Nodes[ Links[ a ].startnode ].delay;
  }
 return( vertex==Flow.sinknode && std::isfinite( alpha ) && std::isfinite( beta ) );
 }

/*--------------------------------------------------------------------------*/

double DCRLagrangianSolver::warmHint( void ) const
{
 if( warmPts.empty() )
  return( -1 );

 const WarmPoint * w = &warmPts[ 0 ];
 for( const auto & p : warmPts )
  if( std::abs( p.z - rmin ) < std::abs( w->z - rmin ) )
   w = &p;

 double hint = -1;
 double aP , bP , aM , bM;
 if( w->hasP && w->hasM && evalPair( w->p , aP , bP ) &&
     evalPair( w->m , aM , bM ) && ( bP - bM > 1e-20 ) ) {
  const double l = ( aM - aP ) / ( bP - bM );   // intersection of the lines
  if( std::isfinite( l ) && ( l > 0 ) )
   hint = l;
  }
 if( ( hint <= 0 ) && ( w->lambda > 0 ) )
  hint = w->lambda;
 return( hint );
 }

/*--------------------------------------------------------------------------*/

void DCRLagrangianSolver::recordWarm( void )
{
 if( lagstat != OK )
  return;

 WarmPoint w;
 w.z = rmin;
 w.lambda = lambda;
 if(reopt_enabled) {
  w.tree=spt.getState(true);
  // Keep the bounded path/rate pool, but only the LAST oracle's trees.
  // Ancestor snapshots retain their own immutable tree through shared_ptr.
  for(auto & old:warmPts) old.tree.reset();
 }
 w.hasP = hasPPair;
 w.hasM = hasMPair;
 if( hasPPair )
  w.p = pPair;
 if( hasMPair )
  w.m = mPair;

 for( auto & p : warmPts )
  if( (!reopt_enabled || !p.intermediate) && std::abs( p.z - rmin ) < 1e-9 ) {
   p = std::move( w );
   return;
   }
 if( warmPts.size() >= maxWarmPts ) {
  auto oldest=std::find_if(warmPts.begin(),warmPts.end(),[](const auto & p){return p.intermediate;});
  warmPts.erase(oldest==warmPts.end()?warmPts.begin():oldest);
 }
 warmPts.push_back( std::move( w ) );
 }

/*--------------------------------------------------------------------------*/

void DCRLagrangianSolver::keepFeasible( const std::vector< int > & path ,
                                        int nhops , double alpha ,
                                        double beta )
{
 double t_alpha = alpha , t_beta = beta;
 std::vector< double > t_rstar( nhops );
 for( int hi = 0 ; hi < nhops ; hi++ )
  t_rstar[ hi ] = Linksp[ path[ hi ] ].rstar;
 tightenPath( path , nhops , t_alpha , t_beta , t_rstar );

 if( t_alpha <= HeurVal ) {
  HeurVal = t_alpha;
  HeurRSOLS.assign( numLinks , 0.0 );
  for( int hi = 0 ; hi < nhops ; hi++ )
   HeurRSOLS[ RedGraPos[ path[ hi ] ] ] = t_rstar[ hi ];
  }
 }

/*--------------------------------------------------------------------------*/

void DCRLagrangianSolver::checkWarmKey( void )
{
 std::vector< double > key = {
  double( numNodes ) , double( numLinks ) , double( Flow.sourcenode ) ,
  double( Flow.sinknode ) , Flow.burst , Flow.rate , Flow.deadline };
 if(reopt_enabled) {
  key={double(numNodes),double(numLinks),double(Flow.sourcenode),double(Flow.sinknode),MTU};
  for(int a=0;a<numLinks;++a) {key.push_back(Links[a].startnode);key.push_back(Links[a].endnode);}
 }
 if( key != warmKey ) {
  warmPts.clear();
  warmKey = key;
  }
 }

/*--------------------------------------------------------------------------*/


// updates pCut or mCut, depending on the sign of the slope, with the new
// (alpha, beta) cut: see UpdCut() in DCRLagrangianSolver.h

void DCRLagrangianSolver::UpdCut( double alpha , double beta ,
                                  double at_lambda )
{
 if( beta >= 0 ) {
  pCut.m = beta;
  pCut.q = alpha;
  pLambda = at_lambda;
  }

 else {
  mCut.m = beta;
  mCut.q = alpha;
  mLambda = at_lambda;
  }
 }
/*<updates one of the two optimal cuts defining the current solution,
 * depending on its slope*/

/*--------------------------------------------------------------------------*/
// squeezes the delay slack out of a verified delay-feasible path: see
// tightenPath() in DCRLagrangianSolver.h

void DCRLagrangianSolver::tightenPath( const std::vector< int > & path ,
                                       int nhops , double & alpha ,
                                       double & beta ,
                                       std::vector< double > & rstar )
{
 // evaluates this (fixed) path's (alpha, beta) and per-arc rate at
 // multiplier mu, via the exact same per-arc closed form setSPTcosts()
 // uses, without touching the shared Linksp[] array (the caller's own
 // line search may still need it).
 //
 // The burst term FlowBursts / r_min is computed from the *actual*
 // smallest r_ij this evaluation attains on the path, exactly as
 // SingleFlowDCRBlock::delay_feasible() computes it from min_rate( X , R )
 // -- not from the member rmin, which is merely the lower bound every
 // r_ij must respect (BenBound's current outer candidate for r_min), not
 // necessarily its achieved value. The two coincide only when some arc's
 // rate is clamped down to rmin; whenever every arc's own optimum sqrt(
 // mu * MTU / cost ) already exceeds rmin, min_i( r_ij ) is strictly
 // larger, and using rmin in its place overstates the burst delay,
 // forcing mu (and hence cost) needlessly higher to compensate for a
 // term that was never actually that large
 auto evalAt = [&]( double mu , double & a , double & b ,
                    std::vector< double > & rs ) {
  a = 0;
  double delay_no_burst = 0;
  double min_r = Inf< double >();
  rs.resize( nhops );
  for( int k = 0 ; k < nhops ; ++k ) {
   const int idx = path[ k ];
   const auto & lk = RedGraLinks[ idx ];
   double r;
   if( lk.cost <= 0 )
    r = lk.capacity;
   else {
    const double sqr = sqrt( mu * MTU / lk.cost );
    if( sqr < rmin )
     r = rmin;
    else if( lk.capacity < sqr )
     r = lk.capacity;
    else
     r = sqr;
    }
   rs[ k ] = r;
   a += lk.cost * r + lk.fixed;
   delay_no_burst += MTU / r + MTU / lk.speed + lk.delay +
                     Nodes[ lk.startnode ].delay;
   if( r < min_r )
    min_r = r;
   }
  b = delay_no_burst + Flow.burst / min_r - Flow.deadline;
  };

 // beta( mu ) is monotonically non-increasing in mu (a larger multiplier
 // only ever raises -- or, at an arc's own capacity ceiling, holds -- a
 // rate, so delay can only fall): bisect [ 0 , lambda ] for the smallest
 // mu at which this path is still delay-feasible. lambda (the caller's
 // own current multiplier) is feasible by hypothesis (beta < 0 there);
 // mu = 0 need not be -- e.g. if rmin alone (every arc's cheapest
 // possible rate) already overshoots the deadline, the crossing point
 // simply lies somewhere inside (0, lambda) rather than being 0 itself,
 // and the loop below narrows in on it regardless of which end started
 // out feasible
 double lo = 0 , hi = lambda;
 double a = alpha , b = beta; // seed with the caller's own (feasible)
 std::vector< double > rs = rstar; // point, as the fallback if it is
                                   // never improved upon

 for( int it = 0 ;
      it < 60 && ( hi - lo ) > 1e-9 * std::max( 1.0 , hi ) ; ++it ) {
  const double mid = ( lo + hi ) / 2;
  double am , bm;
  std::vector< double > rsm;
  evalAt( mid , am , bm , rsm );

  if( bm <= 0 ) {
   hi = mid;
   a = am;
   b = bm;
   rs = rsm;
   }
  else
   lo = mid;
  }

 if( a < alpha ) {
  alpha = a;
  beta = b;
  rstar = rs;
  }
 }


// A negative cycle in a path relaxation does not prove infeasibility of the
// original binary-flow problem. Refuse to create cuts from an absent path.
bool DCRLagrangianSolver::solveSPT()
{
 if(reopt_enabled) {
  spt.setArcIds(RedGraPos);
  const auto point=nearest_restart();
  spt.setWarmState(point?point->tree:nullptr);
  std::vector<int> cutoff;
  double upper=Inf<double>();
  for(const auto & path:sp_cutoff_routes) {
   double value=0;for(int a:path)value+=Linksp[a].cost;
   if(value<upper) {upper=value;cutoff=path;}
  }
  spt.setCutoffPath(cutoff);
 }
 // Invalidate the previous result before a possibly interrupted solve.
 const int was_solved = solvedflag, was_initialized = inizialflag;
 lagstat = Error;
 solvedflag = inizialflag = 0;
 const auto stats_before=spt.getReoptStats();
 spt.Solve();
 if(reopt_enabled) {
  const auto & after=spt.getReoptStats();++restart_stats.spt;
  restart_stats.forward_repairs+=after.forward_repairs-stats_before.forward_repairs;
  restart_stats.backward_repairs+=after.backward_repairs-stats_before.backward_repairs;
  restart_stats.cutoffs+=after.cutoffs-stats_before.cutoffs;
 }
 spstat = spt.getStatus();
 if(spstat == SPT::OK) {
  lagstat = OK;
  solvedflag = was_solved; inizialflag = was_initialized;
  return true;
 }
 solvedflag = inizialflag = 0;
 lagstat = spstat == SPT::Infeasible ? Infeasible : Error;
 if(spstat != SPT::Infeasible) {
  ObjVal = -Inf<double>();
  HeurVal = Inf<double>();
  RSOLS.clear(); HeurRSOLS.clear();

 }
 return false;
}

/*--------------------------------------------------------------------------*/
/*-------------------- End File DCRLagrangianSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
