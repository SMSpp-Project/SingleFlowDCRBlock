/*--------------------------------------------------------------------------*/
/*-------------------- File SFDCRBRelaxationSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the *concrete* class SFDCRBRelaxationSolver, which
 * implements the RelaxationSolver concept [see ChangeSolver.h] for a
 * SingleFlowDCRBlock, by means of the "Benders with nested Lagrange" scheme
 * of SingleFlowDCRBendersSolver, so that it can solve the nodes of an
 * enumeration tree (as in BranchAndXSolver) branching on the arcs.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Filippo Magi \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Filippo Magi
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __SFDCRBRelaxationSolver
 #define __SFDCRBRelaxationSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "SingleFlowDCRBendersSolver.h"

#include "ChangeSolver.h"

#include <atomic>
#include <memory>

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------------- CLASSES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*-------------------- CLASS SFDCRBRelaxationSolver ------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// RelaxationSolver for one simple source-to-sink path, branching by arc deletion.
/** Every branch closes a different outgoing arc of the same vertex in each
 * child. The children cover all simple paths even on cyclic graphs. No tree
 * change can require x_a=1. Closures are local to the Solver, not the Block.
 *
 * Capacity exclusions and binary flow-balance implications are node-local
 * deductions. Implied ones are observations, never additional constraints in
 * the shortest-path oracle. Model changes and undo recompute implications.
 * Incumbents must be single simple paths; disconnected circulations and self
 * loops are not admissible routings, even when their fixed costs are negative.
 *
 * Children inherit independently certified interval bounds and compatible
 * verified primal paths. Parent certificates are restored on matching undo.
 * Model notifications invalidate the saved traversal state. Multiplier warm
 * hints remain suspended during compute(), with the configured option restored.
 *
 * The master pair is tried first. If it remains unavailable after refinement
 * and the configured cut budget, ordinary graph searches supply two paths and
 * the same closing-arc disjunction. A unique simple path is solved directly by
 * the certified convex rate solver. No coincidence of local paths alone closes
 * a global gap. A genuinely unresolved numerical gap is returned as such.
 */

class SFDCRBRelaxationSolver : public SingleFlowDCRBendersSolver ,
                               public RelaxationSolver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

public:

/*--------------------------------------------------------------------------*/
/*--------------------- PUBLIC METHODS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 *  @{ */

/*--------------------------------------------------------------------------*/
 /// constructor: no arc is closed

 SFDCRBRelaxationSolver( void ) : SingleFlowDCRBendersSolver() {
  collect_branch_paths( true );
  }

/*--------------------------------------------------------------------------*/
 /// destructor: does nothing

 ~SFDCRBRelaxationSolver() override = default;

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// set the (pointer to the) Block that the Solver has to solve
 /** As SingleFlowDCRBendersSolver::set_Block(); besides, all the arcs are
  * open for the Solver [see apply()]. */

 void set_Block( Block * block ) override;

 /*--------------------------------------------------------------------------*/

 using SingleFlowDCRBendersSolver::set_par;  // keep the other set_par()

 /// Branching-refinement budgets are shared by all adaptive rounds of one
 /// compute(); zero intRefineSplits disables
 /// splitting. intRefineStall=16 stops after consecutive nonimproving splits
 /// (zero disables this test). Deprecated intRoutingFallback accepts only 0.
 /// dblRefineTime=1 bounds their combined refinement time; zero is unlimited.
 /// Preliminary cutoff screening retains its separate small tranche.
 /// intInheritBounds=1 retains certified interval bounds and verified primal
 /// solutions down restrictions and restores the parent on a matching undo.
 /// Model changes invalidate all saved certificates. Zero reproduces
 /// fresh-node refinement.
 /// intInitialCuts [0] starts the master with this many new cuts; intMaxCuts
 /// is its ceiling. Zero means unlimited for BOTH parameters. The initial
 /// budget is clamped to the ceiling and doubles if the node is open and
 /// no legal distinct-path branching pair was found. At the user ceiling,
 /// a topological pair can supply the same closing-arc disjunction.
 /// Resumption keeps cuts
 /// and counts them cumulatively. Both children always fix an arc to zero.
 /// intNodeReopt [1] uses one persistent certified master, validated multiplier
 /// restart, parent state/valid fathoming flags and exact fixed-cost SPT repair.
 enum { intRefineSplits = SingleFlowDCRBendersSolver::intMaxCuts + 1,
        intRefineStall, intRoutingFallback, intInheritBounds, intInitialCuts,
        /// intReoptStrategy: 0 legacy outer search, 1 original unified master,
        /// 2 adaptive unified master (default). intNodeReopt=0 disables acceleration.
        /// intSPTSearch [1]: 0 previous A*, 1 bidirectional, within strategy 2.
        /// intDualConfirmations [0]: bounded extra midpoint trials, zero disables.
        intNodeReopt, intReoptStrategy, intSPTSearch, intDualConfirmations,
        intLastRABaX };
 enum { dblRefineTime = Solver::dblLastAlgPar, dblLastRABaX };
 void set_par( idx_type par , int value ) override;
 idx_type get_num_int_par() const override { return intLastRABaX; }
 int get_int_par( idx_type par ) const override;
 int get_dflt_int_par( idx_type par ) const override;
 idx_type int_par_str2idx( const std::string & name ) const override;
 const std::string & int_par_idx2str( idx_type par ) const override;
 idx_type get_num_dbl_par() const override { return dblLastRABaX; }
 double get_dflt_dbl_par( idx_type par ) const override {
  return par == dblRefineTime ? 1.0 :
   SingleFlowDCRBendersSolver::get_dflt_dbl_par( par );
 }
 idx_type dbl_par_str2idx( const std::string & name ) const override {
  return name == "dblRefineTime" ? dblRefineTime :
   SingleFlowDCRBendersSolver::dbl_par_str2idx( name );
 }
 const std::string & dbl_par_idx2str( idx_type par ) const override {
  static const std::string name = "dblRefineTime";
  return par == dblRefineTime ? name :
   SingleFlowDCRBendersSolver::dbl_par_idx2str( par );
 }

 /// set the double parameters of the Solver
 /** dblRelAcc [1e-6] controls closure of the relative gap in compute().
  * dblUpCutOff is the global incumbent supplied by the driver: a lower
  * bound reaching it
  * stops computation with kCutOff, without preparing a branching pair.
  * dblMaxTime [+Inf] limits wall-clock seconds per compute(), including
  * Benders, Lagrangian/shortest-path oracles and bound refinement. Zero
  * stops immediately; expiration returns kStopTime with conservative bounds.
  * dblAbsAcc is stored; the other parameters are passed to the base. */

 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 /// Invalidate verified solution data when model data change.
 void add_Modification( sp_Mod & mod ) override;

 /// Cost of the current verified candidate, reusing the per-node selection.
 OFValue get_var_value() override;


/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Solving the relaxation of the current node
 *  @{ */

 /// solve the relaxation of the current node
 /** Loads the instance with the arcs closed by the Solver, then runs the
  * "Benders with nested Lagrange" scheme of SingleFlowDCRBendersSolver [see
  * SingleFlowDCRBendersSolver::compute()] on it. Returns kInfeasible if the
  * sink cannot be reached from the source on the open arcs, or if the
  * scheme finds the node infeasible. Children with a finite incumbent
  * first try an independent bound and may skip BenBound. A compatible parent
  * primal can avoid BenBound only when its global gap is certified closed.
  * Returns kError
  * if the Block has no source or
  * no sink or if the scheme ends in error, kCutOff if the lower bound
  * reaches a finite dblUpCutOff, and kOK otherwise. */

 int compute( bool changedvars = true ) override;

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the found solutions (if any)
 *  @{ */

 /// return a valid lower bound on the cost of the flow in the node
 /** The lower bound of SingleFlowDCRBendersSolver, or the independent
  * certificate if it is larger. The certificate is also available when
  * early screening skips BenBound. It is obtained by bisecting the domain
  * of r_min and taking the minimum of
  * the lower bounds on the resulting intervals. Numerical gap closure
  * never replaces the calculated LB with the candidate's UB.
  * +Inf if the node is infeasible, -Inf if no bound is available. */

 OFValue get_lb( void ) override;

/*--------------------------------------------------------------------------*/
 /// return a valid lower bound on the cost of the flow (as get_lb())

 OFValue get_true_lb( void ) override { return( get_lb() ); }

/*--------------------------------------------------------------------------*/
 /// return a valid upper bound on the cost of the flow (as get_ub())
 /** The cost of the feasible routing found [see
  * SingleFlowDCRBendersSolver::get_ub()], +Inf if there is none. */

 OFValue get_true_ub( void ) override { return( get_ub() ); }

/*--------------------------------------------------------------------------*/
 /// tells whether a feasible routing of the true problem is available
 /** The routing found by the relaxation is a solution of the true problem
  * whenever it is there at all [see
  * SingleFlowDCRBendersSolver::has_var_solution()], since the arcs closed
  * by the Solver are open in the Block. */

 bool has_true_var_solution( void ) override {
  return( has_var_solution() );
  }

/*--------------------------------------------------------------------------*/
 /// write the feasible routing in the Variable of the Block

 void get_true_var_solution( Configuration * solc = nullptr ) override {
  get_var_solution( solc );
  }

/*--------------------------------------------------------------------------*/
 /// physically construct the Solution holding the feasible routing

 Solution * get_true_solution( Configuration * solc = nullptr ) override {
  return( get_Solution( solc ) );
  }

/** @} ---------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/
/** @name Changing the data of the model
 *  @{ */

 /// branch on the first arc where two paths of the relaxation split
 /** Uses the defining paths at BenBound's final master candidate. Equal
  * paths are retained as a result, and compute() closes the node only
  * when its global bound meets the verified primal cost. If no distinct
  * master pair is available, graph searches supply two simple paths and the
  * same disjunction. Both children close different outgoing arcs of one vertex;
  * this covers every simple path on cyclic as well as acyclic graphs. */

 std::vector< Change * > branch( void ) override;

/*--------------------------------------------------------------------------*/
 /// apply the Change; SingleFlowDCRBlockChange are applied to the Solver
 /** A SingleFlowDCRBlockChange, as those produced by branch(), closes or
  * opens the arc for the Solver alone, the Block being left as it is, and
  * the next compute() solves the relaxation with it; with doUndo, the
  * returned Change brings the arc back to the state it had for the Solver.
  * With intInheritBounds, restrictions inherit the current certified bounds;
  * undoing the last restriction restores its saved parent certificate.
  * Any other Change is applied to the Block. */

 Change * apply( Change * chg , bool doUndo = false ) override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

 /// true if arc i is closed by the Solver, or closed or deleted in the Block
 /** Tells SingleFlowDCRBendersSolver::load_BenBound() which arcs to keep
  * out of every routing [see SingleFlowDCRBendersSolver::arc_closed()]. */

 bool arc_closed( Index i ) override;

 /// A reload invalidates the verified candidate even outside compute().
 void load_BenBound() override;

 /// Cache the base class's feasibility checks and selected candidate cost.
 SolSource pick_solution_source( double feps = 1e-5 ) override;


/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS ----------------------------*/
/*--------------------------------------------------------------------------*/

 std::vector< bool > v_closed;  ///< the arcs closed by the Solver

 bool f_infeasible = false;     ///< the node has no path on the open arcs

 /// the certificate of the node [see get_lb()], -Inf if there is none
 OFValue f_cert = - SMSpp_di_unipi_it::Inf< OFValue >();

 double f_RelAcc = 1e-6;        ///< the parameter dblRelAcc

 double f_AbsAcc = 1e-6;        ///< the parameter dblAbsAcc

 OFValue f_UpCutOff = SMSpp_di_unipi_it::Inf< OFValue >(); ///< dblUpCutOff

 /// minimizer of the certified model on the interval giving the bound
 /** The legacy refinement path retains its interval midpoint instead. */

 double f_zstar = 0;

 double f_za = 0; ///< the left end of the r_min interval that gives the bound

 int f_refine_splits = 200; ///< maximum bisections per tranche
 int f_refine_stall = 16;   ///< consecutive nonimproving splits before branching
 double f_refine_time = 1; ///< seconds per tranche, zero means no time limit
 // Deductions for the current node only, never stored as explicit Changes.
 std::vector<bool> v_implied_closed, v_implied_used;
 void clear_implications();
 bool propagate_routing();
 bool arc_implied_used(Index a) const {
  return a<v_implied_used.size() && v_implied_used[a];
 }
 bool f_terminal = false;
 SingleFlowDCRBlock::Vec_double f_terminal_x, f_terminal_r;
 OFValue f_terminal_cost = SMSpp_di_unipi_it::Inf< OFValue >();
 void get_solution_vectors( SingleFlowDCRBlock::Vec_double & X,
                            SingleFlowDCRBlock::Vec_double & R,
                            bool heuristic = false ) override;
 bool solution_matches_node( bool heuristic );
 bool path_is_valid(const std::vector<int> & path);
 bool routing_is_path(const SingleFlowDCRBlock::Vec_double & routing);
 /// Unit path domain; the graph itself need not be acyclic.
 bool path_pair_legal();
 bool has_usable_path_pair();
 bool select_branch_pair(const BenBound::BranchPaths & sample);
 enum class RoutingFix { None, UniquePath };
 RoutingFix infer_fixed_routing(std::vector<bool> & routing);
 int solve_fixed_routing(const std::vector<bool> & routing);
 void polish_solution();

 /// distinct paths cached by compute() for branch(), empty if none found
 std::vector< int > v_branch_plus , v_branch_minus;
 std::vector<int> v_graph_plus, v_graph_minus;
 bool f_topological_pair = false;
 /// Read-only partition view for derived policies and diagnostics.
 const auto & certified_partition() const {return v_bound_intervals;}

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

private:

 int f_initial_cuts = 0;
 // One branching-refinement budget across all adaptive master rounds.
 int f_node_refine_splits = 0;
 double f_node_refine_seconds = 0;

 double f_max_time = SMSpp_di_unipi_it::Inf< double >();

 struct BoundInterval {
  double a , b , lb;
  bool stale = false; ///< inherited bound, not yet strengthened at this node
  std::shared_ptr<const DCRAffineMaster::Pool> cuts;
  double arg=0;
  bool fathomed=false;
  double fathomed_cutoff=SMSpp_di_unipi_it::Inf<double>();
  std::shared_ptr<const BenBound::BranchPaths> sample;
  std::shared_ptr<const std::vector<int>> route;
 };
 BoundInterval certify_interval(double a,double b,
                         std::shared_ptr<const DCRAffineMaster::Pool> inherited={},
                         bool add_cut=true);
 struct MasterResult { int status;const char * reason; };
 MasterResult run_certified_master(int ceiling,int & budget,int & rounds);
 /// Covering heap; every inherited bound is on the original objective scale.
 std::vector< BoundInterval > v_bound_intervals;
 struct CertificateFrame {
  Index arc;
  OFValue bound;
  bool infeasible;
  std::vector< BoundInterval > intervals;
  struct Primal {
   SingleFlowDCRBlock::Vec_double x , r;
   OFValue cost;
  };
  std::shared_ptr< const Primal > primal;
  std::shared_ptr<const DCRLagrangianSolver::RestartMemory> lagrangian,interval_oracle;
 };
 /// Local traversal stack, independent of the driver's Change ownership.
 std::vector< CertificateFrame > v_certificate_parents;
 bool f_inherit_bounds = true;
 bool f_node_reopt = true;
 // 0: legacy outer search, 1: original unified master, 2: adaptive unified master.
 int f_reopt_strategy = 2;
 int f_spt_search = 1;
 int f_dual_confirmations = 0;
 std::shared_ptr<const DCRLagrangianSolver::RestartMemory> f_saved_lagrangian,f_saved_interval;
 std::atomic< std::size_t > f_model_revision{ 0 };
 std::size_t f_certificate_model_revision = 0;
 std::size_t f_inherited_intervals = 0;
 /// Reuse oracle/vector workspace; LoadProblem resets every solution and cut.
 DCRLagrangianSolver f_interval_solver;
 std::shared_ptr< const CertificateFrame::Primal > f_saved_primal;
 struct FixedPathMemory {
  std::vector<Index> arcs;
  SingleFlowDCRBlock::Vec_double rates;
  double cost,bound;
  std::size_t revision;
 };
 std::vector<FixedPathMemory> f_path_rates;
 std::size_t f_partition_revision = std::numeric_limits<std::size_t>::max();
 bool f_bound_only = true; ///< BenBound has not been solved for this node

 /// A notification can arrive from another thread; only compute/query
 /// methods access the actual cache. Model notifications advance its key.
 std::atomic< bool > f_bound_dirty{false};
 std::atomic< std::size_t > f_solution_revision{ 0 };
 std::size_t f_cached_revision = std::numeric_limits< std::size_t >::max();
 SolSource f_solution_source = SolSource::None;
 double f_solution_feps = 0;
 OFValue f_solution_cost = 0;
 void invalidate_solution_cache() {
  f_solution_revision.fetch_add( 1 , std::memory_order_relaxed );
  }

 /// Per-compute diagnostics; wall-clock timers are enabled only with f_log.
 struct Profile {
  double probe_seconds = 0 , refine_seconds = 0;
  double propagation_seconds = 0;
  std::size_t probes = 0 , refine_calls = 0 , interval_solves = 0;
  std::size_t affine_cuts = 0;
  std::size_t rate_cache_hits=0,rate_cache_misses=0,heap_updates=0;
  std::size_t master_steps=0,reused_samples=0,retained_fathomed=0,reactivated=0;
  std::size_t refine_splits = 0;
  std::size_t interval_refreshes = 0;
  bool reused_primal = false;
  std::size_t cache_hits = 0;
  std::size_t solution_checks = 0 , solution_cache_hits = 0;
 } f_profile;
 std::size_t f_compute_id = 0; ///< local sequence; identify with solver pointer

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// Drop saved bounds after a model notification, on the solver's thread.
 void synchronize_certificates();
 /// Save/inherit a restriction, restore its undo, or invalidate a relaxation.
 void change_certificate( Index arc , bool restrict );

 /// use a distinct master pair or refine until the first pair is found
 /** Called by compute() before its final gap check. Refinement also stops
  * when a global bound closes the node, or its budget is exhausted. */

 void prepare_branch();

/*--------------------------------------------------------------------------*/

 /// lower bound on the cost of the flows whose r_min is in [ a , b ]
 /** Solves the Lagrangian relaxation in which every rate is at least a and
  * the burst term is that of b, which contains all the routings with r_min
  * in [ a , b ]; +Inf if it is empty, -Inf if nothing can be said. */

 double interval_lb( double a , double b );

/*--------------------------------------------------------------------------*/
 /// refine the lower bound of the node by bisecting the domain of r_min
 /** Bisects [ max{ rho , burst / deadline } , largest capacity ] keeping the
  * interval with the smallest lower bound, until it reaches dblUpCutOff
  * or the local upper bound within tolerance, or a distinct original-flow
  * branching pair is found. Also stops on a narrow interval or intRefineSplits
  * bisections. With cutoff_only, uses the incumbent alone and performs no
  * branching probes: BenBound has not been solved on this node yet. Uses
  * 16 bisections before BenBound, extended by at most eight when the bound
  * is improving and close to the incumbent. max_splits limits an explicit
  * pre-branch attempt; -1 uses the remaining per-node split allowance.
  * Non-cutoff calls share both split and time allowances across adaptive
  * rounds; cutoff screening retains its separate small budget.
  * A positive max_seconds also limits each nested oracle, preserving the node deadline. A
  * split replaces its parent only after both children are certified; timeout
  * retains the complete covering heap and its last valid bound for
  * the later fallback, avoiding repeated interval solves. The least
  * lower bound found goes in f_cert, and the middle point of the interval
  * that attains it in f_zstar. */

 void refine_lb( bool cutoff_only = false , int max_splits = -1 ,
                 double max_seconds = -1 );

 /*--------------------------------------------------------------------------*/

 /// true if the sink can be reached from the source on the open arcs

 bool sink_reachable( void );

/*--------------------------------------------------------------------------*/
 /// compute the certificate of the node [see get_lb()] in f_cert

 //void certify( void );

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;
 // insert SFDCRBRelaxationSolver in the factory

/*--------------------------------------------------------------------------*/

 }; // end( class( SFDCRBRelaxationSolver ) )

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* SFDCRBRelaxationSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------- End File SFDCRBRelaxationSolver.h --------------------*/
/*--------------------------------------------------------------------------*/
