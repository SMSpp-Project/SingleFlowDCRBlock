/*--------------------------------------------------------------------------*/
/*------------------- File SFDCRBRelaxationSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the SFDCRBRelaxationSolver class, the RelaxationSolver
 * of a SingleFlowDCRBlock that solves the nodes by means of
 * SingleFlowDCRBendersSolver and branches on the arcs.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "SFDCRBRelaxationSolver.h"
#include "DCRCertificate.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <queue>

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register SFDCRBRelaxationSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( SFDCRBRelaxationSolver );

/*--------------------------------------------------------------------------*/
/*--------------------------- AUXILIARY CLASSES ----------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

using ProfileClock = std::chrono::steady_clock;

double profile_seconds( ProfileClock::time_point start )
{
 return( std::chrono::duration< double >( ProfileClock::now() - start ).count() );
}

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS OF SFDCRBRelaxationSolver -----------------*/
/*--------------------------------------------------------------------------*/

void SFDCRBRelaxationSolver::set_par( idx_type par, int value )
{
 if( par >= intRefineSplits && par < intLastRABaX ) {
  if( value < 0 || (par==intSPTSearch && value>1) || (par == intReoptStrategy && value > 2) || ((par == intRoutingFallback || par == intInheritBounds || par == intNodeReopt) &&
                   value > 1) )
   throw std::invalid_argument("invalid RABaX refinement/fallback parameter");
  if( par == intRefineSplits ) f_refine_splits = value;
  if( par == intRefineStall ) f_refine_stall = value;
  if( par == intRoutingFallback && value != 0 )
   throw std::invalid_argument("intRoutingFallback=1 was removed: RaBAX branches by two arc closures only");
  if( par == intInitialCuts ) f_initial_cuts = value;
  if( par == intNodeReopt ) f_node_reopt = value != 0;
  if( par == intReoptStrategy ) f_reopt_strategy = value;
  if( par == intSPTSearch ) f_spt_search=value;
  if( par == intDualConfirmations ) f_dual_confirmations=value;
  if( par == intInheritBounds ) {
   f_inherit_bounds = value != 0;
   v_certificate_parents.clear();
   if( !f_inherit_bounds ) {
    f_saved_primal.reset();
   }
  }
 } else SingleFlowDCRBendersSolver::set_par(par,value);
}
int SFDCRBRelaxationSolver::get_int_par( idx_type par ) const {
 if( par == intRefineSplits ) return f_refine_splits;
 if( par == intRefineStall ) return f_refine_stall;
 if( par == intRoutingFallback ) return 0;
 if( par == intInheritBounds ) return f_inherit_bounds;
 if( par == intInitialCuts ) return f_initial_cuts;
 if( par == intNodeReopt ) return f_node_reopt;
 if( par == intReoptStrategy ) return f_reopt_strategy;
 if( par == intSPTSearch ) return f_spt_search;
 if( par == intDualConfirmations ) return f_dual_confirmations;
 return SingleFlowDCRBendersSolver::get_int_par(par);
}
int SFDCRBRelaxationSolver::get_dflt_int_par( idx_type par ) const {
 if( par == intRefineSplits ) return 200;
 if( par == intRefineStall ) return 16;
 if( par == intRoutingFallback ) return 0;
 if( par == intInheritBounds ) return 1;
 if( par == intInitialCuts ) return 0;
 if( par == intNodeReopt ) return 1;
 if( par == intReoptStrategy ) return 2;
 if( par == intSPTSearch ) return 1;
 if( par == intDualConfirmations ) return 0;
 return SingleFlowDCRBendersSolver::get_dflt_int_par(par);
}
Solver::idx_type SFDCRBRelaxationSolver::int_par_str2idx(const std::string & name) const {
 for( idx_type p = intRefineSplits; p < intLastRABaX; ++p )
  if( name == int_par_idx2str(p) ) return p;
 return SingleFlowDCRBendersSolver::int_par_str2idx(name);
}
const std::string & SFDCRBRelaxationSolver::int_par_idx2str(idx_type par) const {
 static const std::string names[] = {"intRefineSplits", "intRefineStall",
                                    "intRoutingFallback", "intInheritBounds",
                                    "intInitialCuts", "intNodeReopt", "intReoptStrategy", "intSPTSearch", "intDualConfirmations"};
 if( par >= intRefineSplits && par < intLastRABaX ) return names[par-intRefineSplits];
 return SingleFlowDCRBendersSolver::int_par_idx2str(par);
}

void SFDCRBRelaxationSolver::set_Block( Block * block )
{
 if( block && ( ! dynamic_cast< SingleFlowDCRBlock * >( block ) ) )
  throw( std::invalid_argument( "SFDCRBRelaxationSolver::set_Block: block "
                                "must be a SingleFlowDCRBlock" ) );

 invalidate_solution_cache();
 v_bound_intervals.clear();
 v_certificate_parents.clear();
 f_certificate_model_revision = f_model_revision.load(std::memory_order_relaxed);
 f_partition_revision = std::numeric_limits<std::size_t>::max();
 f_inherited_intervals = 0;
 f_saved_primal.reset();f_path_rates.clear();
 f_saved_lagrangian.reset();f_saved_interval.reset();
 f_instance_fresh = false;
 clear_implications();
 f_terminal = false;
 v_closed.clear();  // before the base loads the instance [see arc_closed()]
 f_infeasible = false;
 f_cert = - SMSpp_di_unipi_it::Inf< OFValue >();
 f_zstar = 0;
 f_za = 0;
 f_bound_only = true;
 v_branch_plus.clear();
 v_branch_minus.clear();
 v_graph_plus.clear();v_graph_minus.clear();f_topological_pair=false;

 SingleFlowDCRBendersSolver::set_Block( block );

 if( block ) {
  const auto n = static_cast< SingleFlowDCRBlock * >( block )->get_NArcs();
  v_closed.assign( n, false );
 }

 }  // end( SFDCRBRelaxationSolver::set_Block )

/*--------------------------------------------------------------------------*/

void SFDCRBRelaxationSolver::set_par( idx_type par , double value )
{
 if( par == dblMaxTime ) {
  if( std::isnan(value) || value < 0 )
   throw std::invalid_argument("dblMaxTime must be nonnegative");
  f_max_time = value;
 }
 else if( par == dblRefineTime ) {
  if( ! std::isfinite(value) || value < 0 )
   throw std::invalid_argument("dblRefineTime must be finite and nonnegative");
  f_refine_time = value;
 }
 else if( par == dblRelAcc || par == dblAbsAcc ) {
  if(std::isnan(value) || value<0 || (par==dblRelAcc && !std::isfinite(value)))
   throw std::invalid_argument("invalid RABaX gap tolerance");
  if(par==dblRelAcc) f_RelAcc=value;
  else f_AbsAcc=std::isinf(value) ? 0 : value;
 }
 else if( par == dblUpCutOff )
  f_UpCutOff = value;
 else
  SingleFlowDCRBendersSolver::set_par( par , value );

 }  // end( SFDCRBRelaxationSolver::set_par( double ) )

/*--------------------------------------------------------------------------*/

double SFDCRBRelaxationSolver::get_dbl_par( idx_type par ) const
{
 if( par == dblMaxTime ) return f_max_time;
 if( par == dblRefineTime ) return f_refine_time;
 if( par == dblRelAcc )
  return( f_RelAcc );
 else if (par == dblAbsAcc)
  return( f_AbsAcc );
 else if( par == dblUpCutOff )
  return( f_UpCutOff );
 return( SingleFlowDCRBendersSolver::get_dbl_par( par ) );

 }  // end( SFDCRBRelaxationSolver::get_dbl_par )

/*--------------------------------------------------------------------------*/

void SFDCRBRelaxationSolver::load_BenBound()
{
 f_terminal = false;
 invalidate_solution_cache();
 f_bound_only = true;
 f_cert=-SMSpp_di_unipi_it::Inf<OFValue>();
 if(f_Block) {
  const auto n=static_cast<SingleFlowDCRBlock *>(f_Block)->get_NArcs();
  v_closed.resize(n,false);
 }
 SingleFlowDCRBendersSolver::load_BenBound();
 setNodeReoptimization(f_node_reopt);
 setDualConfirmations(f_dual_confirmations);
 f_interval_solver.setDualConfirmations(f_dual_confirmations);
 setBidirectional(f_node_reopt && f_reopt_strategy==2 && f_spt_search);
 f_interval_solver.setBidirectional(f_node_reopt && f_reopt_strategy==2 && f_spt_search);
 f_interval_solver.setReoptimization(f_node_reopt);
 if(f_node_reopt) {
  setLagrangianMemory(f_saved_lagrangian);
  f_interval_solver.setRestartMemory(f_saved_interval);
 }
 f_bound_dirty.store(false,std::memory_order_relaxed);
}

void SFDCRBRelaxationSolver::add_Modification( sp_Mod & mod )
{
 SingleFlowDCRBendersSolver::add_Modification( mod );
 f_model_revision.fetch_add(1,std::memory_order_relaxed);
 f_bound_dirty.store(true,std::memory_order_relaxed);
 // Partition data are touched only by compute, not by notifications.
 invalidate_solution_cache();
}

SingleFlowDCRBendersSolver::SolSource
SFDCRBRelaxationSolver::pick_solution_source( double feps )
{
 if(!f_Block || v_links.size()!=static_cast<SingleFlowDCRBlock *>(f_Block)->get_NArcs())
  return SolSource::None;
 const auto revision = f_solution_revision.load( std::memory_order_relaxed );
 if( revision == f_cached_revision && feps == f_solution_feps ) {
  if( f_log )
   ++f_profile.solution_cache_hits;
  return( f_solution_source );
  }
 if( f_log )
  ++f_profile.solution_checks;
 SolSource source = SolSource::None;
 if( f_terminal ) {
  if( std::isfinite(f_terminal_cost) && solution_is_feasible(false,feps) &&
      solution_matches_node(false) ) source = SolSource::Primary;
 } else if( ! f_bound_only && BenBound::getStat() == BenBound::OK ) {
  const bool primary = solution_is_feasible(false,feps) && solution_matches_node(false);
  const bool heuristic = solution_is_feasible(true,feps) && solution_matches_node(true);
  if( primary ) source = SolSource::Primary;
  if( heuristic && (!primary || cost_of(true) < cost_of(false)) ) source = SolSource::Heuristic;
 }
 f_solution_source = source;
 f_solution_cost = source == SolSource::None ? 0 :
  cost_of( source == SolSource::Heuristic );
 f_solution_feps = feps;
 f_cached_revision = revision;
 return( source );
}

Solver::OFValue SFDCRBRelaxationSolver::get_var_value()
{
 const auto source = pick_solution_source();
 // Preserve the base accessor's raw-primary-cost behavior with no candidate.
 return( source == SolSource::None ? cost_of( false ) : f_solution_cost );
}

/*--------------------------------------------------------------------------*/

int SFDCRBRelaxationSolver::compute( bool changedvars )
{
 clear_implications();
 synchronize_certificates();
 BenBound::resetGeneratedCuts();
 DCRDeadline deadline( f_max_time );
 struct RestoreDeadline {
  BenBound & solver;
  const DCRDeadline * previous;
  ~RestoreDeadline() { solver.setDeadline( previous ); }
 } restore_deadline{ *this , getDeadline() };
 // Avoid clock reads in legacy loops when no budget was requested.
 setDeadline( nullptr );

 // Hints can make the outer search much more expensive even at the root.
 // Suspend them for this compute, restoring the configured option on every
 // return path (and on exceptions), without changing the base solver.
 struct RestoreWarmLambda {
  BenBound & solver;
  bool enabled;
  ~RestoreWarmLambda() { solver.setWarmLambda( enabled ); }
 } restore_warm{ *this , get_int_par( intWarmLambda ) != 0 };
 BenBound::setWarmLambda( false );
 setNodeReoptimization(f_node_reopt);
 setDualConfirmations(f_dual_confirmations);
 f_interval_solver.setDualConfirmations(f_dual_confirmations);
 setBidirectional(f_node_reopt && f_reopt_strategy==2 && f_spt_search);
 f_interval_solver.setBidirectional(f_node_reopt && f_reopt_strategy==2 && f_spt_search);
 f_interval_solver.setReoptimization(f_node_reopt);

 const auto lag_before=getLagrangianStats(),interval_before=f_interval_solver.getRestartStats();
 const auto recovery_before=getRecoveryStats();
 const auto inherited_master_intervals=f_node_reopt?v_bound_intervals.size():0;
 const bool partition_valid = f_partition_revision ==
  f_solution_revision.load(std::memory_order_relaxed);
 const OFValue retained_cert = partition_valid ? f_cert :
  -SMSpp_di_unipi_it::Inf<OFValue>();
 invalidate_solution_cache();
 const auto start = f_log ? ProfileClock::now() : ProfileClock::time_point{};
 ++f_compute_id;
 f_profile = {};
 f_node_refine_splits = 0;
 f_node_refine_seconds = 0;
 const int cut_ceiling = BenBound::getMaxCuts();
 int active_cut_budget = f_initial_cuts == 0 ? cut_ceiling :
                        std::min(f_initial_cuts,cut_ceiling);
 struct RestoreCutBudget {
  BenBound & solver;
  int ceiling;
  ~RestoreCutBudget() { solver.setMaxCuts(ceiling); }
 } restore_cut_budget{*this,cut_ceiling};
 BenBound::setMaxCuts(active_cut_budget);
 int cut_rounds = 0;
 double setup_seconds = 0 , benbound_seconds = 0 , prepare_seconds = 0;
 OFValue lb_before = - SMSpp_di_unipi_it::Inf< OFValue >();
 OFValue ub_before = SMSpp_di_unipi_it::Inf< OFValue >();
 bool results_available = false;
 OFValue master_ub_before = SMSpp_di_unipi_it::Inf<OFValue>();
 OFValue master_ub_after = SMSpp_di_unipi_it::Inf<OFValue>();
 bool cut_work_started = false;
 // Log the actual work of each tranche, including an interrupted one.
 // Counts are cumulative within this compute(), across master resumptions.
 const auto cut_round = [&](auto solve) {
  const int before = cut_work_started ? BenBound::getNumGeneratedCuts() : 0;
  if(!cut_work_started) BenBound::resetGeneratedCuts();
  cut_work_started = true;
  struct RoundLog {
   BenBound & solver;
   std::ostream * log;
   std::size_t run;
   int round, budget, before;
   double & elapsed;
   ProfileClock::time_point start;
   bool completed = false;
   ~RoundLog() {
    if(!log) return;
    elapsed += profile_seconds(start);
    const int total = solver.getNumGeneratedCuts();
    *log << "[cut_round] run=" << run << " round=" << round
         << " budget=" << budget << " cuts_added=" << total-before
         << " cuts_total=" << total << " completed=" << completed
         << std::endl;
   }
  } record{*this,f_log,f_compute_id,cut_rounds,active_cut_budget,before,
           benbound_seconds,f_log ? ProfileClock::now() : ProfileClock::time_point{}};
  const int rc = solve();
  record.completed = true;
  return rc;
 };
 auto finish = [ & ]( int status , const char * reason ) {
  // Store only a verified original-objective incumbent. Sharing this immutable
  // state across the traversal stack avoids copying a dense solution per undo.
  if( status != kError && f_inherit_bounds && f_terminal &&
      std::isfinite(f_terminal_cost) && has_var_solution() ) {
   if( !f_profile.reused_primal || !f_saved_primal ||
       f_saved_primal->cost!=f_terminal_cost || f_saved_primal->x!=f_terminal_x ||
       f_saved_primal->r!=f_terminal_r )
    f_saved_primal = std::make_shared<CertificateFrame::Primal>(
     CertificateFrame::Primal{f_terminal_x,f_terminal_r,f_terminal_cost});
  } else f_saved_primal.reset();
  if(f_node_reopt && status!=kError && status!=kStopTime && results_available &&
     BenBound::getStat()==BenBound::OK) {
   const auto ub=get_ub();
   if(!std::isfinite(ub) || ub-get_lb()>std::max(f_AbsAcc,f_RelAcc*std::max(1.0,std::abs(ub)))) {
    f_saved_lagrangian=getLagrangianMemory();
    f_saved_interval=f_interval_solver.getRestartMemory();
   }
  }
  f_partition_revision = f_solution_revision.load(std::memory_order_relaxed);
  if( f_log ) {
   const double total = profile_seconds( start );
   const double prepare_other = std::max( 0.0 , prepare_seconds -
    f_profile.probe_seconds - f_profile.refine_seconds );
   f_log->precision( 12 );
   *f_log << "[node_profile] solver=" << this << " run=" << f_compute_id
    << " status=" << status << " reason=" << reason
    << " warm_lambda=0 refine_enabled=1"
    << " inherit_bounds=" << f_inherit_bounds
    << " node_reopt=" << f_node_reopt
    << " dual_confirmation_limit=" << f_dual_confirmations
    << " dual_confirmations=" << getLagrangianStats().dual_confirmations+f_interval_solver.getRestartStats().dual_confirmations-lag_before.dual_confirmations-interval_before.dual_confirmations
    << " bidirectional_searches=" << getLagrangianStats().bidirectional_searches+f_interval_solver.getRestartStats().bidirectional_searches-lag_before.bidirectional_searches-interval_before.bidirectional_searches
    << " spt_search=" << f_spt_search
    << " reopt_strategy=" << f_reopt_strategy
    << " unified_master=" << (f_node_reopt && f_reopt_strategy!=0)
    << " rate_cache_hits=" << f_profile.rate_cache_hits
    << " rate_cache_misses=" << f_profile.rate_cache_misses
    << " master_heap_updates=" << f_profile.heap_updates
    << " master_steps=" << f_profile.master_steps
    << " master_reused_samples=" << f_profile.reused_samples
    << " retained_fathomed=" << f_profile.retained_fathomed
    << " reactivated_intervals=" << f_profile.reactivated
    << " inherited_master_intervals=" << inherited_master_intervals
    << " lambda_restarts=" << getLagrangianStats().restarts-lag_before.restarts
    << " interval_lambda_restarts=" << f_interval_solver.getRestartStats().restarts-interval_before.restarts
    << " lambda_cache_models=" << getLagrangianStats().cache_models+f_interval_solver.getRestartStats().cache_models-lag_before.cache_models-interval_before.cache_models
    << " lambda_without_zero=" << getLagrangianStats().without_zero+f_interval_solver.getRestartStats().without_zero-lag_before.without_zero-interval_before.without_zero
    << " lambda_warm_fallbacks=" << getLagrangianStats().warm_fallbacks+f_interval_solver.getRestartStats().warm_fallbacks-lag_before.warm_fallbacks-interval_before.warm_fallbacks
    << " lambda_intermediate_cuts=" << getLagrangianStats().intermediate_cuts+f_interval_solver.getRestartStats().intermediate_cuts-lag_before.intermediate_cuts-interval_before.intermediate_cuts
    << " lambda_floor_cuts=" << getLagrangianStats().floor_majorants+f_interval_solver.getRestartStats().floor_majorants-lag_before.floor_majorants-interval_before.floor_majorants
    << " spt_repair_forward=" << getLagrangianStats().forward_repairs+f_interval_solver.getRestartStats().forward_repairs-lag_before.forward_repairs-interval_before.forward_repairs
    << " spt_repair_backward=" << getLagrangianStats().backward_repairs+f_interval_solver.getRestartStats().backward_repairs-lag_before.backward_repairs-interval_before.backward_repairs
    << " spt_cutoffs=" << getLagrangianStats().cutoffs+f_interval_solver.getRestartStats().cutoffs-lag_before.cutoffs-interval_before.cutoffs
    << " spt_tree_builds=" << getLagrangianStats().tree_builds+f_interval_solver.getRestartStats().tree_builds-lag_before.tree_builds-interval_before.tree_builds
    << " spt_detours=" << getLagrangianStats().detours+f_interval_solver.getRestartStats().detours-lag_before.detours-interval_before.detours
    << " spt_partial_repairs=" << getLagrangianStats().partial_repairs+f_interval_solver.getRestartStats().partial_repairs-lag_before.partial_repairs-interval_before.partial_repairs
    << " spt_repair_pruned=" << getLagrangianStats().repair_pruned+f_interval_solver.getRestartStats().repair_pruned-lag_before.repair_pruned-interval_before.repair_pruned
    << " feasibility_checks=" << getLagrangianStats().feasibility_checks-lag_before.feasibility_checks
    << " feasibility_rejections=" << getLagrangianStats().feasibility_rejections-lag_before.feasibility_rejections
    << " rate_recoveries=" << getRecoveryStats().attempts-recovery_before.attempts
    << " rate_capacity_candidates=" << getRecoveryStats().capacity_candidates-recovery_before.capacity_candidates
    << " rate_relocations=" << getRecoveryStats().relocations-recovery_before.relocations
    << " rate_grid_probes=" << getRecoveryStats().grid_probes-recovery_before.grid_probes
    << " total_s=" << total << " setup_s=" << setup_seconds
    << " benbound_s=" << benbound_seconds
    << " probes_s=" << f_profile.probe_seconds
    << " refine_s=" << f_profile.refine_seconds
    << " propagation_s=" << f_profile.propagation_seconds
    << " implied_zero=" << std::count(v_implied_closed.begin(),v_implied_closed.end(),true)
    << " implied_one=" << std::count(v_implied_used.begin(),v_implied_used.end(),true)
    << " prepare_other_s=" << prepare_other
    << " other_s=" << std::max( 0.0 , total - setup_seconds -
                                   benbound_seconds - prepare_seconds )
    << " probes=" << f_profile.probes
    << " cache_hits=" << f_profile.cache_hits
    << " solution_checks=" << f_profile.solution_checks
    << " solution_cache_hits=" << f_profile.solution_cache_hits
    << " refine_calls=" << f_profile.refine_calls
    << " interval_solves=" << f_profile.interval_solves
    << " certified_affine_cuts=" << f_profile.affine_cuts
    << " inherited_intervals=" << f_inherited_intervals
    << " interval_refreshes=" << f_profile.interval_refreshes
    << " reused_primal=" << f_profile.reused_primal
    << " refine_splits=" << f_profile.refine_splits
    << " benIt=" << ( results_available ? BenBound::getNumIterationBender() : 0 )
    << " cuts=" << ( cut_work_started ? BenBound::getNumGeneratedCuts() : 0 )
    << " cut_budget=" << active_cut_budget
    << " cut_ceiling=" << cut_ceiling
    << " cut_rounds=" << cut_rounds
    << " envelope_cache_hits=" << (cut_work_started ? getEnvelopeCacheHits() : 0)
    << " envelope_recomputations=" << (cut_work_started ? getEnvelopeRecomputations() : 0)
    << " probe_cache_hits=" << (cut_work_started ? getBranchProbeCacheHits() : 0)
    << " branch_refine_splits=" << f_node_refine_splits
    << " branch_refine_seconds=" << f_node_refine_seconds
    << " lagIt=" << ( results_available ? BenBound::getNumIterationLagr() : 0 )
    << " LB_before=" << lb_before
    << " LB=" << ( ( status == kStopTime || f_terminal || results_available || ! v_bound_intervals.empty() ) ? get_lb() :
       ( status == kInfeasible ? SMSpp_di_unipi_it::Inf< OFValue >() : lb_before ) )
    << " UB=" << ub_before << " cutoff=" << f_UpCutOff
    << " master_rmin=" << ( f_node_reopt && f_reopt_strategy!=0 ? f_zstar : (results_available ? branch_result().rmin : 0) )
    << " sample_rmin=" << (results_available ? branch_result().rmin : 0)
    << " paths_available=" << ( results_available && branch_result().available )
    << " paths_equal=" << ( results_available && branch_result().available &&
                              branch_result().plus == branch_result().minus )
    << " dual_converged=" << ( results_available && branch_result().dual_converged )
    << " pair_ready=" << ( results_available && has_usable_path_pair() )
    << '\n';
   }
  return( status );
  };

 try {
 if( ! f_Block )
  return( finish( kError , "no_block" ) );

 f_cert = retained_cert;
 f_zstar = 0;
 f_za = 0;
 f_bound_only = true;
 v_branch_plus.clear();
 v_branch_minus.clear();
 v_graph_plus.clear();v_graph_minus.clear();f_topological_pair=false;

 const bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->read_lock() ) )
  return( finish( kBlockLocked , "block_locked" ) );

 // a flow needs a source and a sink [see load_BenBound()]
 auto DCRB = static_cast< SingleFlowDCRBlock * >( f_Block );
 bool source = false;
 bool sink = false;
 for( Index i = 0 ; i < DCRB->get_NNodes() ; ++i ) {
  source |= ( DCRB->get_B( i ) < 0 );
  sink |= ( DCRB->get_B( i ) > 0 );
  }
 const bool routable = source && sink;

 // Reuse a load made by set_Block() or modification processing. A solved
 // instance must be loaded again; apply() also invalidates it on arc changes.
 if( routable ) {
  if( ! partition_valid ) v_bound_intervals.clear();
  process_outstanding_Modification();
  if( ! f_instance_fresh )
   load_BenBound();
  f_infeasible = ! sink_reachable();
  }

 if( ! owned )
  f_Block->read_unlock();
 f_cert = std::max(f_cert,retained_cert);

 if( f_log )
  setup_seconds = profile_seconds( start );

 setDeadline( std::isfinite(f_max_time) ? &deadline : nullptr );
 checkDeadline();

 if( ! routable )
  return( finish( kError , "no_source_or_sink" ) );

 if( f_log )
 {
   f_log->precision( 17 );
   *f_log << "[compute] solver=" << this << " run=" << f_compute_id
            << " rho=" << f_flow.rate << " burst=" << f_flow.burst
            << " deadline=" << f_flow.deadline << " infeasible="
            << f_infeasible << std::endl;
 }

 if(!path_pair_legal()) return finish(kError,"unsupported_nonunit_path_demands");

 if( f_infeasible )    // no path left: nothing to solve
  return( finish( kInfeasible , "unreachable" ) );

 const auto propagation_start=f_log ? ProfileClock::now() : ProfileClock::time_point{};
 const auto certificate_before_propagation=f_cert;
 if(!propagate_routing()) {
  f_infeasible=true;
  if(f_log) f_profile.propagation_seconds=profile_seconds(propagation_start);
  return finish(kInfeasible,"flow_propagation_infeasible");
 }
 if(std::any_of(v_implied_closed.begin(),v_implied_closed.end(),[](bool x){return x;})) {
  // Reload the oracle with the effective graph, preserving certificates on
  // the original objective: every removed arc is impossible in this node.
  load_BenBound();
  f_cert=std::max(f_cert,certificate_before_propagation);
 }
 if(f_log) f_profile.propagation_seconds=profile_seconds(propagation_start);

 std::vector<bool> fixed_routing;
 const auto routing_fix=infer_fixed_routing(fixed_routing);
 if(f_infeasible) return finish(kInfeasible,"unreachable_after_propagation");
 if(routing_fix!=RoutingFix::None) {
  const char * reason="unique_path_rates";
  if(f_log) *f_log << "[routing_presolve] run=" << f_compute_id
   << " reason=" << reason << " selected_arcs="
   << std::count(fixed_routing.begin(),fixed_routing.end(),true) << std::endl;
  f_instance_fresh=false;
  discard_solve_cache();
  const int status=solve_fixed_routing(fixed_routing);
  ub_before=get_ub();
  return finish(status,reason);
 }
 f_terminal = false;

 // A surviving parent path is a candidate, not an arc requirement. Only
 // a certified closed gap can skip the node's ordinary path oracle.
 if(f_inherit_bounds && f_saved_primal) {
  f_terminal_x=f_saved_primal->x;f_terminal_r=f_saved_primal->r;
  f_terminal_cost=f_saved_primal->cost;f_terminal=true;
  invalidate_solution_cache();
  if(has_var_solution()) f_profile.reused_primal=true;
  else f_terminal=false;
 }
 if(f_profile.reused_primal) {
  lb_before=get_lb();ub_before=get_ub();
  const auto tol=std::max(f_AbsAcc,f_RelAcc*std::max(1.0,std::abs(ub_before)));
  if(get_lb()>ub_before+tol) return finish(kError,"contradictory_bounds");
  if(ub_before-get_lb()<=tol) return finish(kOK,"inherited_gap_closed");
 }

 if(f_node_reopt && f_reopt_strategy!=0) {
  cut_work_started=true;
  const auto master_start=f_log?ProfileClock::now():ProfileClock::time_point{};
  const auto result=run_certified_master(cut_ceiling,active_cut_budget,cut_rounds);
  f_instance_fresh=false;discard_solve_cache();
  if(f_log)benbound_seconds=profile_seconds(master_start);
  results_available=true;lb_before=get_lb();ub_before=get_ub();
  return finish(result.status,result.reason);
 }

 // Screen children against the incumbent before the full Benders solve.
 // This uses only the freshly loaded graph and independent valid bounds;
 // An inherited primal candidate has been rechecked against this node.
 if( std::isfinite( f_UpCutOff ) &&
     std::any_of( v_closed.begin() , v_closed.end() , []( bool x ) { return x; } ) ) {
  const auto screen_start = f_log ? ProfileClock::now() : ProfileClock::time_point{};
  refine_lb( true );
  if( f_log )
   prepare_seconds += profile_seconds( screen_start );
  if( get_lb() >= f_UpCutOff )
   return( finish( kCutOff , "cutoff_before_benbound" ) );
  }

 checkDeadline();
 f_profile.reused_primal=false; // a fresh solve may replace the inherited path
 master_ub_before = f_UpCutOff;
 const int rc = cut_round([&]() {
  return SingleFlowDCRBendersSolver::compute(changedvars);
 });
 checkDeadline();
 f_bound_only = false;
 // The base diagnostics can query the solution before this flag changes.
 // Discard a cached "no candidate" obtained while only bounds were exposed.
 invalidate_solution_cache();
 if( rc != kOK )
  return( finish( rc , "base_status" ) );

 switch( BenBound::getStat() ) {
  case( BenBound::OK ):
   break;
  case( BenBound::Infeasible ):
   return( finish( kInfeasible , "benbound_infeasible" ) );
  default:
   return( finish( kError , "benbound_error" ) );
  }

 results_available = true;
 // Initialize an independently valid covering certificate even when the
 // master claims an already closed gap. Zero splits performs one solve.
 refine_lb(true,0);
 lb_before = get_lb();
 if( f_log )
  ub_before = get_ub();

 // Loose oracle feasibility can otherwise put a candidate below a valid
 // dual bound. Restore exact rate feasibility before comparing certificates.
 polish_solution();
 ub_before=get_ub();
 master_ub_after=ub_before;
 const auto consistent = [&]() {
  const auto lb = get_lb(), ub = get_ub();
  if( std::isnan(lb) || std::isnan(ub) ) return false;
  const double tol = std::max(f_AbsAcc,
   f_RelAcc * std::max(OFValue(1), std::abs(ub)));
  return !std::isfinite(ub) || lb <= ub + tol;
 };
 if( ! consistent() ) return finish(kError, "contradictory_bounds");

 // Once the node cannot beat the driver's incumbent, neither a branching
 // pair nor closure against the local UB is needed. Retain the actual LB.
 if( std::isfinite( f_UpCutOff ) && ( get_lb() >= f_UpCutOff ) )
  return( finish( kCutOff , "cutoff_after_benbound" ) );

 // Additional rounds resume the SAME master; budgets bound cumulative cuts,
 // not a sequence of fresh solves spending the ceiling again each time.
 for(;;) {
 const auto refine_lb_before=get_lb();
 const int refine_splits_before=f_node_refine_splits;
 OFValue ub = f_log ? ub_before : get_ub();
 ub_before = ub;
 OFValue tol = std::max( f_AbsAcc ,
  f_RelAcc * std::max( OFValue( 1 ) , std::abs( ub ) ) );

 // Prepare the final master pair before the driver's branching decision.
 // The master evaluation can improve the bound or verified primal cost.
 // Coincident paths alone do not close an open global gap.
 if( ! std::isfinite( ub ) || ( ub - get_lb() > tol ) ) {
  const auto prepare_start = f_log ? ProfileClock::now() : ProfileClock::time_point{};
  prepare_branch();
  if( f_log )
   prepare_seconds += profile_seconds( prepare_start );
  }

 if(BenBound::getStat() == BenBound::Uncertified) {
  f_instance_fresh = false;
  discard_solve_cache();
  f_bound_only = true;
  f_terminal = false;
  v_branch_plus.clear(); v_branch_minus.clear();
  invalidate_solution_cache();
  results_available = false;
  return finish(kLowPrecision,"uncertified_oracle");
 }
 polish_solution();
 ub = get_ub();
 ub_before = ub;
 tol = std::max( f_AbsAcc ,
  f_RelAcc * std::max( OFValue( 1 ) , std::abs( ub ) ) );

 // Keep the actual calculated lower bound, even at numerical closure.
 if( ! consistent() ) return finish(kError, "contradictory_bounds");

 if( std::isfinite( f_UpCutOff ) && ( get_lb() >= f_UpCutOff ) )
  return( finish( kCutOff , "cutoff_after_gap_check" ) );

 const bool open = !std::isfinite(ub) || ub-get_lb()>tol;
 const bool pair_legal = path_pair_legal();
 const bool pair_ready = has_usable_path_pair();
 // This is an effort decision, never an optimality certificate. Reject
 // roundoff-sized gains; keep the actual user tolerances for closure above.
 double progress_scale = 1;
 if(std::isfinite(ub)) progress_scale=std::max(progress_scale,std::abs(ub));
 if(std::isfinite(get_lb())) progress_scale=std::max(progress_scale,std::abs(get_lb()));
 const double progress_tol=std::max({f_AbsAcc,f_RelAcc*progress_scale,
   64*std::numeric_limits<double>::epsilon()*progress_scale});
 // Without a valid pair, first try the user's cumulative cut allowance.
 // No equality branch is ever substituted for a missing master witness.
 const bool ub_progress=std::isfinite(master_ub_after) &&
  (!std::isfinite(master_ub_before) || master_ub_before-master_ub_after>progress_tol);
 if(open && !pair_ready && BenBound::cutBudgetReached() &&
    active_cut_budget<cut_ceiling) {
  const int previous = active_cut_budget;
  active_cut_budget = active_cut_budget > cut_ceiling/2 ? cut_ceiling :
                      std::min(cut_ceiling,2*active_cut_budget);
  ++cut_rounds;
  if(f_log) *f_log << "[adaptive_cuts] run=" << f_compute_id
   << " from=" << previous << " to=" << active_cut_budget
   << " cuts=" << BenBound::getNumGeneratedCuts()
   << " ceiling=" << cut_ceiling
   << " reason=" << (ub_progress ? "master_incumbent_progress" : "missing_path_pair")
   << " pair_legal=" << pair_legal << " refine_LB_before=" << refine_lb_before
   << " LB=" << get_lb() << " master_UB_before=" << master_ub_before
   << " master_UB_after=" << master_ub_after << " UB=" << ub
   << " elapsed_s=" << profile_seconds(start) << std::endl;
  master_ub_before=std::min(ub,f_UpCutOff);
  BenBound::setMaxCuts(active_cut_budget);
  discard_solve_cache();
  cut_round([&]() { BenBound::ContinueSolve(); return kOK; });
  invalidate_solution_cache();
  v_branch_plus.clear(); v_branch_minus.clear();
  if(BenBound::getStat() == BenBound::Uncertified) {
   f_bound_only=true; f_terminal=false; results_available=false;
   return finish(kLowPrecision,"uncertified_oracle");
  }
  polish_solution();
  ub_before=get_ub();
  master_ub_after=ub_before;
  continue;
 }

 // Refinement may still be useful even when more master cuts are not.
 // Keep its existing shared allowance, without granting another cut round.
 if(open && !pair_ready && f_node_refine_splits>refine_splits_before &&
    f_node_refine_splits<f_refine_splits &&
    get_lb()-refine_lb_before>progress_tol) {
  if(f_log) *f_log << "[refine_continue] run=" << f_compute_id
   << " cuts=" << BenBound::getNumGeneratedCuts()
   << " splits=" << f_node_refine_splits
   << " LB_before=" << refine_lb_before << " LB=" << get_lb() << '\n';
  continue;
 }

 if(open && !has_usable_path_pair()) {
  v_branch_plus=v_graph_plus;v_branch_minus=v_graph_minus;
  f_topological_pair=true;
  if(!has_usable_path_pair())
   return finish(kStopIter,"unresolved_without_closing_disjunction");
  if(f_log) *f_log << "[branch_pair] run=" << f_compute_id
   << " source=topology children=close/close" << '\n';
 }

 checkDeadline();
 return( finish( kOK , std::isfinite( ub ) && ( ub - get_lb() <= tol ) ?
                 "gap_closed" : "gap_open" ) );
 } // adaptive master rounds

 } catch( const DCRDeadline::Expired & ) {
  // Interrupted master/oracle state is not a certificate or a solution.
  // Reload before the next compute, and publish only conservative bounds.
  f_instance_fresh = false;
  discard_solve_cache();
  f_bound_only = true;
  f_terminal = false;
  // f_cert and the covering partition survive an interrupted oracle.
  v_branch_plus.clear();
  v_branch_minus.clear();
  invalidate_solution_cache();
  results_available = false;
  return finish( kStopTime , "time_limit" );

 }

 }  // end( SFDCRBRelaxationSolver::compute )

/*--------------------------------------------------------------------------*/

Solver::OFValue SFDCRBRelaxationSolver::get_lb( void )
{
 if(f_bound_dirty.load(std::memory_order_relaxed))
  return -SMSpp_di_unipi_it::Inf<OFValue>();
 if( f_infeasible || ( ! f_bound_only &&
                       BenBound::getStat() == BenBound::Infeasible ) )
  return( SMSpp_di_unipi_it::Inf< OFValue >() );
 if( f_terminal || f_bound_only || BenBound::getStat() != BenBound::OK )
  return( f_cert );
 // BenBound's piecewise master can overestimate on real exported inputs.
 // Publish only the independently covering interval certificate.
 return( f_cert );

 }  // end( SFDCRBRelaxationSolver::get_lb )

/*--------------------------------------------------------------------------*/

void SFDCRBRelaxationSolver::prepare_branch()
{
 prepare_branch_result();
 if(BenBound::getStat() == BenBound::Uncertified) return;
 invalidate_solution_cache();
 const OFValue ub = get_ub();
 const OFValue tol = std::max( f_AbsAcc ,
  f_RelAcc * std::max( OFValue( 1 ) , std::abs( ub ) ) );
 if( ( std::isfinite( f_UpCutOff ) && get_lb() >= f_UpCutOff ) ||
     ( std::isfinite( ub ) && ub - get_lb() <= tol ) )
  return;

 const auto & result = branch_result();
 if( result.available ) {
  ++f_profile.cache_hits;
  const bool equal = result.plus == result.minus;
  if( f_log )
   *f_log << "[prepare_branch] solver=" << this << " run=" << f_compute_id
          << " source=benbound_master rmin=" << result.rmin
          << " value=" << result.value << " equal=" << equal
          << " local_converged=" << result.local_converged
          << " dual_converged=" << result.dual_converged << '\n';
  if( ! equal ) {
   v_branch_plus = result.plus;
   v_branch_minus = result.minus;
   if(has_usable_path_pair()) return;
   }
  }

 // The original-flow probe is an ordinary shortest-path solve; no arc
 // inclusion requirements are introduced. A topological pair is retained
 // separately for use after the master/refinement allowance.
 refine_lb();
}

/*--------------------------------------------------------------------------*/

std::vector< Change * > SFDCRBRelaxationSolver::branch( void )
{
 if( f_log ) {
  f_log->precision( 17 );
  *f_log << "[branch] solver=" << this << " run=" << f_compute_id
         << " stat=" << BenBound::getStat()
         << " r*=" << branch_result().rmin
         << " primal_rmin=" << BenBound::getr_min()
         << " za=" << f_za << " zstar=" << f_zstar
         << " LB=" << get_lb() << " UB=" << get_ub()
         << " heur=" << BenBound::getHeurVal()
         << " approx=" << BenBound::getApproxVal()
         << " objval=" << BenBound::getObjVal()
         << " benIt=" << BenBound::getNumIterationBender()
         << " narcs=" << v_links.size() << std::endl
         << "[true] has=" << has_true_var_solution()
         << " tub=" << get_true_ub() << " tlb=" << get_true_lb()
         << std::endl;
  }

 if(f_infeasible || !has_usable_path_pair())
  throw std::logic_error("RaBAX has no valid two-closure path disjunction");
 const auto & Pp=v_branch_plus;
 const auto & Pm=v_branch_minus;

 // the arcs of the two paths after their common prefix leave the same node
 std::size_t k = 0;
 while( ( k < Pp.size() ) && ( k < Pm.size() ) && ( Pp[ k ] == Pm[ k ] ) )
  ++k;
 if( ( k >= Pp.size() ) || ( k >= Pm.size() ) )
  throw( std::logic_error( "SFDCRBRelaxationSolver::branch: one path is a "
                           "prefix of the other" ) );

 if( f_log )
  *f_log << "[branch] close arc " << Pm[ k ] << " / arc " << Pp[ k ] << " source="
         << (f_topological_pair ? "topology" : "master") << " common "
         << "prefix " << k << " arcs" << std::endl;

 // the child that keeps the path meeting the deadline comes first
 return( std::vector< Change * >{
          new SingleFlowDCRBlockChange( SingleFlowDCRBlockChange::eCloseArc ,
                                        Index( Pm[ k ] ) ) ,
          new SingleFlowDCRBlockChange( SingleFlowDCRBlockChange::eCloseArc ,
                                        Index( Pp[ k ] ) ) } );

 }  // end( SFDCRBRelaxationSolver::branch )
/*--------------------------------------------------------------------------*/

void SFDCRBRelaxationSolver::synchronize_certificates()
{
 const auto revision = f_model_revision.load(std::memory_order_relaxed);
 if( revision == f_certificate_model_revision ) return;
 v_certificate_parents.clear();
 v_bound_intervals.clear();
 f_cert = - SMSpp_di_unipi_it::Inf<OFValue>();
 f_infeasible = false;
 f_inherited_intervals = 0;
 f_saved_primal.reset();
 f_saved_lagrangian.reset();f_saved_interval.reset();
 f_partition_revision = std::numeric_limits<std::size_t>::max();
 f_certificate_model_revision = revision;
}

void SFDCRBRelaxationSolver::change_certificate( Index arc , bool restrict )
{
 synchronize_certificates();
 if( f_partition_revision != f_solution_revision.load(std::memory_order_relaxed) ) {
  v_bound_intervals.clear();
  f_cert = - SMSpp_di_unipi_it::Inf<OFValue>();
 }
 f_inherited_intervals = 0;
 if( f_inherit_bounds && restrict ) {
  // The feasible set only shrinks. Keep bounds on the ORIGINAL objective,
  // including any potential/negative-cost correction used by the parent.
  v_certificate_parents.push_back({arc,f_cert,f_infeasible,
                                   v_bound_intervals,f_saved_primal,
                                   f_saved_lagrangian,f_saved_interval});
  for( auto & interval : v_bound_intervals ) {
   interval.stale=true;
   interval.sample.reset(); // a parent's dual upper sample does not survive restriction
  }
  f_inherited_intervals = v_bound_intervals.size();
 }
 else if( f_inherit_bounds && !v_certificate_parents.empty() &&
          v_certificate_parents.back().arc == arc ) {
  auto parent = std::move(v_certificate_parents.back());
  v_certificate_parents.pop_back();
  f_cert = parent.bound;
  f_infeasible = parent.infeasible;
  v_bound_intervals = std::move(parent.intervals);
  f_saved_primal = std::move(parent.primal);
  f_saved_lagrangian=std::move(parent.lagrangian);
  f_saved_interval=std::move(parent.interval_oracle);
 }
 else {
  // An arbitrary reopening/release can enlarge the feasible set. A child's
  // certificate must never leak to a parent or a sibling.
  v_certificate_parents.clear();
  v_bound_intervals.clear();
  f_cert = - SMSpp_di_unipi_it::Inf<OFValue>();
  f_infeasible = false;
  f_saved_primal.reset();
  f_saved_lagrangian.reset();f_saved_interval.reset();
 }
 if( restrict && f_saved_primal &&
     f_saved_primal->x[arc] != 0.0 )
  f_saved_primal.reset();
 f_terminal = false;
 f_bound_only = true;
 invalidate_solution_cache();
 f_partition_revision = f_solution_revision.load(std::memory_order_relaxed);
}

Change * SFDCRBRelaxationSolver::apply( Change * chg , bool doUndo )
{
 clear_implications();
 auto dchg = dynamic_cast< SingleFlowDCRBlockChange * >( chg );
 if( ! dchg )  // anything else is for the Block
  return( chg->apply( f_Block , doUndo ) );

 const auto a = dchg->arc();
 if( a >= v_closed.size() )
  throw( std::invalid_argument( "SFDCRBRelaxationSolver::apply: invalid "
                                "arc " + std::to_string( a ) ) );

 Change * undo = nullptr;
 if( doUndo )
  undo = new SingleFlowDCRBlockChange( v_closed[ a ] ?
                                       SingleFlowDCRBlockChange::eCloseArc :
                                       SingleFlowDCRBlockChange::eOpenArc ,
                                       a );

 const bool closed = dchg->type() == SingleFlowDCRBlockChange::eCloseArc;
 if( v_closed[a] == closed ) return undo;
 change_certificate(a,closed);
 v_closed[ a ] = closed;
 f_instance_fresh = false;

 return( undo );

 }  // end( SFDCRBRelaxationSolver::apply )

/*--------------------------------------------------------------------------*/

bool SFDCRBRelaxationSolver::arc_closed( Index i )
{
 if(i<v_implied_closed.size() && v_implied_closed[i]) return true;
 if( ( i < v_closed.size() ) && v_closed[ i ] )
  return( true );
 auto DCRB = static_cast< SingleFlowDCRBlock * >( f_Block );
 return( DCRB->is_closed( i ) || DCRB->is_deleted( i ) );

 }  // end( SFDCRBRelaxationSolver::arc_closed )

/*--------------------------------------------------------------------------*/

void SFDCRBRelaxationSolver::polish_solution()
{
 const bool previous=f_terminal && std::isfinite(f_terminal_cost);
 auto old_x=f_terminal_x, old_r=f_terminal_r;
 const double old_cost=f_terminal_cost;
 f_terminal=false;
 invalidate_solution_cache();
 if(has_var_solution()) {
  SingleFlowDCRBlock::Vec_double X,R;
  get_solution_vectors(X,R,pick_solution_source()==SolSource::Heuristic);
  struct RestorePolishNode {
   OFValue & cert;bool & infeasible;
   OFValue original_cert;bool original_infeasible;
   ~RestorePolishNode() {cert=original_cert;infeasible=original_infeasible;}
  } restore{f_cert,f_infeasible,f_cert,f_infeasible};
  std::vector<bool> routing(X.size());
  for(Index a=0;a<X.size();++a) routing[a]=X[a]>0;
  f_cert=-SMSpp_di_unipi_it::Inf<OFValue>();
  solve_fixed_routing(routing);
  if(!std::isfinite(f_terminal_cost)) f_terminal=false;
 }
 if(previous && (!f_terminal || old_cost<f_terminal_cost)) {
  f_terminal=true;f_terminal_cost=old_cost;
  f_terminal_x=std::move(old_x);f_terminal_r=std::move(old_r);
 }
 invalidate_solution_cache();
}

bool SFDCRBRelaxationSolver::solution_matches_node( bool heuristic )
{
 SingleFlowDCRBlock::Vec_double X,R;
 get_solution_vectors(X,R,heuristic);
 for( Index a=0; a<X.size(); ++a )
  if( (arc_closed(a) && X[a]!=0) || (arc_implied_used(a) && X[a]!=1) ) return false;
 return routing_is_path(X);
}

void SFDCRBRelaxationSolver::get_solution_vectors(
 SingleFlowDCRBlock::Vec_double & X, SingleFlowDCRBlock::Vec_double & R,
 bool heuristic )
{
 if( f_terminal ) { X=f_terminal_x; R=f_terminal_r; }
 else SingleFlowDCRBendersSolver::get_solution_vectors(X,R,heuristic);
}

void SFDCRBRelaxationSolver::clear_implications()
{
 if(!v_implied_closed.empty()) f_instance_fresh=false;
 v_implied_closed.clear();
 v_implied_used.clear();
}

bool SFDCRBRelaxationSolver::propagate_routing()
{
 // Binary flow bounds, including disconnected circulations and self loops.
 // Deduce all consequences in workspace before publishing any implications.
 clear_implications();
 auto blk=static_cast<SingleFlowDCRBlock *>(f_Block);
 const auto n=v_nodes.size(), m=v_links.size();
 std::vector<int> state(m,-1), outgoing(n,0), incoming(n,0);
 std::vector<long double> balance(n);
 std::vector<std::vector<Index>> incident(n);
 const double floor=std::max({f_flow.rate,
  std::nextafter(f_flow.burst/f_flow.deadline,-Inf<double>()),
  std::nextafter(blk->get_MTU()/f_flow.deadline,-Inf<double>())});
 int capacity_zeros=0;
 for(Index v=0;v<n;++v) balance[v]=-static_cast<long double>(blk->get_B(v));
 for(Index a=0;a<m;++a) {
  checkDeadline();
  const bool closed=arc_closed(a), too_small=v_links[a].capacity<floor;
  if(closed || too_small) {state[a]=0;if(too_small && !closed) ++capacity_zeros;}
  const auto u=v_links[a].startnode,v=v_links[a].endnode;
  if(u==v) continue; // a self loop contributes zero to every balance
  incident[u].push_back(a);incident[v].push_back(a);
  if(state[a]<0) {++outgoing[u];++incoming[v];}
  else if(state[a]) {balance[u]-=1;balance[v]+=1;}
 }
 std::queue<Index> pending;
 std::vector<bool> queued(n,true);
 for(Index v=0;v<n;++v) pending.push(v);
 auto enqueue=[&](Index v) {if(!queued[v]) {queued[v]=true;pending.push(v);}};
 while(!pending.empty()) {
  checkDeadline();
  const auto v=pending.front();pending.pop();queued[v]=false;
  if(balance[v]>outgoing[v] || balance[v]<-incoming[v]) {
   if(f_log) *f_log << "[flow_presolve] run=" << f_compute_id
    << " feasible=0 reason=balance vertex=" << v << '\n';
   return false;
  }
  if(!outgoing[v] && !incoming[v]) continue;
  const bool upper=balance[v]==outgoing[v];
  if(!upper && balance[v]!=-incoming[v]) continue;
  for(auto a:incident[v]) if(state[a]<0) {
   const auto u=v_links[a].startnode,w=v_links[a].endnode;
   const int x=(u==v)==upper;
   state[a]=x;
   --outgoing[u];--incoming[w];balance[u]-=x;balance[w]+=x;
   enqueue(u);enqueue(w);
  }
 }
 v_implied_closed.assign(m,false);v_implied_used.assign(m,false);
 for(Index a=0;a<m;++a) {
  v_implied_closed[a]=state[a]==0 && !arc_closed(a);
  v_implied_used[a]=state[a]==1;
 }
 if(f_log) *f_log << "[flow_presolve] run=" << f_compute_id
  << " feasible=1 capacity_zero=" << capacity_zeros
  << " implied_zero=" << std::count(v_implied_closed.begin(),v_implied_closed.end(),true)
  << " implied_one=" << std::count(v_implied_used.begin(),v_implied_used.end(),true)
  << '\n';
 return true;
}

bool SFDCRBRelaxationSolver::path_is_valid(const std::vector<int> & path)
{
 if(path.empty()) return false;
 std::vector<bool> seen(v_nodes.size(),false);
 auto v=f_flow.sourcenode;seen[v]=true;
 for(auto a:path) {
  if(a<0 || std::size_t(a)>=v_links.size() || arc_closed(a) ||
     v_links[a].startnode!=v) return false;
  v=v_links[a].endnode;
  if(seen[v]) return false;
  seen[v]=true;
 }
 return v==f_flow.sinknode;
}

bool SFDCRBRelaxationSolver::routing_is_path(const SingleFlowDCRBlock::Vec_double & x)
{
 if(x.size()!=v_links.size()) return false;
 std::vector<int> next(v_nodes.size(),-1);
 std::size_t selected=0;
 for(Index a=0;a<x.size();++a) {
  if(x[a]==0) continue;
  if(x[a]!=1 || next[v_links[a].startnode]>=0) return false;
  next[v_links[a].startnode]=int(a);++selected;
 }
 std::vector<int> path;
 auto v=f_flow.sourcenode;
 while(v!=f_flow.sinknode && path.size()<selected) {
  const int a=next[v];if(a<0) return false;
  path.push_back(a);v=v_links[a].endnode;
 }
 return path.size()==selected && path_is_valid(path);
}

SFDCRBRelaxationSolver::RoutingFix
SFDCRBRelaxationSolver::infer_fixed_routing(std::vector<bool> & routing)
{
 // A different simple path must omit at least one arc of the first path.
 // Reachability after each such deletion proves uniqueness without requiring
 // the WHOLE graph to be acyclic or solving a mandatory-arc path problem.
 const auto n=v_nodes.size();
 std::vector<std::vector<int>> adj(n);
 for(Index a=0;a<v_links.size();++a) if(!arc_closed(a))
  adj[v_links[a].startnode].push_back(int(a));
 auto path_without=[&](int excluded) {
  std::vector<int> pred(n,-1);std::queue<int> q;
  q.push(f_flow.sourcenode);pred[f_flow.sourcenode]=-2;
  while(!q.empty() && pred[f_flow.sinknode]<0) {
   checkDeadline();const int u=q.front();q.pop();
   for(int a:adj[u]) if(a!=excluded) {
    const int v=v_links[a].endnode;
    if(pred[v]!=-1) continue;
    pred[v]=a;q.push(v);
   }
  }
  std::vector<int> path;
  if(pred[f_flow.sinknode]<0) return path;
  for(int v=f_flow.sinknode;v!=f_flow.sourcenode;v=v_links[pred[v]].startnode)
   path.push_back(pred[v]);
  std::reverse(path.begin(),path.end());return path;
 };
 const auto first=path_without(-1);
 if(first.empty()) {f_infeasible=true;return RoutingFix::None;}
 for(int a:first) {
  auto alternate=path_without(a);
  if(!alternate.empty()) {
   v_graph_plus=first;v_graph_minus=std::move(alternate);
   return RoutingFix::None;
  }
 }
 routing.assign(v_links.size(),false);
 for(int a:first) routing[a]=true;
 return RoutingFix::UniquePath;
}

bool SFDCRBRelaxationSolver::path_pair_legal()
{
 if(!f_Block || f_flow.sourcenode==f_flow.sinknode) return false;
 auto blk=static_cast<SingleFlowDCRBlock *>(f_Block);
 for(Index v=0;v<v_nodes.size();++v) {
  const double expected=v==Index(f_flow.sourcenode) ? -1 :
                        v==Index(f_flow.sinknode) ? 1 : 0;
  if(blk->get_B(v)!=expected) return false;
 }
 return true;
}

bool SFDCRBRelaxationSolver::has_usable_path_pair()
{
 return v_branch_plus!=v_branch_minus && path_pair_legal() &&
        path_is_valid(v_branch_plus) && path_is_valid(v_branch_minus);
}

// Testing a cached witness must not destroy an already usable pair.
bool SFDCRBRelaxationSolver::select_branch_pair(const BenBound::BranchPaths & sample)
{
 if(!sample.available)return false;
 auto plus=std::move(v_branch_plus),minus=std::move(v_branch_minus);
 v_branch_plus=sample.plus;v_branch_minus=sample.minus;
 if(has_usable_path_pair())return true;
 v_branch_plus=std::move(plus);v_branch_minus=std::move(minus);return false;
}

// A fixed simple path leaves a convex rate problem:
// min sum C_i r_i + p_i, sum MTU/r_i + burst/t <= available delay,
// rho <= t <= min U_i, t <= r_i <= U_i. The scalar delay multiplier
// separates the rates; the remaining convex scalar t is solved by bisection.
// A supporting tangent bounds its minimum even before convergence, so the
// dual value is a lower bound, never the value of an approximate minimizer.
int SFDCRBRelaxationSolver::solve_fixed_routing(const std::vector<bool> & routing)
{
 checkDeadline();
 auto blk=static_cast<SingleFlowDCRBlock *>(f_Block);
 const double inf=SMSpp_di_unipi_it::Inf<double>();
 f_terminal=true;
 f_terminal_cost=inf;
 f_terminal_x.assign(v_links.size(),0);
 f_terminal_r.assign(v_links.size(),0);
 std::vector<Index> used;
 double fixed=0, overhead=0, U=inf;
 const double mtu=blk->get_MTU(), burst=f_flow.burst;
 for(Index a=0; a<v_links.size(); ++a) if(routing[a]) {
  f_terminal_x[a]=1;
  used.push_back(a);
  U=std::min(U,double(v_links[a].capacity));
  overhead+=mtu/v_links[a].speed + v_links[a].delay +
            v_nodes[v_links[a].startnode].delay;
  fixed+=blk->get_x_obj_coeff(a);
 }
 if(!blk->flow_feasible(0,f_terminal_x) || !routing_is_path(f_terminal_x)) {
  f_infeasible=true; return kInfeasible;
 }
 const auto revision=f_model_revision.load(std::memory_order_relaxed);
 if(f_node_reopt && f_reopt_strategy==2) {
  for(const auto & memory:f_path_rates)if(memory.revision==revision && memory.arcs==used) {
   const double tol=std::max(f_AbsAcc,f_RelAcc*std::max(1.0,std::abs(memory.cost)));
   bool valid=memory.cost-memory.bound<=tol && memory.rates.size()==v_links.size();
   if(valid)for(auto a:used)if(memory.rates[a]>v_links[a].capacity || arc_closed(a)) {valid=false;break;}
   if(valid && blk->bound_feasible(1e-8,f_terminal_x,memory.rates) &&
      blk->link_feasible(1e-8,f_terminal_x,memory.rates) &&
      blk->delay_feasible(1e-8,f_terminal_x,memory.rates)) {
    f_terminal_r=memory.rates;f_terminal_cost=memory.cost;
    f_cert=std::max(f_cert,memory.bound);++f_profile.rate_cache_hits;
    invalidate_solution_cache();return kOK;
   }
  }
  ++f_profile.rate_cache_misses;
 }
 const double available=f_flow.deadline-overhead;
 const double L=std::max({f_flow.rate,burst/f_flow.deadline,
                          available>0 ? mtu/available : 0.0});
 if(!(L>0) || !std::isfinite(U)) return kLowPrecision;
 if(U<L || available<=0) { f_infeasible=true; return kInfeasible; }
 double fastest=burst/U;
 for(auto a:used) fastest+=mtu/v_links[a].capacity;
 if(fastest>available) { f_infeasible=true; return kInfeasible; }

 auto accept=[&](const SingleFlowDCRBlock::Vec_double & r) {
  if(!blk->bound_feasible(1e-8,f_terminal_x,r) ||
     !blk->link_feasible(1e-8,f_terminal_x,r) ||
     !blk->delay_feasible(1e-8,f_terminal_x,r)) return;
  double cost=fixed;
  for(auto a:used) cost+=v_links[a].cost*r[a];
  if(std::isfinite(cost) && cost<f_terminal_cost) {
   f_terminal_cost=cost; f_terminal_r=r;
  }
 };
 SingleFlowDCRBlock::Vec_double rates(v_links.size(),0);
 for(auto a:used) rates[a]=v_links[a].capacity;
 accept(rates);
 auto dual=[&](double lambda) {
  auto derivative=[&](double t) {
   double d=-lambda*burst/(t*t);
   for(auto a:used) {
    double c=v_links[a].cost;
    double r=c>0 ? std::sqrt(lambda*mtu/c) : v_links[a].capacity;
    if(r<=t) d+=c-lambda*mtu/(t*t);
   }
   return d;
  };
  double lo=L,hi=U;
  for(int it=0; it<100 && lo<hi; ++it) {
   double mid=lo+(hi-lo)/2;
   if(mid==lo || mid==hi) break;
   if(derivative(mid)<0) lo=mid; else hi=mid;
  }
  double t=lo+(hi-lo)/2;
  double val=fixed+lambda*(burst/t-available), delay=burst/t;
  for(auto a:used) {
   const double c=v_links[a].cost;
   const double r=std::min(double(v_links[a].capacity),
    std::max(t,c>0 ? std::sqrt(lambda*mtu/c) : double(v_links[a].capacity)));
   rates[a]=r;
   val+=c*r+lambda*mtu/r;
   delay+=mtu/r;
  }
  const double d=derivative(t);
  val+=std::min(d*(L-t),d*(U-t));
  // Reserve floating-point summation error, without changing user tolerance.
  val-=64*std::numeric_limits<double>::epsilon()*
       (used.size()+1)*std::max(1.0,std::abs(val)+std::abs(lambda*available));
  if(std::isfinite(val)) f_cert=std::max(f_cert,val);
  if(delay<=available) accept(rates);
  return delay;
 };
 double lo=0,hi=1;
 double delay=dual(0);
 if(delay>available) {
  int expansions=0;
  while(dual(hi)>available && expansions++<512) hi*=2;
  if(!std::isfinite(hi)) return kLowPrecision;
  for(int it=0; it<200; ++it) {
   checkDeadline();
   const double mid=lo+(hi-lo)/2;
   if(mid==lo || mid==hi) break;
   if(dual(mid)>available) lo=mid; else hi=mid;
   const double tol=std::max(f_AbsAcc,f_RelAcc*std::max(1.0,std::abs(f_terminal_cost)));
   if(std::isfinite(f_terminal_cost) && f_terminal_cost-f_cert<=tol) break;
  }
 }
 invalidate_solution_cache();
 const double tol=std::max(f_AbsAcc,f_RelAcc*std::max(1.0,std::abs(f_terminal_cost)));
 if(std::isfinite(f_terminal_cost) && f_cert>f_terminal_cost+tol) return kError;
 if(f_node_reopt && f_reopt_strategy==2 && std::isfinite(f_terminal_cost) &&
    f_terminal_cost-f_cert<=tol && revision==f_model_revision.load(std::memory_order_relaxed)) {
  if(f_path_rates.size()>=64)f_path_rates.erase(f_path_rates.begin());
  f_path_rates.push_back({used,f_terminal_r,f_terminal_cost,f_cert,revision});
 }
 return std::isfinite(f_terminal_cost) && f_terminal_cost-f_cert<=tol ? kOK : kLowPrecision;
}

bool SFDCRBRelaxationSolver::sink_reachable( void )
{
 const auto nn = v_nodes.size();
 std::vector< std::vector< Index > > adj( nn );
 for( Index i = 0 ; i < v_links.size() ; ++i )
  if( ! arc_closed( i ) )
   adj[ v_links[ i ].startnode ].push_back( v_links[ i ].endnode );

 std::vector< bool > seen( nn , false );
 std::queue< Index > q;
 q.push( f_flow.sourcenode );
 seen[ f_flow.sourcenode ] = true;
 while( ! q.empty() ) {
  const auto u = q.front();
  q.pop();
  for( auto v : adj[ u ] )
   if( ! seen[ v ] ) {
    seen[ v ] = true;
    q.push( v );
    }
  }

 return( seen[ f_flow.sinknode ] );

 }  // end( SFDCRBRelaxationSolver::sink_reachable )

/*--------------------------------------------------------------------------*/

double SFDCRBRelaxationSolver::interval_lb(double a,double b)
{
 return certify_interval(a,b).lb;
}

SFDCRBRelaxationSolver::BoundInterval
SFDCRBRelaxationSolver::certify_interval(double a,double b,
                         std::shared_ptr<const DCRAffineMaster::Pool> inherited,bool add_cut)
{
 if(f_log) ++f_profile.interval_solves;
 BoundInterval interval{a,b,-SMSpp_di_unipi_it::Inf<double>(),false,std::move(inherited)};
 interval.arg=a+(b-a)/2;
 DCR::DCRFlow fl=f_flow;fl.burst=f_flow.burst*a/b;
 auto & oracle=f_interval_solver;oracle.setReoptimization(f_node_reopt);
 oracle.setDeadline(getDeadline());checkDeadline();
 oracle.LoadProblem(int(v_nodes.size()),int(v_links.size()),fl,v_links.data(),
                    v_nodes.data(),static_cast<SingleFlowDCRBlock *>(f_Block)->get_MTU(),a);
 oracle.Solve();
 if(oracle.getStatus()==DCRLagrangianSolver::Infeasible) {
  interval.lb=SMSpp_di_unipi_it::Inf<double>();return interval;
 }
 if(oracle.getStatus()!=DCRLagrangianSolver::OK) return interval;
 interval.lb=DCRCertificate::down(original_bound(oracle.getObjVal()));
 if(f_node_reopt) {
  const auto rates=oracle.getRSOLS();std::vector<int> next(v_nodes.size(),-1),path;
  if(rates.size()==v_links.size()) {
   for(std::size_t a=0;a<rates.size();++a)if(rates[a]>0)next[v_links[a].startnode]=int(a);
   int vertex=f_flow.sourcenode;
   for(std::size_t k=0;k<v_nodes.size() && vertex!=f_flow.sinknode;++k) {
    const int a=next[vertex];if(a<0)break;
    path.push_back(a);vertex=v_links[a].endnode;
   }
   if(vertex==f_flow.sinknode && path_is_valid(path))
    interval.route=std::make_shared<const std::vector<int>>(std::move(path));
  }
 }
 if(f_node_reopt && add_cut) {
  const auto cut=DCRAffineMaster::build(a,b,a+(b-a)/2,oracle.currentMultiplier(),
    f_flow,static_cast<SingleFlowDCRBlock *>(f_Block)->get_MTU(),v_links,v_nodes,
    getDeadline(),original_bound(0));
  if(cut) {
   interval.cuts=DCRAffineMaster::append(interval.cuts,*cut);
   ++f_profile.affine_cuts;
   // The legacy outer search owns its Benders counter; independent
   // affine certificates must not consume its continuation budget.
   if(f_reopt_strategy!=0)count_certified_cut();
  }
 }
 if(f_node_reopt)interval.lb=std::max(interval.lb,DCRAffineMaster::minimum(interval.cuts,a,b,&interval.arg));
 return interval;
}

void SFDCRBRelaxationSolver::refine_lb( bool cutoff_only , int max_splits ,
                                        double max_seconds )
{
 if( max_seconds < 0 ) max_seconds = f_refine_time;
 const bool shared_time = !cutoff_only && max_seconds > 0;
 if(shared_time) {
  max_seconds = std::max(0.0,max_seconds-f_node_refine_seconds);
  if(max_seconds == 0) return; // exhausted, rather than zero = unlimited
 }
 struct RefineTime {
  double & spent;
  bool enabled;
  ProfileClock::time_point start;
  ~RefineTime() { if(enabled) spent += profile_seconds(start); }
 } refine_time{f_node_refine_seconds,shared_time,
                shared_time ? ProfileClock::now() : ProfileClock::time_point{}};
 const DCRDeadline * parent_deadline = getDeadline();
 DCRDeadline tranche(max_seconds > 0 ? max_seconds :
  SMSpp_di_unipi_it::Inf<double>(),parent_deadline);
 struct RestoreRefineDeadline {
  BenBound & solver;
  const DCRDeadline * previous;
  ~RestoreRefineDeadline() { solver.setDeadline(previous); }
 } restore_refine_deadline{*this,parent_deadline};
 if(max_seconds > 0) setDeadline(&tranche);
 try {
 const auto refine_start = ( f_log || max_seconds > 0 ) ?
  ProfileClock::now() : ProfileClock::time_point{};
 const OFValue lb_before = get_lb();
 const char * reason = "iteration_limit";
 const bool search_pair=!cutoff_only && path_pair_legal();
 int splits = 0;
 if( f_log )
  ++f_profile.refine_calls;
 auto cmp = []( const BoundInterval & x , const BoundInterval & y ) {
  return( x.lb > y.lb );
  };
 auto & Q = v_bound_intervals;
 int interval_solves = 0;
 auto push = [ & ]( double a , double b ) {
  auto interval=certify_interval(a,b);
  ++interval_solves;
  Q.push_back(std::move(interval));
  std::push_heap( Q.begin() , Q.end() , cmp );
  };

 if( Q.empty() ) {
  const double L = std::max( {f_flow.rate , f_flow.burst / f_flow.deadline,
   static_cast<SingleFlowDCRBlock *>(f_Block)->get_MTU()/f_flow.deadline} );
  double U = L;
  for( const auto & l : v_links )
   U = std::max( U , double( l.capacity ) );
  push( L , U );
  }

 // A probe can improve the verified UB, so refresh the target afterwards.
 OFValue target = f_UpCutOff;
 auto update_target = [ & ]() {
  target = f_UpCutOff;
  if( ! cutoff_only ) {
   const OFValue ub = get_ub();
   if( std::isfinite( ub ) )
    target = std::min( target , ub - std::max( f_AbsAcc ,
     f_RelAcc * std::max( OFValue( 1 ) , std::abs( ub ) ) ) );
   }
  };
 double last_probe = branch_result().rmin;
 double probe_seconds = 0;
 auto probe_pair = [ & ]() {
  const double candidate = Q.front().a;
  if( candidate != last_probe ) {
   const auto probe_start = f_log ? ProfileClock::now() : ProfileClock::time_point{};
   // The interval bound concerns a relaxed burst term. It is not a
   // certificate for this original-flow point; use no external bound.
   evaluate_branch_candidate( candidate , -SMSpp_di_unipi_it::Inf<OFValue>() );
   invalidate_solution_cache();
   last_probe = candidate;
   if( f_log ) {
    ++f_profile.probes;
    const double elapsed = profile_seconds( probe_start );
    probe_seconds += elapsed;
    f_profile.probe_seconds += elapsed;
    const auto & pair = branch_result();
    *f_log << "[prepare_branch] solver=" << this << " run=" << f_compute_id
           << " source=refined_master rmin=" << pair.rmin
           << " value=" << pair.value << " available=" << pair.available
           << " equal=" << ( pair.available && pair.plus == pair.minus )
           << " found=" << ( pair.available && pair.plus != pair.minus ) << '\n';
    }
   }
  const auto & pair = branch_result();
  if( ! pair.available || pair.rmin != candidate || pair.plus == pair.minus )
   return false;
  v_branch_plus = pair.plus;
  v_branch_minus = pair.minus;
  return has_usable_path_pair();
  };
 const int remaining = cutoff_only ? f_refine_splits :
                       std::max(0,f_refine_splits-f_node_refine_splits);
 const int requested = max_splits >= 0 ? max_splits :
                       ( cutoff_only ? 16 : std::min(remaining,
                         get_dflt_int_par(intRefineSplits)) );
 int budget = std::min( requested , remaining );
 const int extended_budget = cutoff_only ?
  std::min( remaining , budget + 8 ) : budget;
 const double initial_lb = Q.front().lb;
 double previous_lb = initial_lb;
 int stalled = 0;
 for( int it = 0 ; ; ) {
  checkDeadline();
  const BoundInterval top = Q.front();
  // Publish the global certificate before evaluating a branching witness.
  // Its value is the minimum over all covering intervals, never the value
  // of the original-flow solve at this single candidate.
  f_cert = std::max( f_cert , top.lb );
  f_za = top.a;
  f_zstar = 0.5 * ( top.a + top.b );
  update_target();
  if( std::isfinite( target ) && ( get_lb() >= target ) ) {
   reason = "target_reached";
   break;
   }
  if( max_seconds > 0 && profile_seconds( refine_start ) >= max_seconds ) {
   reason = "time_budget";
   break;
   }
  if( top.stale ) {
   // A parent's certificate remains valid, but the child's restriction may
   // strengthen it without another split. Refresh only the weakest leaf;
   // keep the covering heap unchanged if the oracle fails or is interrupted.
   auto refreshed=certify_interval(top.a,top.b,top.cuts);
   const double lb = refreshed.lb;
   ++interval_solves;
   ++f_profile.interval_refreshes;
   if( std::isnan(lb) || lb == -SMSpp_di_unipi_it::Inf<OFValue>() ) {
    reason = "uncertified_interval";
    break;
   }
   std::pop_heap(Q.begin(),Q.end(),cmp);
   Q.back().lb = std::max(top.lb,lb);
   Q.back().stale = false;
   Q.back().cuts=std::move(refreshed.cuts);
   std::push_heap(Q.begin(),Q.end(),cmp);
   continue;
  }
  if( search_pair ) {
   const bool ready = probe_pair();
   update_target();
   if( std::isfinite( target ) && get_lb() >= target ) {
    reason = "target_reached";
    break;
    }
   if( ready ) {
    reason = "branch_pair_found";
    break;
    }
   }
  if( it >= budget ) break;
  if( ! cutoff_only && f_refine_stall > 0 && stalled >= f_refine_stall ) {
   reason = "stagnation";
   break;
  }
  if( top.b - top.a <= 1e-1 * f_RelAcc * top.b ) {
   reason = "interval_narrow";
   break;
   }
  const double m = top.a + 0.5 * ( top.b - top.a );
  if( m <= top.a || m >= top.b ) {
   reason = "interval_narrow";
   break;
   }
  // Prepare both children before replacing the covering parent. Immutable
  // cut chains retain every ancestor minorant, never a sibling's cuts.
  auto left=certify_interval(top.a,m,top.cuts);++interval_solves;
  auto right=certify_interval(m,top.b,top.cuts);++interval_solves;
  if(std::isnan(left.lb) || std::isnan(right.lb) ||
     left.lb==-SMSpp_di_unipi_it::Inf<double>() ||
     right.lb==-SMSpp_di_unipi_it::Inf<double>()) {
   reason="uncertified_child";break;
  }
  left.lb=std::max(left.lb,top.lb);right.lb=std::max(right.lb,top.lb);
  Q.reserve(Q.size()+1);
  std::pop_heap(Q.begin(),Q.end(),cmp);Q.pop_back();
  Q.push_back(std::move(left));std::push_heap(Q.begin(),Q.end(),cmp);
  Q.push_back(std::move(right));std::push_heap(Q.begin(),Q.end(),cmp);
  ++splits;
  if(!cutoff_only) ++f_node_refine_splits;
  ++it;
  const double next_lb = Q.front().lb;
  stalled = next_lb > previous_lb + 1e-12 * std::max(1.0,std::abs(previous_lb)) ? 0 : stalled+1;
  previous_lb = next_lb;
  // Give a nearly successful incumbent check eight more splits, only
  // while its certificate is improving. Proximity alone never prunes.
  if( cutoff_only && ( it + 1 == budget ) && budget < extended_budget ) {
   const double lb = Q.front().lb;
   if( std::isfinite( target ) && std::isfinite( lb ) && lb > initial_lb &&
       target - lb > 0 &&
       target - lb <= 1e-4 * std::max( 1.0 , std::abs( target ) ) )
    budget = extended_budget;
   }
  }

 f_cert = std::max( f_cert , Q.front().lb );          // valid: min over leaves
 f_za = Q.front().a;
 f_zstar = 0.5 * ( Q.front().a + Q.front().b );         // where the bound is lowest
 if( f_log ) {
  const double elapsed = profile_seconds( refine_start );
  // Probe time is accounted for separately in node_profile.
  f_profile.refine_seconds += std::max( 0.0 , elapsed - probe_seconds );
  f_profile.refine_splits += splits;
  *f_log << "[refine_profile] solver=" << this << " run=" << f_compute_id
         << " elapsed_s=" << elapsed << " probes_s=" << probe_seconds
         << " splits=" << splits
         << " interval_solves=" << interval_solves << " leaves=" << Q.size()
         << " phase=" << ( cutoff_only ? "before_benbound" :
                              ( max_splits >= 0 ? "before_branch" : "fallback" ) )
         << " max_s=" << max_seconds
         << " reason=" << reason << " target=" << target
         << " LB_before=" << lb_before << " LB=" << get_lb()
         << " a=" << Q.front().a << " b=" << Q.front().b << '\n';
  }
 } catch(const DCRDeadline::Expired &) {
  // Propagate the node deadline. A tranche timeout only ends refinement;
  // the last complete covering partition and its certificate remain valid.
  if(parent_deadline) parent_deadline->check();
  if(f_log) *f_log << "[refine_interrupted] run=" << f_compute_id
   << " reason=time_budget leaves=" << v_bound_intervals.size()
   << " LB=" << get_lb() << '\n';
 }
 }//end (SFDCRBRelaxationSolver::refine_lb )

/*--------------------------------------------------------------------------*/
/*------------------- End File SFDCRBRelaxationSolver.cpp ------------------*/
/*--------------------------------------------------------------------------*/
