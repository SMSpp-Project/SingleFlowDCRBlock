/*--------------------------------------------------------------------------*/
/*------------------------- File DCRPolishSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the *concrete* class DCRPolishSolver, which repairs the
 * point that a MultiFlowDCRBlock holds into a strictly feasible solution
 * with the same routing, with no optimization.
 *
 * \author Filippo Magi \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Filippo Magi, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __DCRPolishSolver
 #define __DCRPolishSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "Solver.h"

#include "DCRPrimal.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------------- CLASSES ----------------------------------*/
/*--------------------------------------------------------------------------*/

class MultiFlowDCRBlock;  // forward declaration of MultiFlowDCRBlock

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS DCRPolishSolver ---------------------------*/
/*--------------------------------------------------------------------------*/
/// repairs the point of a MultiFlowDCRBlock, with its routing fixed
/** DCRPolishSolver takes the point that a MultiFlowDCRBlock holds, i.e., the
 * routing x and the reserved rates r of each of its SingleFlowDCRBlock, and
 * turns it into a strictly feasible solution with the same routing, if it
 * can, by DCRPrimal::polish(): the routing is rounded and must be a path for
 * each flow, the rates of the arcs out of the path are set to 0, those on it
 * are brought within [ rho , U ], then lowered where the capacity of an arc
 * is exceeded and raised towards the deadline of a flow that misses it.
 * No optimization is done, and the routing is never changed.
 *
 * It is meant as the primal recovery of a Lagrangian heuristic [see
 * strRecoveryBSC of PrimalProximalHeur], whose convexified solution may have
 * the right routing but rates that miss the strict feasibility check by far
 * less than the accuracy of the Lagrangian Dual, e.g., a rate of 1e-4 on an
 * arc out of the path, left by the linearizations weighted next to nothing.
 *
 * Being a heuristic, compute() returns kLowPrecision when the point is
 * strictly feasible, as it is or once repaired, and kNotRepaired otherwise
 * (the routing is not a path, or the capacities and the deadlines cannot be
 * all met by changing the rates), which proves nothing about the problem.
 * After kLowPrecision, get_var_solution() writes the repaired rates into the
 * SingleFlowDCRBlock, the auxiliary Variable included (r_min the minimum of
 * the rates on the path, theta[ a ] = MTU / r[ a ] on it and 0 out of it,
 * theta_min = FlowBursts / r_min), the routing being left as it is but for
 * a binary Variable that is not fixed and not integral, which is rounded;
 * get_ub() gives its cost, and get_lb() no bound. The Modification of the
 * Block are ignored, since every compute() reads the point anew.
 *
 * dblMaxTime is kept, as it is asked of any Solver, but compute() does not
 * check it, the repair taking a time linear in the number of arcs and
 * flows; yet, a Solver that sets that time aside for it (as
 * PrimalProximalHeur does for its final recovery, keeping half of its own
 * time when the recovery has no limit) should be given a small one. */

class DCRPolishSolver : public Solver
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
 /// the return value of compute() when the point cannot be repaired

 enum dcr_polish_status {
  kNotRepaired = sol_type::kLastSolverError  ///< no strictly feasible point
  };

/*--------------------------------------------------------------------------*/
/*------------- CONSTRUCTING AND DESTRUCTING DCRPolishSolver ---------------*/
/*--------------------------------------------------------------------------*/

 DCRPolishSolver( void ) : Solver() {}

 ~DCRPolishSolver() override = default;

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
 /// set the MultiFlowDCRBlock, throwing if it is not one

 void set_Block( Block * block ) override;

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/
 /// checks the point of the Block and repairs it if need be

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR HANDLING THE PARAMETERS -----------------*/
/*--------------------------------------------------------------------------*/
 /// set dblMaxTime, the only parameter kept

 void set_par( idx_type par , double value ) override {
  if( par == dblMaxTime )
   f_max_time = value;
  else
   Solver::set_par( par , value );
  }

 using Solver::set_par;

 /// get dblMaxTime, the only parameter kept

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  if( par == dblMaxTime )
   return( f_max_time );
  return( Solver::get_dbl_par( par ) );
  }

 using Solver::get_dbl_par;

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
 /// no lower bound: the Solver is a heuristic

 OFValue get_lb( void ) override { return( - Inf< OFValue >() ); }

 /// the cost of the repaired point, or +Inf without one

 OFValue get_ub( void ) override { return( f_value ); }

 /// whether the last compute() has given a strictly feasible point

 bool has_var_solution( void ) override { return( f_has ); }

 /// writes the repaired point into the SingleFlowDCRBlock

 void get_var_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR HANDLING Modification -------------------*/
/*--------------------------------------------------------------------------*/
 /// the Modification are of no use: every compute() reads the point anew

 void add_Modification( sp_Mod & mod ) override {}

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 MultiFlowDCRBlock * f_MFB = nullptr;  ///< the Block, if a MultiFlowDCRBlock

 std::vector< SingleFlowDCRBlock * > v_flows;  ///< its flows, in order

 DCRPrimal::Point f_point;  ///< the repaired point of the last compute()

 bool f_has = false;  ///< whether f_point is a strictly feasible point

 OFValue f_value = Inf< OFValue >();  ///< the cost of f_point

 double f_max_time = Inf< double >();  ///< dblMaxTime

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( DCRPolishSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* DCRPolishSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File DCRPolishSolver.h ------------------------*/
/*--------------------------------------------------------------------------*/
