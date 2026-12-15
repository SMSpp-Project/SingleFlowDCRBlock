/*--------------------------------------------------------------------------*/
/*------------------------ File DCRPolishSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the DCRPolishSolver class.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "DCRPolishSolver.h"

#include "MultiFlowDCRBlock.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = Block::Index;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

// register DCRPolishSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( DCRPolishSolver );

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS OF DCRPolishSolver --------------------------*/
/*--------------------------------------------------------------------------*/

void DCRPolishSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 f_MFB = nullptr;
 v_flows.clear();
 f_has = false;
 f_value = Inf< OFValue >();

 if( block ) {
  f_MFB = dynamic_cast< MultiFlowDCRBlock * >( block );
  if( ! f_MFB )
   throw( std::invalid_argument(
		 "DCRPolishSolver::set_Block: not a MultiFlowDCRBlock" ) );
  }

 Solver::set_Block( block );  // attach to the new Block

 if( ! f_MFB )
  return;

 for( auto sb : f_MFB->get_nested_Blocks() ) {
  const auto flow = dynamic_cast< SingleFlowDCRBlock * >( sb );
  if( ! flow )
   throw( std::invalid_argument( "DCRPolishSolver::set_Block: a sub-Block "
				 "is not a SingleFlowDCRBlock" ) );
  v_flows.push_back( flow );
  }
 }  // end( DCRPolishSolver::set_Block )

/*--------------------------------------------------------------------------*/

int DCRPolishSolver::compute( bool changedvars )
{
 if( ! f_MFB )
  throw( std::logic_error( "DCRPolishSolver::compute: no Block" ) );

 lock();  // lock the Solver mutex

 const bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->read_lock() ) ) {
  unlock();
  return( kBlockLocked );
  }

 // the point the Block holds
 DCRPrimal::Point point;
 for( auto flow : v_flows ) {
  point.x.emplace_back( flow->get_NArcs() );
  point.r.emplace_back( flow->get_NArcs() );
  flow->get_x( point.x.back().begin() );
  flow->get_r( point.r.back().begin() );
  }

 // strictly feasible as it is, or once repaired, the routing unchanged
 f_has = DCRPrimal::polish( v_flows , & f_MFB->get_U() , point );
 if( f_has ) {
  f_value = double( DCRPrimal::cost( v_flows , point ) );
  f_point = std::move( point );
  }
 else
  f_value = Inf< OFValue >();

 if( ! owned )
  f_Block->read_unlock();

 unlock();  // unlock the Solver mutex

 return( f_has ? int( kLowPrecision ) : int( kNotRepaired ) );

 }  // end( DCRPolishSolver::compute )

/*--------------------------------------------------------------------------*/

void DCRPolishSolver::get_var_solution( Configuration * solc )
{
 if( ! f_has )
  return;

 for( Index k = 0 ; k < v_flows.size() ; ++k ) {
  const auto flow = v_flows[ k ];
  const auto & x = f_point.x[ k ];
  const auto & r = f_point.r[ k ];

  // the routing is that of the Block, but for a binary Variable that is
  // neither fixed nor integral, which DCRPrimal::polish() has rounded
  for( Index a = 0 ; a < x.size() ; ++a ) {
   const auto xa = flow->i2p_x( a );
   if( ( ! xa->is_fixed() ) && ( xa->get_value() != x[ a ] ) )
    flow->set_x( a , x[ a ] );
   }

  flow->set_r( r.begin() );

  // the auxiliary Variable consistent with the rates on the path
  double r_min = Inf< double >();
  for( Index a = 0 ; a < x.size() ; ++a )
   if( x[ a ] == 1 ) {
    r_min = std::min( r_min , r[ a ] );
    flow->set_theta( a , flow->get_MTU() / r[ a ] );
    }
   else
    flow->set_theta( a , 0 );

  if( std::isfinite( r_min ) ) {
   flow->set_rmin( r_min );
   flow->set_theta_min( flow->get_FlowBurst() / r_min );
   }
  }
 }  // end( DCRPolishSolver::get_var_solution )

/*--------------------------------------------------------------------------*/
/*---------------------- End File DCRPolishSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
