#include "SingleFlowDCRBlock.h"

#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>

using namespace SMSpp_di_unipi_it;

static void same( const std::vector< double > & actual ,
                  const std::vector< double > & expected )
{
 if( actual.size() != expected.size() )
  throw( std::runtime_error( "combination changed solution shape" ) );
 for( unsigned i = 0 ; i < actual.size() ; ++i )
  if( std::abs( actual[ i ] - expected[ i ] ) > 1e-12 )
   throw( std::runtime_error( "incorrect linear combination" ) );
}

int main()
{
 DCRSolution a , b;
 a.set_x( { 1 , 1 , 0 , 0 } ); a.set_r( { 2 , 4 , 0 , 0 } );
 b.set_x( { 0 , 0 , 1 , 1 } ); b.set_r( { 0 , 0 , 6 , 8 } );
 std::unique_ptr< DCRSolution > mix( a.scale( .75 ) );
 mix->sum( & b , .25 );
 same( mix->get_x() , { .75 , .75 , .25 , .25 } );
 same( mix->get_r() , { 1.5 , 3 , 1.5 , 2 } );
 // Aggregated columns can be aggregated again by the Bundle's pool.
 std::unique_ptr< DCRSolution > nested( mix->scale( .5 ) );
 nested->sum( & a , .5 );
 same( nested->get_x() , { .875 , .875 , .125 , .125 } );
 same( nested->get_r() , { 1.75 , 3.5 , .75 , 1 } );
 // A zero-weight path must introduce no routing arcs.
 std::unique_ptr< DCRSolution > zero( a.scale( 0 ) );
 zero->sum( & b , 0 );
 same( zero->get_x() , { 0 , 0 , 0 , 0 } );
 same( zero->get_r() , { 0 , 0 , 0 , 0 } );
 same( a.get_x() , { 1 , 1 , 0 , 0 } );
 DCRSolution routing;
 routing.set_x( { 1 , 0 } );
 std::unique_ptr< DCRSolution > partial( routing.scale( .25 ) );
 same( partial->get_x() , { .25 , 0 } );
 same( partial->get_r() , {} );
 std::cout << "DCRSolution weighted routing/rates: OK\n";
}
