/*--------------------------------------------------------------------------*/
/*--------------------- File SingleFlowDCRBlock.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the SingleFlowDCRBlock class.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "SingleFlowDCRBlock.h"

#include "DCR.h"

#include "DCR_SPT.h"

#include <iomanip>
#include <numeric>
#include <unordered_map>

/*--------------------------------------------------------------------------*/
/*--------------------------------- MACROS ---------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef NDEBUG
 #define CHECK_DS 0
 /* Perform long and costly checks that the data structures representing the
  * abstract and the physical representation agree. */
#else
 #define CHECK_DS 0
 // never change this
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- TYPES -----------------------------------*/
/*--------------------------------------------------------------------------*/

using Index = Block::Index;
using c_Index = Block::c_Index;

using Range = Block::Range;
using c_Range = Block::c_Range;

using Subset = Block::Subset;
using c_Subset = Block::c_Subset;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static constexpr auto dNAN = std::numeric_limits< double >::quiet_NaN();

// the "P/C" (Perspective Cuts) formulation of the burst-delay terms
static constexpr unsigned char PCuts = 1;

// the "SOCP" (rotated cones) formulation of the burst-delay terms
static constexpr unsigned char SOCP = 2;

// Objective positions can change when a Lagrangian solver adds routing
// terms. Map physical rate costs by Variable identity in both directions.
static void set_rate_costs( LinearFunction * function ,
                            std::vector< ColVariable > & rates ,
                            std::vector< double > values ,
                            Block::Subset arcs , ModParam issueMod )
{
 for( std::size_t k = 0 ; k < arcs.size() ; ++k ) {
  const auto arc = arcs[ k ];
  auto pos = arc;
  if( pos >= function->get_num_active_var() ||
      function->get_active_var( pos ) != & rates[ arc ] )
   pos = function->is_active( & rates[ arc ] );
  if( pos >= function->get_num_active_var() ) {
   pos = function->get_num_active_var();
   function->add_variable( & rates[ arc ] , values[ k ] , issueMod );
   }
  arcs[ k ] = pos;
  }
 function->modify_coefficients( std::move( values ) , std::move( arcs ) ,
                                false , issueMod );
}

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

// in the DIMACS format, comment lines start with 'c'

static std::istream & eatDMXcomments( std::istream & is )
{
 for( ; ; ) {
  is >> std::ws; // skip whitespaces
  if( is.peek() == is.widen( 'c' ) )
   // a comment: skip the rest of line and move to next
   is.ignore( std::numeric_limits< std::streamsize >::max() ,
              is.widen( '\n' ) );
  else
   break;
  }

 return( is );
 }

/*--------------------------------------------------------------------------*/

static void print_UB( std::ostream & os , double ub )
{
 if( ub == Inf< double >() )
  os << "+Inf";
 else
  os << ub;
 }

/*--------------------------------------------------------------------------*/

static double read_UB( std::istream & iStrm )
{
 iStrm >> eatcomments;
 int c = iStrm.peek();
 if( ! iStrm )
  throw( std::invalid_argument( "error reading the input stream" ) );

 if( ( c != 'I' ) && ( c != 'i' ) ) {
  double res;
  iStrm >> res;
  if( ! iStrm )
   throw( std::invalid_argument( "error reading the input stream" ) );
  return( res );
  }

 do {
  c = iStrm.get();
  c = iStrm.peek();
  if( ! iStrm )
   throw( std::invalid_argument( "error reading the input stream" ) );

  } while( ( c != iStrm.widen( ' ' ) ) && ( c != iStrm.widen( '\n' ) ) &&
          ( c != iStrm.widen( '\t' ) ) );

 return( Inf< double >() );
 }

/*--------------------------------------------------------------------------*/
// returns the number of elements where two vectors differ

template < class It , class Jt >
static Index countdiff( It beg , It end , Jt cmp )
{
 Index ndiff = 0;
 for( ; beg != end ; )
  if( *( beg++ ) != *( cmp++ ) )
   ndiff++;

 return( ndiff );
 }

/*--------------------------------------------------------------------------*/
// returns true if two vectors differ, one of them being given as a base
// vector and a subset of indices

template < typename T , class It >
static bool is_equal( std::vector< T > & vec , c_Subset & nms , It cmp ,
                      Index n_max )
{
 for( auto nm : nms ) {
  if( nm >= n_max )
   throw( std::invalid_argument( "invalid name in nms" ) );
  if( vec[ nm ] != *( cmp++ ) )
   return( false );
  }

 return( true );
 }

/*--------------------------------------------------------------------------*/
// returns the number of elements where two vectors differ, one of them
// being given as a base vector and a subset of indices

template < typename T , class It >
static Index countdiff( std::vector< T > & vec , c_Subset & nms , It cmp ,
                        Index n_max )
{
 Index ndiff = 0;
 for( auto nm : nms ) {
  if( nm >= n_max )
   throw( std::invalid_argument( "invalid name in nms" ) );
  if( vec[ nm ] != *( cmp++ ) )
   ndiff++;
  }

 return( ndiff );
 }

/*--------------------------------------------------------------------------*/
// copys one vector to a given subset of another

template < typename T , class It >
static void copyidx( std::vector< T > & vec , c_Subset & nms , It cpy )
{
 for( auto nm : nms )
  vec[ nm ] = *( cpy++ );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register SingleFlowDCRBlock to the Block factory

SMSpp_insert_in_factory_cpp_1( SingleFlowDCRBlock );

// register DCRSolution to the Solution factory

SMSpp_insert_in_factory_cpp_0( DCRSolution );

// register SingleFlowDCRBlockChange to the Change factory

SMSpp_insert_in_factory_cpp_0( SingleFlowDCRBlockChange );

/*--------------------------------------------------------------------------*/
/*--------------------------- METHODS OF SingleFlowDCRBlock ----------------*/
/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::load( Index n , Index m , c_Subset & pSn ,
                               c_Subset & pEn , c_Vec_double & pU ,
                               c_Vec_double & pC , c_Vec_double & pNodeDelays ,
                               c_Vec_double & pLinkDelays ,
                               c_double pFlowBursts , c_double pFlowDeadlines ,
                               c_double pMTU , c_double prho )
{
 // sanity checks - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( pSn.size() < m )
  throw( std::invalid_argument( "pSn too small" ) );

 if( pEn.size() < m )
  throw( std::invalid_argument( "pEn too small" ) );

 if( ( pC.size() > 0 ) && ( pC.size() < m ) )
  throw( std::invalid_argument( "pC nonempty but too small" ) );

 if( ( pU.size() > 0 ) && ( pU.size() < m ) )
  throw( std::invalid_argument( "pU nonempty but too small" ) );

 /*
 if( ( pB.size() > 0 ) && ( pB.size() < n ) )
  throw( std::invalid_argument( "pB nonempty but too small" ) );
  */

 if( ( pNodeDelays.size() > 0 ) && ( pNodeDelays.size() < n ) )
  throw( std::invalid_argument( "pNodeDelays nonempty but too small" ) );

 if( ( pLinkDelays.size() > 0 ) && ( pLinkDelays.size() < m ) )
  throw( std::invalid_argument( "pLinkDelays nonempty but too small" ) );

 // erase previous instance, if any- - - - - - - - - - - - - - - - - - - - - -

 if( MaxNNodes || get_MaxNArcs() )
  guts_of_destructor();

 // copy over problem data - - - - - - - - - - - - - - - - - - - - - - - - - -

 NNodes = n;
 NArcs = m;
 MaxNNodes = NNodes;
 c_Index MaxNArcs = NArcs;

 SN.resize( MaxNArcs );
 if( std::any_of( pSn.begin() , pSn.begin() + m , [ n ]( c_Index sn ) {
      return( ( sn < 1 ) || ( sn > n ) );
     } ) )
  throw( std::invalid_argument( "wrong starting node" ) );
 std::copy( pSn.begin() , pSn.begin() + m , SN.begin() );

 EN.resize( MaxNArcs );
 if( std::any_of( pEn.begin() , pEn.begin() + m , [ n ]( c_Index en ) {
      return( ( en < 1 ) || ( en > n ) );
     } ) )
  throw( std::invalid_argument( "wrong ending node" ) );
 std::copy( pEn.begin() , pEn.begin() + m , EN.begin() );

 if( pC.empty() )
  C.assign( MaxNArcs , 0 );
 else {
  C.resize( MaxNArcs );
  std::copy( pC.begin() , pC.begin() + m , C.begin() );
  }

 // an empty vector stands for all its entries at their default value, and
 // it has no m (or n) entries to look at
 if( ( ! pU.empty() ) &&
     std::any_of( pU.begin() , pU.begin() + m ,
                  []( c_double ui ) { return( ui < Inf< double >() ); } ) ) {
  U.resize( MaxNArcs );
  std::copy( pU.begin() , pU.begin() + m , U.begin() );
  }
 else
  U.clear();

 if( ( ! pNodeDelays.empty() ) &&
     std::any_of( pNodeDelays.begin() , pNodeDelays.begin() + n ,
                  []( c_double NodeDelaysi ) {
                   return( NodeDelaysi < Inf< double >() );
                  } ) ) {
  NodeDelays.resize( MaxNNodes );
  std::copy( pNodeDelays.begin() , pNodeDelays.begin() + n ,
             NodeDelays.begin() );
  }
 else
  NodeDelays.clear();

 if( ( ! pLinkDelays.empty() ) &&
     std::any_of( pLinkDelays.begin() , pLinkDelays.begin() + m ,
                  []( c_double LinkDelaysi ) {
                   return( LinkDelaysi < Inf< double >() );
                  } ) ) {
  LinkDelays.resize( MaxNArcs );
  std::copy( pLinkDelays.begin() , pLinkDelays.begin() + m ,
             LinkDelays.begin() );
  }
 else
  LinkDelays.clear();

 FlowBursts = pFlowBursts;
 FlowDeadlines = pFlowDeadlines;
 MTU = pMTU;
 rho = prho;

 // allocate flow variables - - - - - - - - - - - - - - - - - - - - - - - - -

 generate_abstract_variables();

 // the arcs whose cost is infinite have to be closed
 // in addition the cost has to be set to 0 - - - - - - - - - - - - - - - - -

 for( Index j = 0 ; j < C.size() ; ++j )
  if( C[ j ] >= Inf< double >() ) {
   close_arc( j , eNoMod , eNoMod );
   C[ j ] = 0;
  }

 // throw Modification- - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // note: this is a NBModification, the "nuclear option"

 if( anyone_there() )
  add_Modification( std::make_shared< NBModification >( this ) );

 } // end( SingleFlowDCRBlock::load( memory ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::load( std::istream & input , char frmt )
{
 // erase previous instance, if any- - - - - - - - - - - - - - - - - - - - - -

 if( MaxNNodes || get_MaxNArcs() )
  guts_of_destructor();

 // read first non-comment line - - - - - - - - - - - - - - - - - - - - - - -

 char c;
 if( ! ( input >> eatDMXcomments >> c ) )
  throw( std::invalid_argument( "error reading the input stream" ) );

 if( c != 'p' )
  throw( std::invalid_argument( "format error in the input stream" ) );

 input >> eatDMXcomments;
 input.ignore( 3 , ' ' ); // skip "min"

 if( ! ( input >> eatDMXcomments >> NNodes ) )
  throw( std::invalid_argument( "LoadDMX: error reading number of nodes" ) );

 Index tm;
 if( ! ( input >> eatDMXcomments >> NArcs ) )
  throw( std::invalid_argument( "LoadDMX: error reading number of arcs" ) );

 // allocate memory - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 SN.resize( NArcs );
 EN.resize( NArcs );
 C.assign( NArcs , 0 );
 U.assign( NArcs , Inf< double >() );
 B.assign( NNodes , 0 );

 // read problem data - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 Index i = 0;      // arc counter
 int jdeficit = 0; // deficit counter
 for( ; ; ) {
  if( ! ( input >> eatDMXcomments >> c ) ) // read next descriptor
   break;                                 // if none, end

  switch( c ) {
  case( 'n' ): // description of a node
   Index j;
   if( ! ( input >> j ) )
    throw( std::invalid_argument( "error reading node name" ) );

   if( ( j < 1 ) || ( j > NNodes ) )
    throw( std::invalid_argument( "invalid node name" ) );

   double Dfctj;
   if( ! ( input >> Dfctj ) )
    throw( std::invalid_argument( "error reading deficit" ) );

   B[ j - 1 ] = -Dfctj;

   if( jdeficit > 1 )
    throw( std::invalid_argument( "too many deficits" ) );

   jdeficit++;
   break;

  case( 'a' ): // description of an arc
   if( i == NArcs )
    throw( std::invalid_argument( "too many arc descriptors" ) );

   if( ! ( input >> SN[ i ] ) )
    throw( std::invalid_argument( "error reading start node" ) );

   if( ( SN[ i ] < 1 ) || ( SN[ i ] > NNodes ) )
    throw( std::invalid_argument( "invalid start node" ) );

   if( ! ( input >> EN[ i ] ) )
    throw( std::invalid_argument( "error reading end node" ) );

   if( ( EN[ i ] < 1 ) || ( EN[ i ] > NNodes ) )
    throw( std::invalid_argument( "LoadDMX: invalid end node" ) );

   if( SN[ i ] == EN[ i ] )
    throw( std::invalid_argument( "self-loops not permitted" ) );

   double LB;
   if( ! ( input >> LB ) )
    throw( std::invalid_argument( "error reading lower bound" ) );

   U[ i ] = read_UB( input );

   if( ! ( input >> C[ i ] ) )
    throw( std::invalid_argument( "error reading arc cost" ) );

   if( U[ i ] < LB )
    throw( std::invalid_argument( "lower bound > upper bound" ) );

   i++;
   break;

  default: // invalid code- - - - - - - - - - - - - - - - - - - - - - - - -
   throw( std::invalid_argument( "invalid DMX code" ) );

   } // end( switch( c ) )
  } // end( for( ever ) )

 if( i < NArcs )
  throw( std::invalid_argument( "too few arc descriptors" ) );

 f_cond_lower = dNAN; // reset conditional bounds

 // simplify out the deta structures- - - - - - - - - - - - - - - - - - - - -

 if( std::all_of( B.begin() , B.end() ,
                  []( c_double bi ) { return( bi == 0 ); } ) )
  B.clear();

 if( std::all_of( U.begin() , U.end() ,
                  []( c_double ui ) { return( ui == Inf< double >() ); } ) )
  U.clear();

 // allocate flow variables - - - - - - - - - - - - - - - - - - - - - - - - -

 generate_abstract_variables();

 // the arcs whose cost is infinite have to be closed
 // in addition the cost has to be set to 0 - - - - - - - - - - - - - - - - -

 for( Index j = 0 ; j < C.size() ; ++j )
  if( C[ j ] >= Inf< double >() ) {
   close_arc( j , eNoMod , eNoMod );
   C[ j ] = 0;
  }

 // issue Modification- - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // note: this is a NBModification, the "nuclear option"

 if( anyone_there() )
  add_Modification( std::make_shared< NBModification >( this ) );

 } // end( SingleFlowDCRBlock::load( istream ) )

/*--------------------------------------------------------------------------*/

// reads, in order, the NNodes node delays, the NArcs link delays, the flow
// burst, the flow deadline, the MTU and rho, completing an already-loaded
// "plain MCF" instance with the DCR-specific parameters [see the .h]

void SingleFlowDCRBlock::load_dcr( std::istream & inFile , Index NNodes ,
                                   Index NArcs )
{
 NodeDelays.resize( NNodes );
 LinkDelays.resize( NArcs );

 Index i , j;
 // the node delays
 for( i = 0 ; i < NNodes ; i++ )
  if( ! ( inFile >> NodeDelays[ i ] ) )
   throw( std::invalid_argument( "error reading node delays" ) );

 // the link delays
 for( j = 0 ; j < NArcs ; j++ )
  if( ! ( inFile >> LinkDelays[ j ] ) )
   throw( std::invalid_argument( "error reading link delays" ) );

 // the burst and the deadline of the flow
 if( ! ( inFile >> FlowBursts ) )
  throw( std::invalid_argument( "error reading flow bursts" ) );

 if( ! ( inFile >> FlowDeadlines ) )
  throw( std::invalid_argument( "error reading flow deadlines" ) );

 //read MTU;
 if( ! ( inFile >> MTU ) )
  throw( std::invalid_argument( "error reading MTU" ) );

 //read rho;
 if( ! ( inFile >> rho ) )
  throw( std::invalid_argument( "error reading rho" ) );

 //inFile.close();
 //delete [] Name;

 } // end SingleFlowDCRBlock::load_dcr( const char *const FN , int NNodes, int
// NArcs )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::deserialize( const netCDF::NcGroup & group )
{
 // erase previous instance, if any- - - - - - - - - - - - - - - - - - - - - -

 if( MaxNNodes || get_MaxNArcs() )
  guts_of_destructor();

 // read problem data- - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 netCDF::NcDim nn = group.getDim( "NNodes" );
 if( nn.isNull() )
  throw( std::logic_error( "NNodes dimension is required" ) );
 NNodes = nn.getSize();

 netCDF::NcDim na = group.getDim( "NArcs" );
 if( na.isNull() )
  throw( std::logic_error( "NArcs dimension is required" ) );
 NArcs = na.getSize();

 MaxNNodes = NNodes;
 Index MaxNArcs = NArcs;

 ::deserialize( group , FlowBursts , "FlowBursts" );
 ::deserialize( group , FlowDeadlines , "FlowDeadlines" );
 ::deserialize( group , MTU , "MTU" );
 ::deserialize( group , rho , "rho" );

 netCDF::NcVar sn = group.getVar( "SN" );
 if( sn.isNull() )
  throw( std::logic_error( "Starting Nodes not found" ) );

 SN.resize( MaxNArcs );

 sn.getVar( SN.data() );

 netCDF::NcVar en = group.getVar( "EN" );
 if( en.isNull() )
  throw( std::logic_error( "Ending Nodes not found" ) );

 EN.resize( MaxNArcs );
 en.getVar( EN.data() );

 netCDF::NcVar cst = group.getVar( "C" );
 if( ! cst.isNull() ) {
  C.resize( MaxNArcs );
  cst.getVar( C.data() );
  }
 else
  C.assign( MaxNArcs , 0 );

 netCDF::NcVar cap = group.getVar( "U" );
 if( ! cap.isNull() ) {
  U.resize( MaxNArcs );
  cap.getVar( U.data() );
  if( std::all_of( U.begin() , U.begin() + NArcs ,
                   []( c_double ui ) { return( ui == Inf< double >() ); } ) )
   U.clear();
  }

 netCDF::NcVar dfc = group.getVar( "B" );
 if( ! dfc.isNull() ) {
  B.resize( MaxNNodes );
  std::vector< size_t > countn = { NNodes };
  dfc.getVar( B.data() );
  if( std::all_of( B.begin() , B.begin() + NNodes ,
                   []( c_double bi ) { return( bi == 0 ); } ) )
   B.clear();
  }

 netCDF::NcVar ldelays = group.getVar( "LinkDelays" );
 if( ! ldelays.isNull() ) {
  LinkDelays.resize( MaxNArcs );
  std::vector< size_t > countn = { NArcs };
  ldelays.getVar( LinkDelays.data() );
  if( std::all_of( LinkDelays.begin() , LinkDelays.begin() + NArcs ,
                   []( c_double ldi ) { return( ldi == 0 ); } ) )
   LinkDelays.clear();
  }

 netCDF::NcVar ndelays = group.getVar( "NodeDelays" );
 if( ! ndelays.isNull() ) {
  NodeDelays.resize( MaxNNodes );
  std::vector< size_t > countn = { NNodes };
  ndelays.getVar( NodeDelays.data() );
  if( std::all_of( NodeDelays.begin() , NodeDelays.begin() + NNodes ,
                   []( c_double ndi ) { return( ndi == 0 ); } ) )
   NodeDelays.clear();
  }

 f_cond_lower = dNAN; // reset conditional bounds

 // allocate flow variables - - - - - - - - - - - - - - - - - - - - - - - - -

 generate_abstract_variables();

 // the arcs whose cost is infinite have to be closed
 // in addition the cost has to be set to 0 - - - - - - - - - - - - - - - - -

 for( Index j = 0 ; j < C.size() ; ++j )
  if( C[ j ] >= Inf< double >() ) {
   close_arc( j , eNoMod , eNoMod );
   C[ j ] = 0;
  }

 // call the method of Block- - - - - - - - - - - - - - - - - - - - - - - - -
 // inside this the NBModification, the "nuclear option",  is issued

 Block::deserialize( group );

 // Exported PPH subproblems include the linear routing part of the
 // objective. Ignoring XCost silently replays a different optimization.
 auto xcost=group.getVar("XCost");
 if(!xcost.isNull()) {
  if(xcost.getDimCount()!=1 || xcost.getDim(0).getSize()!=NArcs)
   throw std::invalid_argument("XCost must have NArcs entries");
  Vec_double coefficients(NArcs);xcost.getVar(coefficients.data());
  generate_objective();
  for(Index a=0;a<NArcs;++a) {
   if(!std::isfinite(coefficients[a])) throw std::invalid_argument("nonfinite XCost");
   if(coefficients[a]!=0) get_lfo()->add_variable(&x[a],coefficients[a]);
  }
 }

 } // end( SingleFlowDCRBlock::deserialize )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::generate_abstract_variables( Configuration * stvv )
{
 if( AR & HasVar ) // the variables are there already
  return;          // nothing to do

 if( HasStaticX() ) {
  // the binary routing variables X[ i , j ], one per arc- - - - - - - - - -
  x.resize( get_NArcs() );
  for( auto & var : x ) {
   var.set_type( ColVariable::kBinary );
   //var.set_type( ColVariable::kNonNegative );
   }

  add_static_variable( x );

  // the continuous reserved-rate variables R[ i , j ], one per arc - - - - -
  r.resize( get_NArcs() );
  for( auto & var : r )
   var.set_type( ColVariable::kNonNegative );

  add_static_variable( r );

  // the continuous per-arc burst-delay variables Theta[ i , j ] - - - - - -
  theta.resize( get_NArcs() );
  for( auto & var : theta )
   var.set_type( ColVariable::kNonNegative );

  add_static_variable( theta );

  }

 // the aggregate minimum reserved rate r_min and its burst-delay term
 // theta_min, not indexed over arcs - - - - - - - - - - - - - - - - - - -

 r_min.set_type( ColVariable::kNonNegative );

 add_static_variable( r_min );

 theta_min.set_type( ColVariable::kNonNegative );

 add_static_variable( theta_min );

 // Append to preserve the positions of all pre-existing variable groups.
 // Flow balance alone also admits disconnected circulations. Node orders
 // exclude every selected directed cycle, including self loops. Together
 // with binary unit flow this describes one simple source-to-sink path.
 path_order.resize( get_NNodes() );
 for( auto & var : path_order )
  var.set_type( ColVariable::kNonNegative );
 add_static_variable( path_order , "path_order" );

 AR |= HasVar;

 } // end( SingleFlowDCRBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

/* This method implements the "P/C" (Perspective Cuts) alternative to the
 * rotated-cone constraints cone_cnst and cone_min_cnst [see
 * generate_abstract_constraints()]. Rather than the (convex but nonlinear)
 * hyperbolic terms MTU * X[i,j]^2 / R[i,j] and FlowBursts / R_min, it looks
 * at the *current* value of the (x, r, theta) and (r_min, theta_min)
 * Variable and, whenever the corresponding cone is violated by more than a
 * tolerance, adds to PC_cuts (respectively, PC_cuts_min) the linear cut
 * obtained by taking the first-order Taylor expansion of the hyperbolic
 * term around the current point: since the term is convex (for X binary),
 * any such tangent cut is globally valid. This is essentially a lazy outer
 * linearization of the two rotated cones, to be used within a cutting-plane
 * scheme on the (cheaper) "P/C" LP relaxation instead of solving the full
 * "SOCP" formulation directly. */

void SingleFlowDCRBlock::generate_dynamic_constraints( Configuration * stcc )
{
 // the cuts go to PC_cuts and PC_cuts_min, which are in the abstract
 // representation only if generate_abstract_constraints() has put them
 // there, i.e., with the P/C formulation (with the SOCP one the cone is
 // already exactly represented, and the cuts are just discarded)

 double tol = 1e-5; // threshold parameter for P/C separation
 double eps = 1e-4; // tolerance value to consider a binary variable

 // retrieve tol (the separation tolerance) and eps (the tolerance below
 // which a routing variable is considered to be "zero", and therefore no
 // cut is generated for the corresponding arc) from the Configuration - -
 auto extract_parameters = [ &tol , &eps ]( Configuration * c ) -> bool {
  if( auto tc = dynamic_cast< SimpleConfiguration< double > * >( c ) ) {
   tol = tc->f_value;
   return( true );
   }
  if( auto tc =
       dynamic_cast< SimpleConfiguration< std::pair< double , double > > * >(
        c ) ) {
   tol = tc->f_value.first;
   eps = tc->f_value.second;
   return( true );
   }
  return( false );
  };

 if( ( ! extract_parameters( stcc ) ) && f_BlockConfig )
  // if the given Configuration is not valid, try the one from the
  // BlockConfig
  extract_parameters( f_BlockConfig->f_dynamic_constraints_Configuration );

 // per-arc cuts: for every arc j whose routing variable is "active"
 // (x[j] > eps), check whether the current (x[j], r[j], theta[j]) point
 // violates theta[j] >= MTU * x[j]^2 / r[j] by more than tol; if so, add
 // the linearization of the RHS around the current point, i.e.
 //   theta[j] >= MTU * x[j]^2 / r[j]
 //             + ( 2 * MTU * x[j] / r[j] ) * ( x - x[j] )
 //             - ( MTU * x[j]^2 / r[j]^2 ) * ( r - r[j] )
 // rearranged as a "<=" linear constraint on (theta[j], x[j], r[j]) - - - -
 for( Index j = 0 ; j < get_NArcs() ; j++ ) {
  if( x[ j ].get_value() > eps ) {
   c_double xj = x[ j ].get_value();
   c_double rj = r[ j ].get_value();

   // a (near-)zero reserved rate on an arc the relaxation already deems
   // active is always a violation: Indicator_cnst_r2 (r[ j ] >= rho *
   // x[ j ]) guarantees a genuinely positive rate on every arc the flow
   // truly uses, so r[ j ] landing at (near) zero here means the cone is
   // violated by an unbounded amount, not that there is nothing to do.
   // Detect the violation on the true rj (so this case is never missed),
   // but linearize the cut around a safe reference point r0 instead of
   // dividing by (near) zero: MTU * x^2 / r is convex in ( x , r ) for
   // r > 0, so its tangent plane at ANY point with r0 > 0 -- not only at
   // the current one -- is still a valid global underestimator, hence a
   // valid cut, just possibly not as tight as it would be exactly at rj
   const bool violated = ( rj <= 1e-9 ) ||
    ( theta[ j ].get_value() < MTU * ( std::pow( xj , 2 ) / rj ) - tol );

   if( violated ) {
    c_double r0 = std::max( rj , rho );
    std::list< FRowConstraint > cut( 1 );
    LinearFunction::v_coeff_pair v_var;
    v_var.push_back( std::make_pair( &theta[ j ] , -1.0 ) );
    v_var.push_back( std::make_pair( &x[ j ] , MTU * 2 * xj / r0 ) );
    v_var.push_back( std::make_pair(
     &r[ j ] , -MTU * ( std::pow( xj , 2 ) / std::pow( r0 , 2 ) ) ) );
    LinearFunction * Funct = new LinearFunction( std::move( v_var ) );
    cut.front().set_lhs( -Inf< double >() );
    cut.front().set_rhs( 0 );
    cut.front().set_function( Funct );
    add_dynamic_constraints( PC_cuts , cut , eNoBlck );
    }
   }
  }

 // the aggregate cut: same as above, but for the single "source" cone
 // theta_min >= FlowBursts / r_min, linearized around the current
 // (theta_min, r_min) point- - - - - - - - - - - - - - - - - - - - - - - -
 // r_min defaults to its lower bound of 0 and is *never* pushed away from
 // it by anything other than this very cut (the only other constraint on
 // it, Indicator_cnst_rmin, is one-sided: r_min <= r[ j ] for the arcs the
 // flow uses); hence a (near-)zero r_min must always be treated as a
 // violation, on pain of theta_min -- and with it the whole FlowBursts /
 // r_min burst-delay term -- staying at 0 for the rest of the solve. As
 // for the per-arc cut above, detect the violation on the true value but
 // linearize around a safe reference point r0 (rho, the model's own
 // minimum guaranteed rate, which a genuinely active flow already
 // respects on every arc it uses) instead of dividing by (near) zero
 {
  c_double r_min_val = r_min.get_value();
  const bool violated = ( r_min_val <= 1e-9 ) ||
   ( theta_min.get_value() < ( FlowBursts / r_min_val ) - tol );

  if( violated ) {
   c_double r0 = std::max( r_min_val , rho );
   std::list< FRowConstraint > cut_min( 1 );
   LinearFunction::v_coeff_pair v_var_min;
   v_var_min.push_back( std::make_pair( &theta_min , -1.0 ) );
   v_var_min.push_back( std::make_pair(
    &r_min , -( FlowBursts / std::pow( r0 , 2 ) ) ) );
   LinearFunction * Funct_min = new LinearFunction( std::move( v_var_min ) );
   cut_min.front().set_lhs( -Inf< double >() );
   cut_min.front().set_rhs( -2.0 * FlowBursts / r0 );
   cut_min.front().set_function( Funct_min );
   add_dynamic_constraints( PC_cuts_min , cut_min , eNoBlck );
   }
  }
 } // end( SingleFlowDCRBlock::generate_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::generate_abstract_constraints( Configuration * stcc )
{

 if( AR & HasFlw ) // bound constraints there already
  return;          // nothing to do

 // The indicator formulation needs finite big-M coefficients.
 for( Index a=0 ; a<get_NArcs() ; ++a )
  if( !std::isfinite(get_U(a)) || get_U(a)<=0 )
   throw std::invalid_argument("abstract DCR formulation needs finite positive capacities");

 if( ! ( AR & HasFlw ) ) {

  // count number of nonzeroes in each constraint, i.e., #FS( i ) + #BS( i )
  Subset count( get_NNodes() );

  for( Index i = 0 ; i < get_NArcs() ; ++i ) {
   count[ SN[ i ] - 1 ]++;
   count[ EN[ i ] - 1 ]++;
   }

  // initialize the vectors of coefficients, and reset count[]
  std::vector< LinearFunction::v_coeff_pair > coeffs( get_NNodes() );

  for( Index i = 0 ; i < get_NNodes() ; ++i ) {
   coeffs[ i ].resize( count[ i ] );
   count[ i ] = 0;
   }

  // construct the vector of coefficients, static phase
  Index i = 0;
  for( ; i < get_NArcs() ; ++i ) {
   coeffs[ SN[ i ] - 1 ][ count[ SN[ i ] - 1 ]++ ] =
    std::make_pair( &x[ i ] , double( -1 ) );
   coeffs[ EN[ i ] - 1 ][ count[ EN[ i ] - 1 ]++ ] =
    std::make_pair( &x[ i ] , double( 1 ) );
   }

  // generate the node-arc incidence matrix - - - - - - - - - - - - - - - - -
  // each constraint is an equality, i.e., LHS = RHS = B[ i ]

  // static part
  if( HasStaticE() ) {
   E.resize( get_NNodes() );

   for( Index i = 0 ; i < get_NNodes() ; ++i ) {
    E[ i ].set_both( B.empty() ? 0 : B[ i ] );
    E[ i ].set_function( new LinearFunction( std::move( coeffs[ i ] ) , 0 ) );
    }

   add_static_constraint( E );
   }
  }

 AR |= HasFlw;

 path_acyclic.resize( get_NArcs() );
 for( Index a = 0 ; a < get_NArcs() ; ++a ) {
  LinearFunction::v_coeff_pair terms;
  if( SN[a] != EN[a] ) {
   terms.emplace_back( &path_order[SN[a]-1] , 1.0 );
   terms.emplace_back( &path_order[EN[a]-1] , -1.0 );
  }
  terms.emplace_back( &x[a] , double(get_NNodes()) );
  path_acyclic[a].set_lhs( -Inf<double>() );
  path_acyclic[a].set_rhs( double(get_NNodes()) - 1 );
  path_acyclic[a].set_function( new LinearFunction(std::move(terms)) );
 }
 add_static_constraint( path_acyclic , "path_acyclic" );
 update_path_order();

 // generate the DCR constraint- - - - - - - - - - - - - - - - - - - - - -
 // the end-to-end delay constraint
 //   sum_j theta[ j ] + x[ j ] * ( MTU / U[ j ] + LinkDelays[ j ] +
 //                                 NodeDelays[ SN[ j ] - 1 ] ) + theta_min
 //     <= FlowDeadlines
 // note that arcs *not* selected by the flow (x[ j ] == 0) still
 // contribute their (zero, if theta[ j ] == 0) burst-delay term, but not
 // their MTU/U[j] + LinkDelays[j] + NodeDelays[SN[j]-1] term, which is
 // switched off by the x[ j ] coefficient

 LinearFunction::v_coeff_pair v_var;
 for( Index j = 0 ; j < get_NArcs() ; ++j ) {
  v_var.push_back( std::make_pair( &theta[ j ] , 1.0 ) );
  v_var.push_back( std::make_pair( &x[ j ] , MTU / get_U(j) +
       (LinkDelays.empty()?0:LinkDelays[j]) +
       (NodeDelays.empty()?0:NodeDelays[SN[j]-1]) ) );
  }
 v_var.push_back( std::make_pair( &theta_min , 1.0 ) );
 LinearFunction * Funct = new LinearFunction( std::move( v_var ) );
 DCR_cnst.set_rhs( FlowDeadlines );
 DCR_cnst.set_lhs( -Inf< double >() );
 DCR_cnst.set_function( Funct );
 add_static_constraint( DCR_cnst );

 // generate the rotated-cone constraints of the "SOCP" formulation- - - - -
 // (constructed unconditionally, but only added to the abstract
 // representation if the SOCP formulation is selected; with the P/C one,
 // the groups of the cuts that generate_dynamic_constraints() separates
 // are added instead, once and for all)

 c_Index form = formulation( stcc );

 // theta_min * r_min >= FlowBursts, encoded as the QuadFunction with only
 // the (theta_min, r_min) off-diagonal (cross) term active, i.e.
 //   0 <= theta_min * r_min - FlowBursts <= +Inf
 DQuadFunction::v_coeff_triple v_vars_q;
 DQuadFunction::coeff_triple t1( &theta_min , 0.0 , 0.0 );
 DQuadFunction::coeff_triple t2( &r_min , 0.0 , 0.0 );
 v_vars_q.reserve( 2 );
 v_vars_q.push_back( t1 );
 v_vars_q.push_back( t2 );
 QuadFunction::v_off_diag_term v_nd_vars;
 v_nd_vars.reserve( 1 );
 QuadFunction::off_diag_term term_min( 1 , 0 , 1.0 );
 v_nd_vars.push_back( term_min );
 QuadFunction * quad =
  new QuadFunction( std::move( v_vars_q ) , std::move( v_nd_vars ) );
 cone_min_cnst.set_rhs( Inf< double >() );
 cone_min_cnst.set_lhs( FlowBursts );
 cone_min_cnst.set_function( quad );

 // theta[ j ] * r[ j ] >= MTU * x[ j ]^2 for every arc j, i.e.
 //   0 <= theta[ j ] * r[ j ] - MTU * x[ j ]^2 <= +Inf
 cone_cnst.resize( get_NArcs() );
 for( Index j = 0 ; j < get_NArcs() ; ++j ) {
  DQuadFunction::v_coeff_triple v_vars_q1;
  DQuadFunction::coeff_triple t1( &theta[ j ] , 0.0 , 0.0 );
  DQuadFunction::coeff_triple t2( &r[ j ] , 0.0 , 0.0 );
  DQuadFunction::coeff_triple t3( &x[ j ] , 0.0 , -MTU );
  v_vars_q1.reserve( 3 );
  v_vars_q1.push_back( t1 );
  v_vars_q1.push_back( t2 );
  v_vars_q1.push_back( t3 );
  QuadFunction::v_off_diag_term v_nd_vars1;
  v_nd_vars1.reserve( 1 );
  QuadFunction::off_diag_term term_min( 1 , 0 , 1.0 );
  v_nd_vars1.push_back( term_min );
  QuadFunction * quad1 =
   new QuadFunction( std::move( v_vars_q1 ) , std::move( v_nd_vars1 ) );
  cone_cnst[ j ].set_rhs( Inf< double >() );
  cone_cnst[ j ].set_lhs( 0.0 );
  cone_cnst[ j ].set_function( quad1 );
  }

 if( form == SOCP ) {
  add_static_constraint( cone_min_cnst );
  add_static_constraint( cone_cnst );
  }
 else
  if( form == PCuts ) {
   add_dynamic_constraint( PC_cuts , "PC_cuts" );
   add_dynamic_constraint( PC_cuts_min , "PC_cuts_min" );
   }

 int j;
 double U_max = 0.0;
 for( Index i = 0 ; i < get_NArcs() ; ++i )
  U_max = std::max( U_max , U[ i ] );

 // generate the indicator constraints- - - - - - - - - - - - - - - - - - - - -
 // -
 // these three families of constraints "link" the reserved-rate variables
 // r[] and r_min to the routing variables x[]

 // "big-M" constraint r_min + U_max * x[ j ] - r[ j ] <= U_max, i.e.
 //   r_min - r[ j ] <= U_max * ( 1 - x[ j ] )
 // which is vacuous if x[ j ] == 0 (thanks to U_max being the largest arc
 // capacity) and forces r_min <= r[ j ] if x[ j ] == 1, i.e., whenever arc
 // j is actually used by the flow

 Indicator_cnst_rmin.resize( NArcs );

 for( j = 0 ; j < NArcs ; j++ ) {
  LinearFunction::v_coeff_pair v_var;
  v_var.push_back( std::make_pair( &r_min , 1.0 ) );
  v_var.push_back( std::make_pair( &x[ j ] , U_max ) );
  v_var.push_back( std::make_pair( &r[ j ] , -1.0 ) );
  LinearFunction * Funct = new LinearFunction( std::move( v_var ) );
  Indicator_cnst_rmin[ j ].set_lhs( -Inf< double >() );
  Indicator_cnst_rmin[ j ].set_rhs( U_max );
  Indicator_cnst_rmin[ j ].set_function( Funct );
  }

 add_static_constraint( Indicator_cnst_rmin );

 // r[ j ] <= U[ j ] * x[ j ]: the reserved rate on arc j can only be
 // positive if the arc is actually selected by the flow (x[ j ] == 1), and
 // is in any case capped by the arc capacity
 Indicator_cnst_r1.resize( NArcs );
 for( j = 0 ; j < NArcs ; j++ ) {
  LinearFunction::v_coeff_pair v_var;
  v_var.push_back( std::make_pair( &x[ j ] , -U[ j ] ) );
  v_var.push_back( std::make_pair( &r[ j ] , 1.0 ) );
  LinearFunction * Funct = new LinearFunction( std::move( v_var ) );
  Indicator_cnst_r1[ j ].set_lhs( -Inf< double >() );
  Indicator_cnst_r1[ j ].set_rhs( 0.0 );
  Indicator_cnst_r1[ j ].set_function( Funct );
  }

 add_static_constraint( Indicator_cnst_r1 );

 // r[ j ] >= rho * x[ j ]: if arc j is selected by the flow, the reserved
 // rate on it must be at least rho, the minimum guaranteed rate parameter
 Indicator_cnst_r2.resize( NArcs );
 for( j = 0 ; j < NArcs ; j++ ) {
  LinearFunction::v_coeff_pair v_var;
  v_var.push_back( std::make_pair( &x[ j ] , rho ) );
  v_var.push_back( std::make_pair( &r[ j ] , -1.0 ) );
  LinearFunction * Funct = new LinearFunction( std::move( v_var ) );
  Indicator_cnst_r2[ j ].set_lhs( -Inf< double >() );
  Indicator_cnst_r2[ j ].set_rhs( 0.0 );
  Indicator_cnst_r2[ j ].set_function( Funct );
  }

 add_static_constraint( Indicator_cnst_r2 );

 // generate the bound constraints- - - - - - - - - - - - - - - - - - - - - -
 // These bounds are implied by r <= U*x and 0 <= x <= 1. Exposing them
 // as OneVarConstraint also lets BoxSolver bound the original objective:
 // LDRS can then certify infeasibility when its dual exceeds that bound.

 if( AR & HasBnd ) // bound constraints there already
  return;          // nothing to do

 UB.resize( get_NArcs() );
 for( Index a = 0 ; a < get_NArcs() ; ++a ) {
  UB[ a ].set_variable( &r[ a ] , eNoMod );
  UB[ a ].set_rhs( get_U( a ) , eNoMod );
 }
 add_static_constraint( UB , "rate_bounds" );
 AR |= HasBnd;

#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::generate_objective( Configuration * objc )
{
 if( AR & HasObj ) // the objective is there already
  return;          // cowardly (and silently) return

 // initialize objective function - - - - - - - - - - - - - - - - - - - - - -
 // the objective is min sum_j C[ j ] * r[ j ], the cost-weighted sum of the
 // reserved-rate variables; as in MCFBlock::generate_objective(), the
 // v_coeff_pair is pre-sized to get_NArcs() before being indexed

 LinearFunction::v_coeff_pair p( get_NArcs() );

 // construct a "dense" LinearFunction- - - - - - - - - - - - - - - - - - - -

 Index i = 0;
 auto Cit = C.begin();

 // static part: p[ i ] associates cost C[ i ] to r[ i ]
 for( ; i < get_NArcs() ; ++i ) {
  p[ i ].first = &r[ i ];
  auto ci = *( Cit++ );
  p[ i ].second = std::isnan( ci ) ? 0 : ci;
  }

 // ensure no Modification is issued: this may happen in case a
 // SingleFlowDCRBlock
 // is re-loaded, so that set_objective( c ) had already been called

 c.set_function( new LinearFunction( std::move( p ) , 0 ) , eNoMod );

 set_objective( &c , eNoMod );

 AR |= HasObj;

#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::generate_objective )

/*--------------------------------------------------------------------------*/
/*--------------------- Methods for checking the Block ---------------------*/
/*--------------------------------------------------------------------------*/

Block::Index SingleFlowDCRBlock::formulation( Configuration * stcc ) const
{
 // the Configuration explicitly given, if it says anything
 if( auto sci = dynamic_cast< SimpleConfiguration< int > * >( stcc ) )
  return( sci->f_value );

 if( f_BlockConfig ) {
  // the Configuration of the static Constraint, which is what the
  // formulation is about
  if( auto sci = dynamic_cast< SimpleConfiguration< int > * >(
                   f_BlockConfig->f_static_constraints_Configuration ) )
   return( sci->f_value );

  // the Configuration of the static Variable: the formulation used to be
  // asked for there, and the BlockConfig files that do so keep working
  if( auto sci = dynamic_cast< SimpleConfiguration< int > * >(
                   f_BlockConfig->f_static_variables_Configuration ) )
   return( sci->f_value );
  }

 return( SOCP );  // the exact formulation, by default

 }  // end( SingleFlowDCRBlock::formulation )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::feps_of( Configuration * fsbc , double & feps ,
                                  bool & rel_viol ) const
{
 feps = 0;
 rel_viol = true;

 // try to extract the two parameters out of the given Configuration; if it
 // is not one of the two forms that carry them, try the one of the
 // BlockConfig

 auto extract = [ &feps , &rel_viol ]( Configuration * c ) -> bool {
  if( auto tc = dynamic_cast< SimpleConfiguration< double > * >( c ) ) {
   feps = tc->f_value;
   return( true );
   }
  if( auto tc =
       dynamic_cast< SimpleConfiguration< std::pair< double , int > > * >(
        c ) ) {
   feps = tc->f_value.first;
   rel_viol = tc->f_value.second;
   return( true );
   }
  return( false );
  };

 if( ( ! extract( fsbc ) ) && f_BlockConfig )
  extract( f_BlockConfig->f_is_feasible_Configuration );

 } // end( SingleFlowDCRBlock::feps_of )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::check_sizes( c_Vec_double & X , c_Vec_double & R ,
                                      const char * method ) const
{
 if( ( X.size() < get_NArcs() ) || ( R.size() < get_NArcs() ) )
  throw( std::invalid_argument( std::string( "SingleFlowDCRBlock::" ) +
                                method + ": X or R too small" ) );

 } // end( SingleFlowDCRBlock::check_sizes )

/*--------------------------------------------------------------------------*/

double SingleFlowDCRBlock::min_rate( c_Vec_double & X , c_Vec_double & R ,
                                     c_double feps ) const
{
 double rmin = Inf< double >();

 // an arc is used when X[ i ] exceeds used_threshold( feps ), not 0: a MILP
 // solve can leave the arcs of a degenerate alternate path at a X[ i ]
 // within the integrality tolerance of the Solver from 0, paired with a
 // rate of the same order; treating that as "used" would drag rmin down to
 // that rate and, from there, blow up the burst-delay term FlowBursts /
 // rmin in delay_feasible() into a bogus infeasibility
 c_double used = used_threshold( feps );
 for( Index i = 0 ; i < get_NArcs() ; ++i )
  if( ( ! is_deleted( i ) ) && ( X[ i ] > used ) )
   rmin = std::min( rmin , R[ i ] );

 return( rmin < Inf< double >() ? rmin : 0 );

 } // end( SingleFlowDCRBlock::min_rate )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::flow_feasible( c_double feps , bool useabstract )
{
 if( useabstract && ( AR & HasFlw ) )
  // do it using the abstract representation, if possible - - - - - - - - - -
  return( RowConstraint::is_feasible( E , feps ) &&
          RowConstraint::is_feasible( path_acyclic , feps ) );

 // do it using the physical representation - - - - - - - - - - - - - - - - -
 // i.e., read the routing out of the Variable and check that

 Vec_double X( get_NArcs() );
 get_x( X.begin() );

 return( flow_feasible( feps , X ) );

 } // end( SingleFlowDCRBlock::flow_feasible( bool ) )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::flow_feasible( c_double feps , c_Vec_double & X )
{
 if( X.size() < get_NArcs() )
  throw( std::invalid_argument( "SingleFlowDCRBlock::flow_feasible: X too "
                                "small" ) );

 // B is allowed to be empty, which means "all deficits are 0"
 Vec_double tB( get_NNodes() , 0 );
 if( ! B.empty() )
  std::copy( B.begin() , B.begin() + get_NNodes() , tB.begin() );

 for( Index i = 0 ; i < get_NArcs() ; ++i )
  if( ! is_deleted( i ) ) {
   c_double xi = X[ i ];
   tB[ SN[ i ] - 1 ] += xi;
   tB[ EN[ i ] - 1 ] -= xi;
  }

 for( Index i = 0 ; i < get_NNodes() ; ++i ) {
  c_double Bi = B.empty() ? 0 : B[ i ];
  c_double slck = Bi == 0 ? std::abs( tB[ i ] ) : std::abs( tB[ i ] / Bi );
  if( slck > feps )
   return( false );
  }

 // A unit flow can satisfy all balances and still contain a beneficial
 // cycle when the routing objective has signed coefficients. Require an
 // acyclic support, just as the abstract node-order formulation does.
 std::vector< std::vector<Index> > next( get_NNodes() );
 Subset indegree( get_NNodes() , 0 );
 const double used = used_threshold( feps );
 for( Index a=0 ; a<get_NArcs() ; ++a )
  if( !is_deleted(a) && X[a]>used ) {
   next[SN[a]-1].push_back(EN[a]-1);
   ++indegree[EN[a]-1];
  }
 Subset queue;
 for( Index v=0 ; v<get_NNodes() ; ++v )
  if( !indegree[v] ) queue.push_back(v);
 for( std::size_t k=0 ; k<queue.size() ; ++k )
  for( auto v : next[queue[k]] )
   if( !--indegree[v] ) queue.push_back(v);
 if( queue.size()!=get_NNodes() ) return false;

 return( true );

 } // end( SingleFlowDCRBlock::flow_feasible( X ) )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::bound_feasible( c_double feps , bool useabstract )
{
 if( useabstract && ( AR & HasVar ) )
  // do it using the abstract representation, if possible - - - - - - - - - -
  // Check variable domains and the explicit reserved-rate capacity bounds.
  return( ColVariable::is_feasible( x , feps ) &&
           ColVariable::is_feasible( r , feps ) &&
           ColVariable::is_feasible( theta , feps ) &&
           ( !( AR & HasBnd ) || RowConstraint::is_feasible( UB , feps ) ) );

 // do it using the physical representation - - - - - - - - - - - - - - - - -

 Vec_double X( get_NArcs() );
 Vec_double R( get_NArcs() );
 get_x( X.begin() );
 get_r( R.begin() );

 return( bound_feasible( feps , X , R ) );

 } // end( SingleFlowDCRBlock::bound_feasible( bool ) )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::bound_feasible( c_double feps , c_Vec_double & X ,
                                         c_Vec_double & R )
{
 check_sizes( X , R , "bound_feasible" );

 for( Index i = 0 ; i < get_NArcs() ; ++i ) {
  if( is_deleted( i ) )
   continue;

  // 0 <= x[ i ] <= 1, with the upper bound being 0 for a closed arc; being
  // a 0/1 variable, x is checked with an absolute tolerance
  c_double xi = X[ i ];
  c_double xub = ( ( AR & HasVar ) && is_closed( i ) ) ? 0 : 1;
  if( ( xi < -feps ) || ( xi > xub + feps ) )
   return( false );

  // 0 <= r[ i ] <= U[ i ]
  c_double ri = R[ i ];
  if( ri < -feps )
   return( false );

  c_double Ui = get_U( i );
  if( Ui < Inf< double >() ) {
   c_double slck = Ui == 0 ? std::abs( ri ) : ( ri - Ui ) / std::abs( Ui );
   if( slck > feps )
    return( false );
   }
  }

 return( true );

 } // end( SingleFlowDCRBlock::bound_feasible( X , R ) )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::link_feasible( c_double feps , bool useabstract )
{
 if( useabstract && ( AR & HasFlw ) )
  // do it using the abstract representation, if possible - - - - - - - - - -
  return( RowConstraint::is_feasible( Indicator_cnst_rmin , feps ) &&
           RowConstraint::is_feasible( Indicator_cnst_r1 , feps ) &&
           RowConstraint::is_feasible( Indicator_cnst_r2 , feps ) );

 // do it using the physical representation - - - - - - - - - - - - - - - - -

 Vec_double X( get_NArcs() );
 Vec_double R( get_NArcs() );
 get_x( X.begin() );
 get_r( R.begin() );

 return( link_feasible( feps , X , R ) );

 } // end( SingleFlowDCRBlock::link_feasible( bool ) )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::link_feasible( c_double feps , c_Vec_double & X ,
                                        c_Vec_double & R )
{
 check_sizes( X , R , "link_feasible" );

 // note that the "big-M" constraints linking r_min to r[] are not checked:
 // r_min is not part of ( X , R ) and the value it is given here is the
 // largest feasible one, which satisfies them by construction [see
 // min_rate()]

 c_double used = used_threshold( feps );

 for( Index i = 0 ; i < get_NArcs() ; ++i ) {
  if( is_deleted( i ) )
   continue;

  // an arc whose X[ i ] is within used_threshold( feps ) from 0 is not
  // used, and it is checked at X[ i ] = 0: the rates are linked to the
  // routing by indicator constraints, which a Solver reads at the rounded
  // value of X[ i ], so that rho x[ i ] <= r[ i ] at the X[ i ] it leaves
  // on such an arc (2e-6 with a rho of 700) is a violation it never saw
  c_double xi = ( X[ i ] <= used ) ? 0 : X[ i ];
  c_double ri = R[ i ];

  // r[ i ] <= U[ i ] x[ i ], which for an arc of infinite capacity only
  // says that an arc the flow does not use reserves nothing; the tolerance
  // is relative to U[ i ], the size of the terms of the constraint, since a
  // Solver leaves on an unused arc a rate as small as its tolerance allows
  // relative to that, and x[ i ] = 0 would otherwise make it an absolute one
  c_double Ui = get_U( i );
  if( Ui < Inf< double >() ) {
   if( violated( ri , Ui * xi , feps , Ui ) )
    return( false );
   }
  else
   if( ( xi <= 0 ) && violated( ri , 0 , feps ) )
    return( false );

  // rho x[ i ] <= r[ i ]
  if( violated( rho * xi , ri , feps ) )
   return( false );
  }

 return( true );

 } // end( SingleFlowDCRBlock::link_feasible( X , R ) )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::delay_feasible( c_double feps , bool useabstract )
{
 if( useabstract && ( AR & HasFlw ) )
  // do it using the abstract representation, if possible - - - - - - - - - -
  return( RowConstraint::is_feasible( DCR_cnst , feps ) );

 // do it using the physical representation - - - - - - - - - - - - - - - - -

 Vec_double X( get_NArcs() );
 Vec_double R( get_NArcs() );
 get_x( X.begin() );
 get_r( R.begin() );

 return( delay_feasible( feps , X , R ) );

 } // end( SingleFlowDCRBlock::delay_feasible( bool ) )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::delay_feasible( c_double feps , c_Vec_double & X ,
                                         c_Vec_double & R )
{
 check_sizes( X , R , "delay_feasible" );

 double delay = 0;
 c_double used = used_threshold( feps );

 for( Index i = 0 ; i < get_NArcs() ; ++i ) {
  if( is_deleted( i ) )
   continue;

  c_double xi = X[ i ];
  // an arc whose X[ i ] is within used_threshold( feps ) from 0 is not
  // used: X[ i ] is 0 up to the tolerance of the check, as it is up to the
  // integrality tolerance of the Solver that produced it, and its R[ i ]
  // (correctly as small, since no rate need be reserved on an arc nobody
  // uses) would otherwise read as an arc the flow uses with almost no rate
  if( xi <= used ) // an arc that the flow does not use contributes nothing
   continue;

  // the per-hop packetization, propagation and node processing delays
  c_double Ui = get_U( i );
  delay += xi * ( ( Ui < Inf< double >() ? MTU / Ui : 0 ) +
                  ( LinkDelays.empty() ? 0 : LinkDelays[ i ] ) +
                  ( NodeDelays.empty() ? 0 : NodeDelays[ SN[ i ] - 1 ] ) );

  // the burst-delay term theta[ i ], taken as the smallest value the cone
  // constraint theta[ i ] r[ i ] >= MTU x[ i ]^2 allows: an arc used with
  // no reserved rate at all has an unbounded delay
  if( R[ i ] <= 0 )
   return( false );

  delay += MTU * xi * xi / R[ i ];
  }

 // the burst-delay term theta_min, taken as the smallest value the cone
 // constraint theta_min r_min >= FlowBursts allows
 c_double rmin = min_rate( X , R , feps );
 if( rmin > 0 )
  delay += FlowBursts / rmin;
 else if( FlowBursts > 0 )
  return( false );

 return( ! violated( delay , FlowDeadlines , feps ) );

 } // end( SingleFlowDCRBlock::delay_feasible( X , R ) )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::is_feasible( bool useabstract , Configuration * fsbc )
{
 double feps;
 bool rel_viol;
 feps_of( fsbc , feps , rel_viol );

 if( useabstract && ( AR & HasVar ) && ( AR & HasFlw ) )
  // do it using the abstract representation, if possible - - - - - - - - - -
  // note that the ZOConstraint are not checked, the corresponding check
  // being made on the ColVariable
  return(
   ColVariable::is_feasible( x , feps ) &&
   ColVariable::is_feasible( r , feps ) &&
   ColVariable::is_feasible( theta , feps ) &&
   ColVariable::is_feasible( path_order , feps ) &&
   RowConstraint::is_feasible( E , feps , rel_viol ) &&
   RowConstraint::is_feasible( path_acyclic , feps , rel_viol ) &&
   RowConstraint::is_feasible( DCR_cnst , feps , rel_viol ) &&
   RowConstraint::is_feasible( Indicator_cnst_rmin , feps , rel_viol ) &&
   RowConstraint::is_feasible( Indicator_cnst_r1 , feps , rel_viol ) &&
   RowConstraint::is_feasible( Indicator_cnst_r2 , feps , rel_viol ) &&
   RowConstraint::is_feasible( cone_min_cnst , feps , rel_viol ) &&
   RowConstraint::is_feasible( cone_cnst , feps , rel_viol ) );

 // do it using the physical representation - - - - - - - - - - - - - - - - -

 Vec_double X( get_NArcs() );
 Vec_double R( get_NArcs() );
 get_x( X.begin() );
 get_r( R.begin() );

 return( flow_feasible( feps , X ) && bound_feasible( feps , X , R ) &&
          link_feasible( feps , X , R ) && delay_feasible( feps , X , R ) );

 } // end( SingleFlowDCRBlock::is_feasible )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::is_sol_feasible( Solution * sol ,
                                          Configuration * fsbc )
{
 auto dsol = dynamic_cast< DCRSolution * >( sol );
 if( ! dsol )
  throw( std::invalid_argument( "SingleFlowDCRBlock::is_sol_feasible: the "
                                "Solution is not a DCRSolution" ) );

 auto & X = dsol->get_x();
 auto & R = dsol->get_r();
 // both the routing and the reserved rates are needed: with either of the
 // two missing nothing can be said
 if( ( X.size() < get_NArcs() ) || ( R.size() < get_NArcs() ) )
  return( false );

 double feps;
 bool rel_viol;
 feps_of( fsbc , feps , rel_viol );

 return( flow_feasible( feps , X ) && bound_feasible( feps , X , R ) &&
          link_feasible( feps , X , R ) && delay_feasible( feps , X , R ) );

 } // end( SingleFlowDCRBlock::is_sol_feasible )

/*--------------------------------------------------------------------------*/

/* Checks instance-level (as opposed to solution-level, see is_feasible())
 * feasibility of the DCR instance by translating the SingleFlowDCRBlock
 * data into the DCR::DCRFlow / DCRLink / DCRNode format [see DCR.h] and
 * handing it to a DCR_SPT heuristic solver (the "ERA-I" Single-Flow
 * Single-Path heuristic), using the Strictly-Rate-Proportional delay
 * formula. Returns false if and only if the heuristic reports the instance
 * as infeasible. */

bool SingleFlowDCRBlock::is_feasible_instance( void )
{
 // identify the (unique) source and sink of the flow from the sign of the
 // node deficits: negative deficit == source, positive deficit == sink; if
 // there is no source or no sink there is nothing to route, which is
 // trivially feasible

 int source = -1;
 int sink = -1;
 for( Index i = 0 ; i < get_NNodes() ; ++i ) {
  c_double Bi = get_B( i );
  if( Bi < 0 )
   source = i;
  else if( Bi > 0 )
   sink = i;
  }

 if( ( source < 0 ) || ( sink < 0 ) )
  return( true );

 // fill in the DCRFlow descriptor of the (single) flow to be routed; the
 // per-arc capacities and costs are copied because DCR wants them in
 // arrays of its own, which are non-const and have to be there even when
 // the SingleFlowDCRBlock leaves them implicit (no capacity == infinite
 // capacity, no cost == zero cost)

 Vec_double u( get_NArcs() );
 Vec_double c( get_NArcs() );
 for( Index i = 0 ; i < get_NArcs() ; ++i ) {
  u[ i ] = get_U( i );
  // a closed arc is given an infinite cost, which DCR_SPT does not use
  c[ i ] = is_deleted( i ) ? 0 :
           ( is_closed( i ) ? Inf< double >() : get_C( i ) );
  }

 DCR::DCRFlow flow = {};
 flow.sourcenode = source;
 flow.sinknode = sink;
 flow.burst = get_FlowBurst();
 flow.rate = get_rho();
 flow.deadline = get_FlowDeadline();
 flow.caps = u.data();
 flow.costs = c.data();

 // fill in one DCRLink descriptor per arc (node names shifted by -1 since
 // SN[]/EN[] are 1-based while DCRLink::startnode/endnode are 0-based)

 std::vector< DCR::DCRLink > links( get_NArcs() );
 for( Index i = 0 ; i < get_NArcs() ; ++i ) {
  links[ i ] = {};
  links[ i ].startnode = get_SN( i ) - 1;
  links[ i ].endnode = get_EN( i ) - 1;
  links[ i ].speed = u[ i ];
  links[ i ].capacity = u[ i ];
  links[ i ].delay = LinkDelays.empty() ? 0 : LinkDelays[ i ];
  links[ i ].cost = c[ i ];
  }

 // fill in one DCRNode descriptor per node

 std::vector< DCR::DCRNode > nodes( get_NNodes() );
 for( Index i = 0 ; i < get_NNodes() ; ++i ) {
  nodes[ i ] = {};
  nodes[ i ].delay = NodeDelays.empty() ? 0 : NodeDelays[ i ];
  }

 // load the instance into the heuristic solver (single flow, hence the
 // "1"), select the Strictly-Rate-Proportional delay formula and the
 // "ERA-I" heuristic, and solve

 DCR_SPT erai;
 erai.DCRloadProblem( get_NNodes() , get_NArcs() , 1 , &flow , links.data() ,
                      nodes.data() , get_MTU() , DCR::SRP );
 erai.DCRsetHeur( '1' );

 return( erai.DCRsolve() != DCR::Infeasible );

 } // end( SingleFlowDCRBlock::is_feasible_instance )

/*--------------------------------------------------------------------------*/
/*------------------------- Methods for R3 Blocks --------------------------*/
/*--------------------------------------------------------------------------*/

Block * SingleFlowDCRBlock::get_R3_Block( Configuration * r3bc , Block * base ,
                                          Block * father )
{
 if( r3bc != nullptr )
  throw( std::invalid_argument( "non-nullptr R3B Configuration" ) );

 SingleFlowDCRBlock * DCRB;
 if( base ) {
  DCRB = dynamic_cast< SingleFlowDCRBlock * >( base );
  if( ! DCRB )
   throw( std::invalid_argument( "base is not a SingleFlowDCRBlock" ) );
  }
 else
  DCRB = new SingleFlowDCRBlock( father );

 DCRB->load( get_NNodes() , get_NArcs() , SN , EN , U , C , NodeDelays ,
             LinkDelays , FlowBursts , FlowDeadlines , MTU , rho );
 for(Index a=0;a<get_NArcs();++a) if(get_x_obj_coeff(a)!=0) {
  DCRB->generate_objective();
  DCRB->get_lfo()->add_variable(DCRB->i2p_x(a),get_x_obj_coeff(a));
 }

 return( DCRB );

 } // end( SingleFlowDCRBlock::get_R3_Block )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::map_back_solution( Block * R3B ,
                                            Configuration * r3bc ,
                                            Configuration * solc )
{
 // process Configuration - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 auto DCRB = dynamic_cast< SingleFlowDCRBlock * >( R3B );
 if( ! DCRB )
  throw( std::invalid_argument( "R3B is not a SingleFlowDCRBlock" ) );
 if( r3bc != nullptr )
  throw( std::invalid_argument( "non-nullptr R3B Configuration" ) );

 int wsol = 0;
 auto tsolc = dynamic_cast< SimpleConfiguration< int > * >( solc );

 if( ( ! tsolc ) && f_BlockConfig && f_BlockConfig->f_solution_Configuration )
  tsolc = dynamic_cast< SimpleConfiguration< int > * >(
   f_BlockConfig->f_solution_Configuration );
 if( tsolc )
  wsol = tsolc->f_value;

 // if required, map back primal solution - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( ( wsol != 2 ) && ( AR & HasVar ) ) { // ... if any
  if( DCRB->get_NArcs() != get_NArcs() )
   throw( std::invalid_argument( "incompatible static flow size" ) );

  // static part
  if( HasStaticX() )
   for( auto xi = x.begin() , r3bxi = DCRB->x.begin() ; xi != x.end() ;
        ++xi , ++r3bxi )
    if( ! xi->is_fixed() )
     xi->set_value( r3bxi->get_value() );
  update_path_order();
  }
 } // end( SingleFlowDCRBlock::map_back_solution )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::map_forward_solution( Block * R3B ,
                                               Configuration * r3bc ,
                                               Configuration * solc )
{
 // process Configuration - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 auto DCRB = dynamic_cast< SingleFlowDCRBlock * >( R3B );
 if( ! DCRB )
  throw( std::invalid_argument( "R3B is not a SingleFlowDCRBlock" ) );
 if( r3bc != nullptr )
  throw( std::invalid_argument( "non-nullptr R3B Configuration" ) );

 int wsol = 0;
 auto tsolc = dynamic_cast< SimpleConfiguration< int > * >( solc );

 if( ( ! tsolc ) && f_BlockConfig && f_BlockConfig->f_solution_Configuration )
  tsolc = dynamic_cast< SimpleConfiguration< int > * >(
   f_BlockConfig->f_solution_Configuration );
 if( tsolc )
  wsol = tsolc->f_value;

 // if required, map forward primal solution- - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( ( wsol != 1 ) && ( AR & HasFlw ) ) { // ... if any
  if( DCRB->get_NArcs() != get_NArcs() )
   throw( std::invalid_argument( "incompatible static flow size" ) );

  // static part
  if( DCRB->HasStaticX() )
   for( auto xi = x.begin() , r3bxi = DCRB->x.begin() ; xi != x.end() ;
        ++xi , ++r3bxi )
    if( ! r3bxi->is_fixed() )
     r3bxi->set_value( xi->get_value() );
  DCRB->update_path_order();
  }
 } // end( SingleFlowDCRBlock::map_forward_solution )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::map_forward_Modification( Block * R3B , c_p_Mod mod ,
                                                   Configuration * r3bc ,
                                                   ModParam issuePMod ,
                                                   ModParam issueAMod )
{
 if( mod->concerns_Block() ) // an abstract Modification
  return( false );          // none of my business

 auto DCRB = dynamic_cast< SingleFlowDCRBlock * >( R3B );
 if( ! DCRB )
  throw( std::invalid_argument( "R3B is not a SingleFlowDCRBlock" ) );
 if( r3bc != nullptr )
  throw( std::invalid_argument( "non-nullptr R3B Configuration" ) );

 auto iPM = issuePMod;
 auto iPA = un_ModBlock( issueAMod );

 /* Use a Lambda to define a "guts" of the method that can be called
    recursively without having to pass "local globals". Note the trick of
    defining the std::function object and "passing" it to the lambda,
    which allows recursive calls. Note the need to explicitly capture
    "this" to use fields/methods of the class. */

 std::function< bool( c_p_Mod ) > guts_of_mfM;
 guts_of_mfM = [ this , &guts_of_mfM , &DCRB , &iPM , &iPA ]( c_p_Mod mod ) {
  // process Modification- - - - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  /* This requires to patiently sift through the possible Modification types
     to find what this Modification exactly is, and call the appropriate
     method of either DCRB, for a "physical Modification", or of the "abstract
     representation" of DCRB for an "abstract Modification". */

  //!! std::cout << *mod << std::endl;

  // GroupModification - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  if( auto tmod = dynamic_cast< const GroupModification * >( mod ) ) {
   // open or nest the two channels
   iPM = make_par( par2mod( iPM ) , DCRB->open_channel( par2chnl( iPM ) ) );
   iPA = make_par( par2mod( iPA ) , DCRB->open_channel( par2chnl( iPA ) ) );

   bool ok = true;
   for( const auto & submod : tmod->sub_Modifications() )
    if( ! guts_of_mfM( submod.get() ) )
     ok = false;

   // close or un-nest the channels
   DCRB->close_channel( par2chnl( iPM ) );
   DCRB->close_channel( par2chnl( iPA ) );

   return( ok );
   }

  // SingleFlowDCRBlockRngdMod - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - -
  /* Note: in the following we can assume that C, B and U are nonempty. This
     is because they can be empty only if they are so when the object is
     loaded. But if a Modification has been issued they are no longer empty
     (a Modification changing nothing from the "empty" state is not issued). */

  if( auto tmod = dynamic_cast< const SingleFlowDCRBlockRngdMod * >( mod ) ) {
   switch( tmod->type() ) {
   case( SingleFlowDCRBlockMod::eChgCost ):
#ifndef NDEBUG
    if( ( tmod->rng().second > get_NArcs() ) ||
        ( tmod->rng().second > DCRB->get_NArcs() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    if( tmod->rng().second == tmod->rng().first + 1 )
     DCRB->chg_cost( C[ tmod->rng().first ] , tmod->rng().first , iPM , iPA );
    else
     DCRB->chg_costs( MF_dbl_sp( C ).subspan( tmod->rng().first ) ,
                      tmod->rng() , iPM , iPA );
    break;
   case( SingleFlowDCRBlockMod::eChgCaps ):
#ifndef NDEBUG
    if( ( tmod->rng().second > get_NArcs() ) ||
        ( tmod->rng().second > DCRB->get_NArcs() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    if( tmod->rng().second == tmod->rng().first + 1 )
     DCRB->chg_ucap( U.empty() ? Inf< double >() : U[ tmod->rng().first ] ,
                     tmod->rng().first , iPM , iPA );
    else if( U.empty() ) {  // all the capacities are infinite
     Vec_double NCap( tmod->rng().second - tmod->rng().first ,
                      Inf< double >() );
     DCRB->chg_ucaps( MF_dbl_sp( NCap ) , tmod->rng() , iPM , iPA );
     }
    else
     DCRB->chg_ucaps( MF_dbl_sp( U ).subspan( tmod->rng().first ) ,
                      tmod->rng() , iPM , iPA );
    break;

   case( SingleFlowDCRBlockMod::eChgDfct ):
#ifndef NDEBUG
    if( ( tmod->rng().second > get_NNodes() ) ||
        ( tmod->rng().second > DCRB->get_NNodes() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    if( tmod->rng().second == tmod->rng().first + 1 )
     DCRB->chg_dfct( B.empty() ? 0 : B[ tmod->rng().first ] ,
                     tmod->rng().first , iPM , iPA );
    else if( B.empty() ) {  // all the deficits are zero
     Vec_double NDfct( tmod->rng().second - tmod->rng().first , 0 );
     DCRB->chg_dfcts( MF_dbl_sp( NDfct ) , tmod->rng() , iPM , iPA );
     }
    else
     DCRB->chg_dfcts( MF_dbl_sp( B ).subspan( tmod->rng().first ) ,
                      tmod->rng() , iPM , iPA );
    break;

   case( SingleFlowDCRBlockMod::eOpenArc ):
#ifndef NDEBUG
    if( ( tmod->rng().second > get_NArcs() ) ||
        ( tmod->rng().second > DCRB->get_NArcs() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    if( tmod->rng().second == tmod->rng().first + 1 )
     DCRB->open_arc( tmod->rng().first , iPM , iPA );
    else
     DCRB->open_arcs( tmod->rng() , iPM , iPA );
    break;
   case( SingleFlowDCRBlockMod::eCloseArc ):
#ifndef NDEBUG
    if( ( tmod->rng().second > get_NArcs() ) ||
        ( tmod->rng().second > DCRB->get_NArcs() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    if( tmod->rng().second == tmod->rng().first + 1 )
     DCRB->close_arc( tmod->rng().first , iPM , iPA );
    else
     DCRB->close_arcs( tmod->rng() , iPM , iPA );
    break;
   default:
    throw(
     std::invalid_argument( "unknown SingleFlowDCRBlockRngdMod type" ) );
    }
   return( true );
   }

  // SingleFlowDCRBlockSbstMod - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - -
  /* Note that tmod->nms() need be copied, since the chg_*() methods
   * *in principle* "consume" the names vector. This is actually not true
   * if DCRB will *not* issue a physical modification, which one may
   * actually know beforehand, but it has to be done anyway because the
   * SingleFlowDCRBlockSbstMod only provides read-only access to the vector.
   * However, tmod->nms() is guaranteed to be ordered. */

  if( auto tmod = dynamic_cast< const SingleFlowDCRBlockSbstMod * >( mod ) ) {
   switch( tmod->type() ) {
   case( SingleFlowDCRBlockMod::eChgCost ): {
#ifndef NDEBUG
    if( ( tmod->nms().back() >= get_NArcs() ) ||
        ( tmod->nms().back() >= DCRB->get_NArcs() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    Vec_double NCost( tmod->nms().size() );
    for( Index i = 0 ; i < NCost.size() ; i++ )
     NCost[ i ] = C[ tmod->nms()[ i ] ];

    DCRB->chg_costs( MF_dbl_sp( NCost ) , Subset( tmod->nms() ) , true ,
                     iPM , iPA );
    break;
    }
   case( SingleFlowDCRBlockMod::eChgCaps ): {
#ifndef NDEBUG
    if( ( tmod->nms().back() >= get_NArcs() ) ||
        ( tmod->nms().back() >= DCRB->get_NArcs() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    Vec_double NCap( tmod->nms().size() , Inf< double >() );
    if( ! U.empty() )
     for( Index i = 0 ; i < NCap.size() ; i++ )
      NCap[ i ] = U[ tmod->nms()[ i ] ];

    DCRB->chg_ucaps( MF_dbl_sp( NCap ) , Subset( tmod->nms() ) , true , iPM ,
                     iPA );
    break;
    }

   case( SingleFlowDCRBlockMod::eChgDfct ): {
#ifndef NDEBUG
    if( ( tmod->nms().back() >= get_NNodes() ) ||
        ( tmod->nms().back() >= DCRB->get_NNodes() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    Vec_double NDfct( tmod->nms().size() , 0 );
    if( ! B.empty() )
     for( Index i = 0 ; i < NDfct.size() ; i++ )
      NDfct[ i ] = B[ tmod->nms()[ i ] ];

    DCRB->chg_dfcts( MF_dbl_sp( NDfct ) , Subset( tmod->nms() ) , true ,
                     iPM , iPA );
    break;
    }

   case( SingleFlowDCRBlockMod::eOpenArc ):
#ifndef NDEBUG
    if( ( tmod->nms().back() >= get_NArcs() ) ||
        ( tmod->nms().back() >= DCRB->get_NArcs() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    DCRB->open_arcs( Subset( tmod->nms() ) , true , iPM , iPA );
    break;
   case( SingleFlowDCRBlockMod::eCloseArc ):
#ifndef NDEBUG
    if( ( tmod->nms().back() >= get_NArcs() ) ||
        ( tmod->nms().back() >= DCRB->get_NArcs() ) )
     throw( std::logic_error( "SingleFlowDCRBlock::map_forward_"
                              "Modification: incompatible Block" ) );
#endif
    DCRB->close_arcs( Subset( tmod->nms() ) , true , iPM , iPA );
    break;
   default:
    throw(
     std::invalid_argument( "unknown SingleFlowDCRBlockSbstMod type" ) );
    }
   return( true );
   }

  // NBModification- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // this is the "nuclear option": the SingleFlowDCRBlock has been re-loaded
  // one should check that the Block is this SingleFlowDCRBlock, but it cannot
  // be otherwise, can it?

  if( auto tmod = dynamic_cast< const NBModification * >( mod ) ) {
   DCRB->load( get_NNodes() , get_NArcs() , EN , SN , U , C , NodeDelays ,
               LinkDelays , FlowBursts , FlowDeadlines );
   return( true );
   }

  return( false );
  }; // end( guts_of_mfM )- - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // finally, call the "guts of"- - - - - - - - - - - - - - - - - - - - - - - -
 return( guts_of_mfM( mod ) );

 } // end( SingleFlowDCRBlock::map_forward_Modification )

/*--------------------------------------------------------------------------*/

bool SingleFlowDCRBlock::map_back_Modification( Block * R3B , c_p_Mod mod ,
                                                Configuration * r3bc ,
                                                ModParam issuePMod ,
                                                ModParam issueAMod )
{
 /* Fantastically dirty trick: because the two objects are copies, mapping
  * back a Modification to this from R3B is the same as mapping forward a
  * Modification from R3B to this. */

 auto DCRB = dynamic_cast< SingleFlowDCRBlock * >( R3B );
 if( ! DCRB )
  throw( std::invalid_argument( "R3B is not a SingleFlowDCRBlock" ) );

 return(
  DCRB->map_forward_Modification( this , mod , r3bc , issuePMod ,
                                  issueAMod ) );

 } // end( SingleFlowDCRBlock::map_back_Modification )

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/

Solution * SingleFlowDCRBlock::get_Solution( Configuration * solc ,
                                             bool emptys )
{
 int wsol = 0;
 if( ( ! solc ) && f_BlockConfig )
  solc = f_BlockConfig->f_solution_Configuration;

 if( auto tsolc = dynamic_cast< SimpleConfiguration< int > * >( solc ) )
  wsol = tsolc->f_value;

 auto * sol = new DCRSolution();

 if( wsol != 2 )
  sol->v_x.resize( get_NArcs() );

 if( wsol != 1 )
  sol->v_r.resize( get_NArcs() );

 if( ! emptys )
  sol->read( this );

 return( sol );

 } // end( SingleFlowDCRBlock::get_Solution )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::get_x( Vec_double_it FSol , Range rng ) const
{
 if( ! ( AR & HasVar ) )
  throw( std::logic_error( "flow Variable not available" ) );

 for( ; rng.first < std::min( rng.second , get_NArcs() ) ; )
  *( FSol++ ) = x[ rng.first++ ].get_value();

 } // end( SingleFlowDCRBlock::get_x( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::get_x( Vec_double_it FSol , c_Subset & nms ) const
{
 if( ! ( AR & HasVar ) )
  throw( std::logic_error( "flow Variable not available" ) );

 auto nmsi = nms.begin();

 while( nmsi != nms.end() )
  *( FSol++ ) = x[ *( nmsi++ ) ].get_value();

 } // end( SingleFlowDCRBlock::get_x( subset ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::get_r( Vec_double_it FSol , Range rng ) const
{
 if( ! ( AR & HasVar ) )
  throw( std::logic_error( "reserved-rate Variable not available" ) );

 for( ; rng.first < std::min( rng.second , get_NArcs() ) ; )
  *( FSol++ ) = r[ rng.first++ ].get_value();

 } // end( SingleFlowDCRBlock::get_r( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::get_r( Vec_double_it FSol , c_Subset & nms ) const
{
 if( ! ( AR & HasVar ) )
  throw( std::logic_error( "flow Variable not available" ) );

 auto nmsi = nms.begin();

 while( nmsi != nms.end() )
  *( FSol++ ) = r[ *( nmsi++ ) ].get_value();

 } // end( SingleFlowDCRBlock::get_r( subset ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::set_x( c_Vec_double_it fstrt , Range rng )
{
 if( ! ( AR & HasVar ) ) // nowhere to put the value in
  return;               // cowardly (and silently) return

 if( rng.second > get_NArcs() )
  rng.second = get_NArcs();

 Index i = rng.first;

 if( HasStaticX() )
  for( auto xi = x.begin() + i ;
       i < std::min( rng.second , get_NArcs() ) ; ++i )
   ( xi++ )->set_value( *( fstrt++ ) );

 update_path_order();

 } // end( SingleFlowDCRBlock::set_x( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::set_x( c_Vec_double_it fstrt , c_Subset sbst )
{
 if( ! ( AR & HasVar ) ) // nowhere to put the value in
  return;               // cowardly (and silently) return

 auto it = sbst.begin();

 if( HasStaticX() )
  while( ( it != sbst.end() ) && ( *it < get_NArcs() ) )
   x[ *( it++ ) ].set_value( *( fstrt++ ) );

 update_path_order();

 return;

 } // end( SingleFlowDCRBlock::set_x( subset ) )

void SingleFlowDCRBlock::update_path_order()
{
 if( path_order.empty() ) return;
 Subset indegree(get_NNodes(),0), queue;
 std::vector<std::vector<Index>> next(get_NNodes());
 for( auto & var : path_order ) var.set_value(0);
 for( Index a=0 ; a<get_NArcs() ; ++a )
  if( !is_deleted(a) && x[a].get_value()>0.5 ) {
   next[SN[a]-1].push_back(EN[a]-1);
   ++indegree[EN[a]-1];
  }
 for( Index v=0 ; v<get_NNodes() ; ++v )
  if( !indegree[v] ) queue.push_back(v);
 for( std::size_t k=0 ; k<queue.size() ; ++k ) {
  const auto u=queue[k];
  for( auto v : next[u] ) {
   path_order[v].set_value(std::max(path_order[v].get_value(),
                                  path_order[u].get_value()+1));
   if( !--indegree[v] ) queue.push_back(v);
  }
 }
}

void SingleFlowDCRBlock::update_abstract_capacity(Index arc,double capacity,
                                                ModParam issueMod)
{
 if(!std::isfinite(capacity) || capacity<=0)
  throw std::invalid_argument("abstract DCR formulation needs finite positive capacities");
 const auto mp=un_ModBlock(issueMod);
 UB[arc].set_rhs(capacity,mp);
 get_lfc(&Indicator_cnst_r1[arc])->modify_coefficient(0,-capacity,mp);
 const double delay=MTU/capacity+(LinkDelays.empty()?0:LinkDelays[arc])+
                    (NodeDelays.empty()?0:NodeDelays[SN[arc]-1]);
 get_lfc(&DCR_cnst)->modify_coefficient(2*arc+1,delay,mp);
 double maximum=capacity;
 for(Index a=0;a<get_NArcs();++a)
  maximum=std::max(maximum,a==arc?capacity:get_U(a));
 for(auto & row:Indicator_cnst_rmin) {
  get_lfc(&row)->modify_coefficient(1,maximum,mp);
  row.set_rhs(maximum,mp);
 }
}

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::set_r( c_Vec_double_it fstrt , Range rng )
{
 if( ! ( AR & HasVar ) ) // nowhere to put the value in
  return;               // cowardly (and silently) return

 if( rng.second > get_NArcs() )
  rng.second = get_NArcs();

 Index i = rng.first;

 if( HasStaticX() )
  for( auto xi = r.begin() + i ;
       i < std::min( rng.second , get_NArcs() ) ; ++i )
   ( xi++ )->set_value( *( fstrt++ ) );

 return;

 } // end( SingleFlowDCRBlock::set_r( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::set_r( c_Vec_double_it fstrt , c_Subset sbst )
{
 if( ! ( AR & HasVar ) ) // nowhere to put the value in
  return;               // cowardly (and silently) return

 auto it = sbst.begin();

 if( HasStaticX() )
  while( ( it != sbst.end() ) && ( *it < get_NArcs() ) )
   r[ *( it++ ) ].set_value( *( fstrt++ ) );

 return;

 } // end( SingleFlowDCRBlock::set_x( subset ) )

/*--------------------------------------------------------------------------*/
/*-------------------- Methods for handling Modification -------------------*/
/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::add_Modification( sp_Mod mod , ChnlName chnl )
{
 //!! std::cout << *mod << std::endl;

 if( mod->concerns_Block() ) {
  mod->concerns_Block( false );
  guts_of_add_Modification( mod.get() , chnl );
  }

 Block::add_Modification( mod , chnl );
 }

/*--------------------------------------------------------------------------*/
/*------------ METHODS FOR LOADING, PRINTING & SAVING THE SingleFlowDCRBlock*/
/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::print( std::ostream & output , char vlvl ) const
{
 if( vlvl != 'C' ) { // non-complete version
  // only basic information
  output << "SingleFlowDCRBlock with: " << NNodes << " nodes and "
         << SN.size() << " arcs" << std::endl;

  if( ! vlvl ) { // print the graph

   if( ! B.empty() )
    for( Index i = 0 ; i < get_NNodes() ; ++i )
     if( B[ i ] != 0 )
      output << "B[ " << i + 1 << " ] = " << B[ i ] << std::endl;

   for( Index i = 0 ; i < get_NArcs() ; ++i ) {
    output << "( " << SN[ i ] << " , " << EN[ i ] << " ): C = ";
    if( is_deleted( i ) )
     output << "0";
    else
     output << C[ i ];

    if( ! U.empty() ) {
     output << ", U = ";
     print_UB( output , U[ i ] );
     }

    output << std::endl;
    }
   }
  }
 else {
  // print header in DIMACS standard format
  output << "p min " << get_NNodes() << " " << get_NArcs() << std::endl;
  output << std::setprecision( 16 );

  // print node descriptors in DIMACS standard format
  if( ! B.empty() )
   for( Index i = 0 ; i < get_NNodes() ; ++i )
    if( B[ i ] != 0 )
     output << "n\t" << i + 1 << "\t" << -B[ i ] << std::endl;

  // print arc descriptors in DIMACS standard format
  for( Index i = 0 ; i < get_NArcs() ; ++i ) {
   output << "a\t" << SN[ i ] << "\t" << EN[ i ] << "\t0\t";

   if( ( is_deleted( i ) ) || is_closed( i ) )
    output << "0";
   else {
    if( U.empty() )
     output << "+Inf";
    else
     print_UB( output , U[ i ] );
    }

   output << "\t";
   if( is_deleted( i ) )
    output << "1000000";
   else
    output << C[ i ];
   output << std::endl;
   }
  }
 } // end( SingleFlowDCRBlock::print )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::serialize( netCDF::NcGroup & group ) const
{
 // call the method of Block- - - - - - - - - - - - - - - - - - - - - - - - -

 Block::serialize( group );

 // now the SingleFlowDCRBlock data- - - - - - - - - - - - - - - - - - - - -

 // Serialize scalar variables

 ::serialize( group , "FlowBursts" , netCDF::NcDouble() , FlowBursts );
 ::serialize( group , "FlowDeadlines" , netCDF::NcDouble() , FlowDeadlines );
 ::serialize( group , "MTU" , netCDF::NcDouble() , MTU );
 ::serialize( group , "rho" , netCDF::NcDouble() , rho );

 netCDF::NcDim nn = group.addDim( "NNodes" , get_NNodes() );
 netCDF::NcDim na = group.addDim( "NArcs" , get_NArcs() );

 // Serialize vector variables

 ( group.addVar( "SN" , netCDF::NcUint64() , na ) ).putVar( SN.data() );

 ( group.addVar( "EN" , netCDF::NcUint64() , na ) ).putVar( EN.data() );

 ( group.addVar( "C" , netCDF::NcDouble() , na ) ).putVar( C.data() );

 if( ! U.empty() )
  ( group.addVar( "U" , netCDF::NcDouble() , na ) ).putVar( U.data() );

 if( ! B.empty() )
  ( group.addVar( "B" , netCDF::NcDouble() , nn ) ).putVar( B.data() );

 if( ! LinkDelays.empty() )
  ( group.addVar( "LinkDelays" , netCDF::NcDouble() , na ) )
   .putVar( LinkDelays.data() );

 if( ! NodeDelays.empty() )
  ( group.addVar( "NodeDelays" , netCDF::NcDouble() , nn ) )
   .putVar( NodeDelays.data() );

 Vec_double fixed(get_NArcs());
 bool nonzero=false;
 for(Index a=0;a<get_NArcs();++a) {fixed[a]=get_x_obj_coeff(a);nonzero|=fixed[a]!=0;}
 if(nonzero) (group.addVar("XCost",netCDF::NcDouble(),na)).putVar(fixed.data());

 } // end( SingleFlowDCRBlock::serialize )

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_costs( MF_dbl_sp NCost , Range rng ,
                                    ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NArcs() );
 if( rng.second <= rng.first ) // nothing to change
  return;                      // cowardly (and silently) return

 if( NCost.size() < rng.second - rng.first )
  throw( std::invalid_argument( "SingleFlowDCRBlock::chg_costs: the span is "
                                "shorter than the Range" ) );

 auto NCost_it = NCost.begin();

 // check to see how many of the initial arcs are either deleted or not
 // really changing the costs
 while( ( rng.first < rng.second ) &&
        ( std::isnan( C[ rng.first ] ) || ( *NCost_it == C[ rng.first ] ) ) ) {
  ++rng.first;
  ++NCost_it;
  }

 if( rng.second <= rng.first ) // nothing left to change
  return;                      // cowardly (and silently) return

 // check to see how many of the final arcs are either deleted or not
 // really changing the costs
 auto NCEit = NCost_it + ( rng.second - rng.first );
 while( ( ( std::isnan( C[ rng.second - 1 ] ) ) ||
          ( *( --NCEit ) == C[ rng.second - 1 ] ) ) &&
        ( rng.first < rng.second ) )
  --rng.second;

 if( rng.second <= rng.first ) // nothing left to change
  return;                      // cowardly (and silently) return

 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  // change abstract and physical representation together - - - - - - - - - -
  // in the meantime, if so instructed also issue abstract Modification
  Vec_double NC( rng.second - rng.first );
  auto NCit = NC.begin();

  for( Index i = rng.first ; i < rng.second ; ++i , ++NCost_it )
   if( std::isnan( C[ i ] ) ) // arc is deleted
    *( NCit++ ) = 0;          // give it an "harmless" coefficient
   else                       // arc is there
    *( NCit++ ) = C[ i ] = *NCost_it;

  Subset arcs( NC.size() );
  std::iota( arcs.begin() , arcs.end() , rng.first );
  set_rate_costs( get_lfo() , r , std::move( NC ) , std::move( arcs ) ,
                  un_ModBlock( issueAMod ) );
  }
 else
  // only change the physical representation- - - - - - - - - - - - - - - - -
  if( not_dry_run( issueMod ) )
   for( Index i = rng.first ; i < rng.second ; ++i , ++NCost_it )
    if( ! std::isnan( C[ i ] ) )
     C[ i ] = *NCost_it;

 f_cond_lower = dNAN; // reset conditional bounds

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eChgCost ) ) )
  Block::add_Modification( std::make_shared< SingleFlowDCRBlockRngdMod >(
                            this , SingleFlowDCRBlockMod::eChgCost , rng ) ,
                           Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::chg_costs( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_costs( MF_dbl_sp NCost , Subset && nms ,
                                    bool ordered , ModParam issueMod ,
                                    ModParam issueAMod )
{
 if( NCost.size() < nms.size() )
  throw( std::invalid_argument( "SingleFlowDCRBlock::chg_costs: the span is "
                                "shorter than the Subset" ) );

 if( std::any_of( nms.begin() , nms.end() ,
                  [ this ]( Index a ) { return( a >= C.size() ); } ) )
  throw( std::invalid_argument( "SingleFlowDCRBlock::chg_costs: invalid arc" ) );

 auto NCost_it = NCost.begin();

 if( nms.empty() ) // nothing to change
  return;          // cowardly (and silently) return

 // eliminate from NCost and nms the entries corresponding to either
 // deleted arcs or arcs whose cost actually does not change; meanwhile,
 // if nms is not ordered, order it
 Vec_double NC;
 if( ordered ) {
  NC.resize( nms.size() );
  auto NCit = NC.begin();
  auto nmsit = nms.begin();
  for( auto i : nms ) {
   auto nci = *( NCost_it++ );
   if( ( ! std::isnan( C[ i ] ) ) && ( nci != C[ i ] ) ) {
    *( nmsit++ ) = i;
    *( NCit++ ) = nci;
    }
   }
  nms.resize( std::distance( nms.begin() , nmsit ) );
  NC.resize( nms.size() );
  }
 else {
  using TP = std::pair< Index , double >;
  std::vector< TP > pairs;
  pairs.reserve( nms.size() );
  for( auto i : nms ) {
   auto nci = *( NCost_it++ );
   if( ( ! std::isnan( C[ i ] ) ) && ( nci != C[ i ] ) )
    pairs.push_back( std::make_pair( i , nci ) );
   }
  std::sort( pairs.begin() , pairs.end() ,
             []( auto & a , auto & b ) { return( a.first < b.first ); } );
  NC.resize( pairs.size() );
  auto NCit = NC.begin();
  auto nmsit = nms.begin();
  for( auto & el : pairs ) {
   *( nmsit++ ) = el.first;
   *( NCit++ ) = el.second;
   }
  nms.resize( pairs.size() );
  }

 if( nms.empty() ) // nothing left to change
  return;          // cowardly (and silently) return

 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  // change abstract and physical representation together - - - - - - - - - -
  // in the meantime, if so instructed also issue abstract Modification
  copyidx( C , nms , NC.begin() );

  // note that modify_coefficients owns both vectors, so two copies have
  // to be made
  set_rate_costs( get_lfo() , r , std::move( NC ) , Subset( nms ) ,
                  un_ModBlock( issueAMod ) );
  }
 else
  // only change the physical representation- - - - - - - - - - - - - - - - -
  if( not_dry_run( issueMod ) )
   copyidx( C , nms , NC.begin() );

 f_cond_lower = dNAN; // reset conditional bounds

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eChgCost ) ) )
  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockSbstMod >(
    this , SingleFlowDCRBlockMod::eChgCost , std::move( nms ) ) ,
   Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::chg_costs( subset ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_cost( double NCost , Index arc ,
                                   ModParam issueMod ,
                                   ModParam issueAMod )
{
 //if( arc >= get_NArcs() )
 //throw( std::invalid_argument( "invalid arc name" ) );

 if( arc < get_NArcs() ) {
  if( std::isnan( C[ arc ] ) || ( C[ arc ] == NCost ) )
   return; // if the arc is deleted or the cost does not change, all done

  f_cond_lower = dNAN; // reset conditional bounds

  if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
   // change abstract and physical representation together - - - - - - - - - -
   // in the meantime, if so instructed also issue abstract Modification
   C[ arc ] = NCost;

   set_rate_costs( get_lfo() , r , Vec_double{ NCost } , Subset{ arc } ,
                   un_ModBlock( issueAMod ) );
   }
  else
   // only change the physical representation- - - - - - - - - - - - - - - - -
   if( not_dry_run( issueMod ) )
    C[ arc ] = NCost;

  // issue "physical Modification" - - - - - - -
  if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                  SingleFlowDCRBlockMod::eChgCost ) ) )
   Block::add_Modification(
    std::make_shared< SingleFlowDCRBlockRngdMod >(
     this , SingleFlowDCRBlockMod::eChgCost , Range( arc , arc + 1 ) ) ,
    Observer::par2chnl( issueMod ) );
#if CHECK_DS
  CheckAbsVSPhys();
#endif
  }

 } // end( SingleFlowDCRBlock::chg_cost )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_ucaps( MF_dbl_sp NCap , Range rng ,
                                    ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NArcs() );
 if( rng.second <= rng.first ) // nothing to change
  return;                      // cowardly (and silently) return

 if( NCap.size() < rng.second - rng.first )
  throw( std::invalid_argument( "SingleFlowDCRBlock::chg_ucaps: the span is "
                                "shorter than the Range" ) );

 auto NCap_it = NCap.begin();

 if( U.empty() ) {
  if( std::all_of(
       NCap_it , NCap_it + ( rng.second - rng.first ) ,
       []( c_double cap ) { return( cap >= Inf< double >() ); } ) )
   return;

  U.assign( get_MaxNArcs() , Inf< double >() );
  }

 // check to see how many of the initial arcs are either deleted or not
 // really changing the capacity
 while( ( rng.first < rng.second ) &&
        ( std::isnan( C[ rng.first ] ) || ( *NCap_it == U[ rng.first ] ) ) ) {
  ++rng.first;
  ++NCap_it;
  }

 if( rng.second <= rng.first ) // nothing left to change
  return;                      // cowardly (and silently) return

 // check to see how many of the final arcs are either deleted or not
 // really changing the capacity
 auto NCEit = NCap_it + ( rng.second - rng.first );
 while( ( ( std::isnan( C[ rng.second - 1 ] ) ) ||
          ( *( --NCEit ) == U[ rng.second - 1 ] ) ) &&
        ( rng.first < rng.second ) )
  --rng.second;

 if( rng.second <= rng.first ) // nothing left to change
  return;                      // cowardly (and silently) return

 f_cond_lower = f_cond_upper = dNAN; // reset conditional bounds

 if( not_dry_run( issueAMod ) && ( AR & HasFlw ) ) {
  // change abstract and physical representation together - - - - - - - - - -
  // in the meantime, if so instructed also issue abstract Modification

  if( ! ( AR & HasBnd ) )
   throw( std::logic_error(
    "bound constraints not defined, cannot change capacity" ) );

  for(auto it=NCap_it;it!=NCap_it+(rng.second-rng.first);++it)
   if(!std::isfinite(*it) || *it<=0)
    throw std::invalid_argument("abstract DCR formulation needs finite positive capacities");

  not_ModBlock( issueAMod );
  auto ampar = open_if_needed( issueAMod , rng.second - rng.first );
  Index i = rng.first;

  // static part
  for( ; i < std::min( rng.second , get_NArcs() ) ; ++i , ++NCap_it )
   if( ( ! std::isnan( C[ i ] ) ) && ( U[ i ] != *NCap_it ) ) {
    U[ i ] = *NCap_it;
    update_abstract_capacity( i , *NCap_it , ampar );
   }

  close_if_needed( ampar , rng.second - rng.first );
  }
 else
  // only change the physical representation- - - - - - - - - - - - - - - - -
  // note that this also changes the capacity of deleted arcs, but since that
  // is never really used, it does not matter
  if( not_dry_run( issueMod ) )
   std::copy( NCap_it , NCap_it + ( rng.second - rng.first ) ,
              U.begin() + rng.first );

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eChgCaps ) ) )
  Block::add_Modification( std::make_shared< SingleFlowDCRBlockRngdMod >(
                            this , SingleFlowDCRBlockMod::eChgCaps , rng ) ,
                           Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::chg_ucaps( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_ucaps( MF_dbl_sp NCap , Subset && nms ,
                                    bool ordered , ModParam issueMod ,
                                    ModParam issueAMod )
{
 if( NCap.size() < nms.size() )
  throw( std::invalid_argument( "SingleFlowDCRBlock::chg_ucaps: the span is "
                                "shorter than the Subset" ) );

 auto NCap_it = NCap.begin();

 if( U.empty() ) {
  if( std::all_of( NCap_it , NCap_it + nms.size() , []( c_double cap ) {
       return( cap >= Inf< double >() );
      } ) )
   return;

  U.assign( get_MaxNArcs() , Inf< double >() );
  }

 // eliminate from NCap and nms the entries corresponding to either
 // deleted arcs or arcs whose capacity actually does not change;
 // meanwhile, if nms is not ordered, order it
 Vec_double NC;
 if( ordered ) {
  NC.resize( nms.size() );
  auto NCit = NC.begin();
  auto nmsit = nms.begin();
  for( auto i : nms ) {
   auto nci = *( NCap_it++ );
   if( ( ! std::isnan( C[ i ] ) ) && ( nci != U[ i ] ) ) {
    *( nmsit++ ) = i;
    *( NCit++ ) = nci;
    }
   }
  nms.resize( std::distance( nms.begin() , nmsit ) );
  NC.resize( nms.size() );
  }
 else {
  using TP = std::pair< Index , double >;
  std::vector< TP > pairs;
  pairs.reserve( nms.size() );
  for( auto i : nms ) {
   auto nci = *( NCap_it++ );
   if( ( ! std::isnan( C[ i ] ) ) && ( nci != U[ i ] ) )
    pairs.push_back( std::make_pair( i , nci ) );
   }
  std::sort( pairs.begin() , pairs.end() ,
             []( auto & a , auto & b ) { return( a.first < b.first ); } );
  NC.resize( pairs.size() );
  auto NCit = NC.begin();
  auto nmsit = nms.begin();
  for( auto & el : pairs ) {
   *( nmsit++ ) = el.first;
   *( NCit++ ) = el.second;
   }
  nms.resize( pairs.size() );
  }

 if( nms.empty() ) // nothing left to change
  return;          // cowardly (and silently) return

 f_cond_lower = f_cond_upper = dNAN; // reset conditional bounds

 if( not_dry_run( issueAMod ) && ( AR & HasFlw ) ) {
  // change abstract and physical representation together - - - - - - - - - -
  // in the meantime, if so instructed also issue abstract Modification

  if( ! ( AR & HasBnd ) )
   throw( std::logic_error(
    "bound constraints not defined, cannot change capacity" ) );

  for(double value:NC)
   if(!std::isfinite(value) || value<=0)
    throw std::invalid_argument("abstract DCR formulation needs finite positive capacities");

  not_ModBlock( issueAMod );
  auto ampar = open_if_needed( issueAMod , nms.size() );
  // static part
  auto nit = nms.begin();
  auto NCit = NC.begin();
  for( ; ( nit != nms.end() ) && ( *nit < get_NArcs() ) ; ++NCit , ++nit ) {
   if( ( ! std::isnan( C[ *nit ] ) ) && ( U[ *nit ] != *NCit ) ) {
    U[ *nit ] = *NCit;
    update_abstract_capacity( *nit , *NCit , ampar );
    }
   }

  close_if_needed( ampar , nms.size() );
  }
 else
  // only change the physical representation- - - - - - - - - - - - - - - - -
  // note that this also changes the capacity of deleted arcs, but since that
  // is never really used, it does not matter
  if( not_dry_run( issueMod ) )
   copyidx( U , nms , NC.begin() );

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eChgCaps ) ) )
  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockSbstMod >(
    this , SingleFlowDCRBlockMod::eChgCaps , std::move( nms ) ) ,
   Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::chg_ucaps( subset ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_ucap( double NCap , Index arc ,
                                   ModParam issueMod ,
                                   ModParam issueAMod )
{
 if( arc >= get_NArcs() )
  throw( std::invalid_argument( "invalid arc name" ) );
 if(not_dry_run(issueAMod) && (AR & HasFlw) &&
    (!std::isfinite(NCap) || NCap<=0))
  throw std::invalid_argument("abstract DCR formulation needs finite positive capacities");

 if( U.empty() ) {  // all the capacities are infinite
  if( NCap >= Inf< double >() )
   return;

  U.assign( get_MaxNArcs() , Inf< double >() );
  }

 if( U[ arc ] == NCap )
  return;

 f_cond_lower = f_cond_upper = dNAN; // reset conditional bounds

 if( not_dry_run( issueMod ) )
  U[ arc ] = NCap; // only change the physical representation - - - - - - -

 if( not_dry_run( issueAMod ) && ( AR & HasFlw ) ) {
  // change the abstract representation - - - - - - - - - - - - - - - - - - -
  // in the meantime, if so instructed also issue abstract Modification

  if( ! ( AR & HasBnd ) )
   throw( std::logic_error(
    "bound constraints not defined, cannot change capacity" ) );

  update_abstract_capacity( arc , NCap , issueAMod );
  }

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eChgCaps ) ) )
  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockRngdMod >(
    this , SingleFlowDCRBlockMod::eChgCaps , Range( arc , arc + 1 ) ) ,
   Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::chg_ucap )

/*--------------------------------------------------------------------------*/


void SingleFlowDCRBlock::chg_dfcts( MF_dbl_sp NDfct , Range rng ,
                                    ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NNodes() );
 if( rng.second <= rng.first ) // nothing to change
  return;                      // cowardly (and silently) return

 if( NDfct.size() < rng.second - rng.first )
  throw( std::invalid_argument( "SingleFlowDCRBlock::chg_dfcts: the span is "
                                "shorter than the Range" ) );

 auto NDfct_it = NDfct.begin();

 if( B.empty() ) {
  if( std::all_of( NDfct_it , NDfct_it + ( rng.second - rng.first ) ,
                   []( c_double dfct ) { return( dfct == 0 ); } ) )
   return;

  B.assign( get_MaxNNodes() , 0 );
  }

 c_Index ndiff = countdiff( NDfct_it , NDfct_it + ( rng.second - rng.first ) ,
                            B.cbegin() + rng.first );
 if( ! ndiff )
  return;

 if( not_dry_run( issueAMod ) && ( AR & HasFlw ) ) {
  // change abstract and physical representation together - - - - - - - - - -
  // in the meantime, if so instructed also issue abstract Modification

  not_ModBlock( issueAMod );
  auto ampar = open_if_needed( issueAMod , ndiff );

  Index i = rng.first;

  // static part
  for( ; i < std::min( rng.second , get_NNodes() ) ; ++i , ++NDfct_it )
   if( B[ i ] != *NDfct_it ) {
    B[ i ] = *NDfct_it;
    E[ i ].set_both( *NDfct_it , ampar );
   }

  close_if_needed( ampar , ndiff );
  }
 else
  // only change the physical representation- - - - - - - - - - - - - - - - -
  if( not_dry_run( issueMod ) )
   std::copy( NDfct_it , NDfct_it + ( rng.second - rng.first ) ,
              B.begin() + rng.first );

 // TODO: if some changes are "fake", restrict the range

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eChgDfct ) ) )
  Block::add_Modification( std::make_shared< SingleFlowDCRBlockRngdMod >(
                            this , SingleFlowDCRBlockMod::eChgDfct , rng ) ,
                           Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::chg_dfcts( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_dfcts( MF_dbl_sp NDfct , Subset && nms ,
                                    bool ordered , ModParam issueMod ,
                                    ModParam issueAMod )
{
 if( NDfct.size() < nms.size() )
  throw( std::invalid_argument( "SingleFlowDCRBlock::chg_dfcts: the span is "
                                "shorter than the Subset" ) );

 auto NDfct_it = NDfct.begin();

 if( B.empty() ) {
  if( std::all_of( NDfct_it , NDfct_it + nms.size() ,
                   []( c_double dfct ) { return( dfct == 0 ); } ) )
   return;

  B.assign( get_MaxNNodes() , 0 );
  }

 Index ndiff = countdiff( B , nms , NDfct_it , get_NNodes() );
 if( ! ndiff )
  return;

 if( not_dry_run( issueAMod ) && ( AR & HasFlw ) ) {
  // change abstract and physical representation together - - - - - - - - - -
  // in the meantime, if so instructed also issue abstract Modification

  not_ModBlock( issueAMod );
  auto ampar = open_if_needed( issueAMod , ndiff );

  for( auto i : nms ) {
   if( B[ i ] != *NDfct_it ) {
    B[ i ] = *NDfct_it;
    E[ i ].set_both( *NDfct_it , ampar );
    }
   ++NDfct_it;
   }

  close_if_needed( ampar , ndiff );
  }
 else
  // only change the physical representation- - - - - - - - - - - - - - - - -
  if( not_dry_run( issueMod ) )
   copyidx( B , nms , NDfct_it );

 // TODO: eliminate from nms the "fake" changes

 // issue "physical Modification" - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eChgDfct ) ) ) {
  // ensure the names are ordered even if they were not so originally
  if( ! ordered )
   std::sort( nms.begin() , nms.end() );

  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockSbstMod >(
    this , SingleFlowDCRBlockMod::eChgDfct , std::move( nms ) ) ,
   Observer::par2chnl( issueMod ) );
  }

#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::chg_dfcts( subset ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_dfct( double NDfct , Index nde ,
                                   ModParam issueMod ,
                                   ModParam issueAMod )
{
 if( nde >= get_NNodes() )
  throw( std::invalid_argument( "invalid node name" ) );

 if( B.empty() ) {
  if( ! NDfct )
   return;

  B.assign( get_NNodes() , 0 );
  }

 if( B[ nde ] == NDfct )
  return;

 if( not_dry_run( issueMod ) )
  B[ nde ] = NDfct; // change the physical representation- - - - - - - - - -

 if( not_dry_run( issueAMod ) && ( AR & HasFlw ) ) {
  // change the abstract representation - - - - - - - - - - - - - - - - - - -
  // in the meantime, if so instructed also issue abstract Modification
  E[ nde ].set_both( NDfct , issueAMod );
  }

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eChgDfct ) ) )
  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockRngdMod >(
    this , SingleFlowDCRBlockMod::eChgDfct , Range( nde , nde + 1 ) ) ,
   Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::chg_dfct )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::chg_st( Index ns , Index nt , ModParam issueMod ,
                                 ModParam issueAMod )
{
 if( ns >= get_NNodes() || nt >= get_NNodes() )
  throw( std::invalid_argument( "invalid node name" ) );

 // reset all node deficits to 0, then set node ns as the (unique) source
 // (deficit -1) and node nt as the (unique) sink (deficit +1); each change
 // is done via chg_dfct(), and therefore issues its own Modification
 for( Index i = 0 ; i < get_NNodes() ; ++i )
  chg_dfct( 0 , i , issueMod , issueAMod );

 chg_dfct( -1 , ns , issueMod , issueAMod );
 chg_dfct( 1 , nt , issueMod , issueAMod );

 } // end( SingleFlowDCRBlock::chg_st )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::close_arcs( Range rng , ModParam issueMod ,
                                     ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NArcs() );
 if( rng.second <= rng.first ) // nothing to change
  return;                      // cowardly (and silently) return

 // since the physical and abstract representation are the same, anything
 // that has to do with the abstract representation is skipped in the
 // "dry run" case; but the "physical Modification" is issued anyway

 if( not_dry_run( issueAMod ) ) {
  std::vector< ColVariable * > toclose;
  toclose.reserve( rng.second - rng.first );
  Index i = rng.first;

  // static part
  for( ; i < std::min( rng.second , get_NArcs() ) ; ++i )
   if( ! x[ i ].is_fixed() )
    toclose.push_back( &x[ i ] );

  if( toclose.empty() )
   return;

  // the physical and abstract representation are the same- - - - - - - - - -
  // change both (doh!), and if so instructed also issue abstract Modification

  not_ModBlock( issueAMod );
  auto ampar = open_if_needed( issueAMod , toclose.size() );

  for( auto vi : toclose ) {
   vi->set_value( 0 );
   vi->is_fixed( true , ampar );
   }

  close_if_needed( ampar , toclose.size() );
  }

 f_cond_lower = dNAN; // reset conditional bounds

 // TODO: if some changes are "fake", restrict the range

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eCloseArc ) ) )
  Block::add_Modification( std::make_shared< SingleFlowDCRBlockRngdMod >(
                            this , SingleFlowDCRBlockMod::eCloseArc , rng ) ,
                           Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::close_arcs( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::close_arcs( Subset && nms , bool ordered ,
                                     ModParam issueMod , ModParam issueAMod )
{
 if( nms.empty() )
  return;

 // ensure the names are ordered even if they were not so originally
 if( ! ordered )
  std::sort( nms.begin() , nms.end() );

 if( nms.back() >= get_NArcs() )
  throw( std::invalid_argument( "invalid arc name" ) );

 // since the physical and abstract representation are the same, anything
 // that has to do with the abstract representation is skipped in the
 // "dry run" case; but the "physical Modification" is issued anyway

 if( not_dry_run( issueAMod ) ) {
  std::vector< ColVariable * > toclose;
  toclose.reserve( nms.size() );

  // static part
  auto nit = nms.begin();
  for( ; ( nit != nms.end() ) && ( *nit < get_NArcs() ) ; ++nit )
   if( ! x[ *nit ].is_fixed() )
    toclose.push_back( &x[ *nit ] );

  if( toclose.empty() )
   return;

  // the physical and abstract representation are the same- - - - - - - - - -
  // change both (doh!), and if so instructed also issue abstract Modification

  not_ModBlock( issueAMod );
  auto ampar = open_if_needed( issueAMod , toclose.size() );

  for( auto vi : toclose ) {
   vi->set_value( 0 );
   vi->is_fixed( true , ampar );
   }

  close_if_needed( ampar , toclose.size() );
  }

 f_cond_lower = dNAN; // reset conditional bounds

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eCloseArc ) ) )
  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockSbstMod >(
    this , SingleFlowDCRBlockMod::eCloseArc , std::move( nms ) ) ,
   Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::close_arcs( subset ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::close_arc( Index arc , ModParam issueMod ,
                                    ModParam issueAMod )
{
 if( arc >= get_NArcs() )
  throw( std::invalid_argument( "invalid arc name" ) );

 // since the physical and abstract representation are the same, anything
 // that has to do with the abstract representation is skipped in the
 // "dry run" case; but the "physical Modification" is issued anyway

 if( not_dry_run( issueAMod ) ) {
  auto xa = i2p_x( arc );

  if( xa->is_fixed() )
   return;

  xa->set_value( 0 );

  // the physical and abstract representation are the same- - - - - - - - - -
  // change both (doh!), and if so instructed also issue abstract Modification

  xa->is_fixed( true , un_ModBlock( issueAMod ) );
  }

 f_cond_lower = dNAN; // reset conditional bounds

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eCloseArc ) ) )
  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockRngdMod >(
    this , SingleFlowDCRBlockMod::eCloseArc , Range( arc , arc + 1 ) ) ,
   Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::close_arc )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::open_arcs( Range rng , ModParam issueMod ,
                                    ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NArcs() );
 if( rng.second <= rng.first ) // nothing to change
  return;                      // cowardly (and silently) return

 // since the physical and abstract representation are the same, anything
 // that has to do with the abstract representation is skipped in the
 // "dry run" case; but the "physical Modification" is issued anyway

 if( not_dry_run( issueAMod ) ) {
  std::vector< ColVariable * > toopen;
  toopen.reserve( rng.second - rng.first );
  Index i = rng.first;

  // static part
  for( ; i < std::min( rng.second , get_NArcs() ) ; ++i )
   if( x[ i ].is_fixed() && ( ! std::isnan( C[ i ] ) ) )
    toopen.push_back( &x[ i ] );

  if( toopen.empty() )
   return;

  // the physical and abstract representation are the same- - - - - - - - - -
  // change both (doh!), and if so instructed also issue abstract Modification

  not_ModBlock( issueAMod );
  auto ampar = open_if_needed( issueAMod , toopen.size() );

  for( auto vi : toopen )
   vi->is_fixed( false , ampar );

  close_if_needed( ampar , toopen.size() );
  }

 f_cond_lower = dNAN; // reset conditional bounds

 // TODO: if some changes are "fake", restrict the range

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eOpenArc ) ) )
  Block::add_Modification( std::make_shared< SingleFlowDCRBlockRngdMod >(
                            this , SingleFlowDCRBlockMod::eOpenArc , rng ) ,
                           Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::open_arcs( range ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::open_arcs( Subset && nms , bool ordered ,
                                    ModParam issueMod , ModParam issueAMod )
{
 if( nms.empty() )
  return;

 // ensure the names are ordered even if they were not so originally
 if( ! ordered )
  std::sort( nms.begin() , nms.end() );

 if( nms.back() >= get_NArcs() )
  throw( std::invalid_argument( "invalid arc name" ) );

 // since the physical and abstract representation are the same, anything
 // that has to do with the abstract representation is skipped in the
 // "dry run" case; but the "physical Modification" is issued anyway

 if( not_dry_run( issueAMod ) ) {
  std::vector< ColVariable * > toopen;
  toopen.reserve( nms.size() );

  // static part
  auto nit = nms.begin();
  for( ; ( nit != nms.end() ) && ( *nit < get_NArcs() ) ; ++nit )
   if( x[ *nit ].is_fixed() && ( ! std::isnan( C[ *nit ] ) ) )
    toopen.push_back( &x[ *nit ] );

  if( toopen.empty() )
   return;

  // the physical and abstract representation are the same- - - - - - - - - -
  // change both (doh!), and if so instructed also issue abstract Modification

  not_ModBlock( issueAMod );
  auto ampar = open_if_needed( issueAMod , toopen.size() );

  for( auto vi : toopen )
   vi->is_fixed( false , ampar );

  close_if_needed( ampar , toopen.size() );
  }

 f_cond_lower = dNAN; // reset conditional bounds

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eOpenArc ) ) )
  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockSbstMod >(
    this , SingleFlowDCRBlockMod::eOpenArc , std::move( nms ) ) ,
   Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::open_arcs( subset ) )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::open_arc( Index arc , ModParam issueMod ,
                                   ModParam issueAMod )
{
 if( arc >= get_NArcs() )
  throw( std::invalid_argument( "invalid arc name" ) );

 // since the physical and abstract representation are the same, anything
 // that has to do with the abstract representation is skipped in the
 // "dry run" case; but the "physical Modification" is issued anyway

 if( not_dry_run( issueAMod ) ) {
  auto xa = i2p_x( arc );

  if( ( ! xa->is_fixed() ) || std::isnan( C[ arc ] ) )
   return;

  // the physical and abstract representation are the same- - - - - - - - - -
  // change both (doh!), and if so instructed also issue abstract Modification

  xa->is_fixed( false , un_ModBlock( issueAMod ) );
  }

 f_cond_lower = dNAN; // reset conditional bounds

 // issue "physical Modification" - - - - - - -
 if( issue_pmod( issueMod , SingleFlowDCRBlockMod::changes_of(
                 SingleFlowDCRBlockMod::eOpenArc ) ) )
  Block::add_Modification(
   std::make_shared< SingleFlowDCRBlockRngdMod >(
    this , SingleFlowDCRBlockMod::eOpenArc , Range( arc , arc + 1 ) ) ,
   Observer::par2chnl( issueMod ) );
#if CHECK_DS
 CheckAbsVSPhys();
#endif

 } // end( SingleFlowDCRBlock::open_arc )

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::guts_of_destructor( void )
{
 // clear() all Constraint to ensure that they do not bother to un-register
 // themselves from Variable that are going to be deleted anyway

 // clear the bound constraints
 Constraint::clear( UB ); // static

 // clear the flow conservation constraints
 Constraint::clear( E ); // static
 Constraint::clear( path_acyclic );

 DCR_cnst.clear();
 Constraint::clear( Indicator_cnst_rmin );
 Constraint::clear( Indicator_cnst_r1 );
 Constraint::clear( Indicator_cnst_r2 );
 Constraint::clear( PC_cuts );
 Constraint::clear( PC_cuts_min );

 cone_min_cnst.clear();
 Constraint::clear( cone_cnst );

 c.clear(); // clear the Objective

 // delete all Variable
 x.clear(); // static
 r.clear();
 theta.clear();
 path_order.clear();

 U.clear();
 C.clear();
 B.clear();
 NodeDelays.clear();
 LinkDelays.clear();

 // explicitly reset all Constraint and Variable
 // this is done for the case where this method is called prior to re-loading
 // a new instance: if not, the new representation would be added to the
 // (no longer current) one
 reset_static_constraints();
 reset_static_variables();
 reset_dynamic_constraints();
 reset_dynamic_variables();
 reset_objective();

 AR = 0;

 } // end( SingleFlowDCRBlock::guts_of_destructor )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::guts_of_add_Modification( p_Mod mod , ChnlName chnl )
{
 // A coefficient index is an index in the Function, not an arc number.
 // In particular LDRS adds x[] after r[] and may modify a mixed subset.
 // Only r[] coefficients belong to the physical C vector; routing costs
 // remain in the abstract Objective and are read by get_x_obj_coeff().
 auto mirror_costs = [ this , chnl ]( LinearFunction * function ,
                                     const Subset & positions ) {
  Subset arcs;
  Vec_double costs;
  std::unordered_map< const Variable * , Index > rate_index;
  bool indexed = false;
  for( const auto pos : positions ) {
   if( pos >= function->get_num_active_var() )
    throw( std::invalid_argument( "invalid Objective coefficient index" ) );
   const auto var = function->get_active_var( pos );
   Index arc = pos;
   if( arc >= r.size() || var != & r[ arc ] ) {
    if( ! indexed ) {
     for( Index a = 0 ; a < r.size() ; ++a ) rate_index.emplace( & r[ a ] , a );
     indexed = true;
     }
    const auto it = rate_index.find( var );
    if( it == rate_index.end() ) continue;
    arc = it->second;
    }
   arcs.push_back( arc );
   costs.push_back( function->get_coefficient( pos ) );
   }
  f_cond_lower = f_cond_upper = dNAN;
  if( ! arcs.empty() )
   chg_costs( MF_dbl_sp( costs ) , std::move( arcs ) , false ,
              make_par( eNoBlck , chnl ) , eDryRun );
  };
 // process abstract Modification - - - - - - - - - - - - - - - - - - - - - -
 /* This requires to patiently sift through the possible Modification types
  * to find what this Modification exactly is and appropriately mirror the
  * changes to the "abstract representation" to the "physical one".
  *
  * Note that since SingleFlowDCRBlock is a "leaf" Block (has no sub-Block),
  * this
  * method does not have to deal with GroupModification since these are
  * produced by Block::add_Modification(), but this method is called
  * *before* that one is.
  *
  * As an important consequence,
  *
  *   THE STATE OF THE DATA STRUCTURE IN SingleFlowDCRBlock WHEN THIS METHOD IS
  *   EXECUTED IS PRECISELY THE ONE IN WHICH THE Modification WAS ISSUED:
  *   NO COMPLICATED OPERATIONS (Variable AND/OR Constraint BEING
  *   ADDED/REMOVED ...) CAN HAVE BEEN PERFORMED IN THE MEANTIME
  *
  * This assumption drastically simplifies some of the logic here.*/

 // C05FunctionModVarsAddd - - - - - - - - - - - - - - - - - - - - - - - - -
 // Solvers may append routing terms without adding physical arcs. Their
 // coefficients stay in the Objective; cached objective bounds are stale.
 if( const auto tmod = dynamic_cast< C05FunctionModVarsAddd * >( mod ) ) {
  if( ! ( AR & HasObj ) )
   throw(
    std::invalid_argument( "Modification to non-constructed Objective" ) );

  auto lfo = static_cast< LinearFunction * const >( tmod->function() );

  if( static_cast< LinearFunction * const >( c.get_function() ) != lfo ) {
   throw( std::invalid_argument( "Modification to non-Objective" ) );
   return;
   }

  f_cond_lower = f_cond_upper = dNAN;

  return;
  }

 // C05FunctionModLinRngd - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( const auto tmod = dynamic_cast< C05FunctionModLinRngd * >( mod ) ) {
  if( ! ( AR & HasObj ) )
   throw(
    std::invalid_argument( "Modification to non-constructed Objective" ) );

  auto lfo = static_cast< LinearFunction * const >( tmod->function() );
  if( static_cast< LinearFunction * const >( c.get_function() ) != lfo )
   throw( std::invalid_argument( "Modification to non-Objective" ) );

  if( tmod->range().first > tmod->range().second ||
      tmod->range().second > lfo->get_num_active_var() )
   throw( std::invalid_argument( "invalid Objective coefficient range" ) );
  Subset positions( tmod->range().second - tmod->range().first );
  std::iota( positions.begin() , positions.end() , tmod->range().first );
  mirror_costs( lfo , positions );

  return;
  }

 // C05FunctionModLinSbst - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( const auto tmod = dynamic_cast< C05FunctionModLinSbst * >( mod ) ) {
  if( ! ( AR & HasObj ) )
   throw(
    std::invalid_argument( "Modification to non-constructed Objective" ) );

  auto lfo = static_cast< LinearFunction * const >( tmod->function() );
  if( static_cast< LinearFunction * const >( c.get_function() ) != lfo )
   throw( std::invalid_argument( "Modification to non-Objective" ) );

  mirror_costs( lfo , tmod->subset() );
  return;
  }

 // RowConstraintMod- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( const auto tmod = dynamic_cast< RowConstraintMod * >( mod ) ) {
  if( ! ( AR & HasFlw ) )
   throw(
    std::invalid_argument( "Modification to non-constructed Constraint" ) );

  if( tmod->type() == RowConstraintMod::eChgRHS ) {
   auto cp = dynamic_cast< LB0Constraint * const >( tmod->constraint() );
   if( ! cp )
    throw( std::invalid_argument( "invalid Modification to Constraint" ) );

   chg_ucap( cp->get_rhs() , p2i_ub( cp ) , make_par( eNoBlck , chnl ) ,
             eDryRun );
   // A direct edit of the redundant bound changes physical capacity too;
   // keep the routing link, delay coefficient and r_min big-M consistent.
   update_abstract_capacity( p2i_ub( cp ) , cp->get_rhs() ,
                             make_par( eNoBlck , chnl ) );
   return;
   }

  if( tmod->type() == RowConstraintMod::eChgBTS ) {
   auto cp = static_cast< FRowConstraint * const >( tmod->constraint() );
   if( ! cp )
    throw( std::invalid_argument( "invalid Modification to Constraint" ) );

   chg_dfct( cp->get_rhs() , p2i_e( cp ) , make_par( eNoBlck , chnl ) ,
             eDryRun );
   return;
   }

  if( tmod->type() == RowConstraintMod::eChgLHS ) {
   std::cout << "LHS";
   return;
   }

  if( tmod->type() == RowConstraintMod::eChgBTS ) {
   std::cout << "BTS";
   return;
   }

  if( tmod->type() == RowConstraintMod::eRowConstModLastParam ) {
   return;
   }

  throw( std::invalid_argument( "illegal Modification to Constraint" ) );
  }

 // VariableMod - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( const auto tmod = dynamic_cast< VariableMod * >( mod ) ) {
  auto xi = dynamic_cast< const ColVariable * >( tmod->variable() );
  if( ! xi )
   throw( std::logic_error( "Modification to wrong type of Variable" ) );
  /*
  if( ( xi->get_type() != ColVariable::kNonNegative ) &&
      ( xi->get_type() != ColVariable::kNatural ) )
   throw( std::logic_error( "changing type of flow Variable not allowed" ) );
   */

  auto i = p2i_x( xi );
  if( std::isnan( C[ i ] ) )
   throw( std::logic_error( "[un]fixing deleted arc not allowed" ) );
  // fixing is closing the arc, i.e. a flow of 0: any other value is one
  // the arc cannot be told to carry
  if( xi->is_fixed() && ( xi->get_value() != 0 ) )
   throw( std::invalid_argument( "SingleFlowDCRBlock::guts_of_add_"
				 "Modification: flow Variable of arc " +
				 std::to_string( i ) +
				 " fixed at " +
				 std::to_string( xi->get_value() ) +
				 ", only 0 (closing the arc) is allowed" ) );
  if( xi->is_fixed() )
   close_arc( i , make_par( eNoBlck , chnl ) , eDryRun );
  else
   open_arc( i , make_par( eNoBlck , chnl ) , eDryRun );

  return;
  }

 ///  ///////////throw( std::invalid_argument( "unsupported Modification to
 /// SingleFlowDCRBlock" ) );

 } // end( SingleFlowDCRBlock::guts_of_add_Modification )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlock::compute_conditional_bounds( void )
{
 f_cond_lower = f_cond_upper = 0;

 auto tC = C.begin();
 auto tU = U.begin();

 for( ; tC < C.end() ; ++tC , ++tU ) {
  if( *tC == 0 )
   continue;

  if( *tC < 0 ) {
   if( *tU == Inf< double >() ) {
    f_cond_lower = -Inf< double >();
    break;
    }
   else
    f_cond_lower += *tC * ( *tU );
   }
  else if( *tU == Inf< double >() ) {
   f_cond_upper = Inf< double >();
   break;
   }
  else
   f_cond_upper += *tC * ( *tU );
  }

 if( f_cond_lower > -Inf< double >() ) {
  for( ; tC < C.end() ; ++tC , ++tU )
   if( *tC < 0 ) {
    if( *tU == Inf< double >() ) {
     f_cond_lower = -Inf< double >();
     break;
     }
    else
     f_cond_lower += *tC * ( *tU );
   }
  }

 if( f_cond_upper < Inf< double >() ) {
  for( ; tC < C.end() ; ++tC , ++tU )
   if( *tC > 0 ) {
    if( *tU == Inf< double >() ) {
     f_cond_upper = Inf< double >();
     break;
     }
    else
     f_cond_upper += *tC * ( *tU );
   }
  }
 } // end( SingleFlowDCRBlock::compute_conditional_bounds )

/*--------------------------------------------------------------------------*/

#ifndef NDEBUG

void SingleFlowDCRBlock::CheckAbsVSPhys( void )
{
 // check that the (part that has actually been constructed of the) abstract
 // representation coincides with the physical representation

 // check variables, these are always there - - - - - - - - - - - - - - - - -
 if( x.size() != get_NArcs() )
  std::cerr << "x.size() != NArcs" << std::endl;

 // check flow constraints- - - - - - - - - - - - - - - - - - - - - - - - - -
 if( AR & HasFlw ) {
  if( E.size() != get_NNodes() )
   std::cerr << "E.size() != NNodes" << std::endl;

  Subset NRIncid( get_NNodes() , 0 );

  Index objbnd = 0; // number of actives between obj and bound
  if( AR & HasBnd )
   ++objbnd;
  if( AR & HasObj )
   ++objbnd;
  Index expnc = 2 + objbnd; // total number of active stuff per variable

  // static arcs
  Index a = 0;
  for( auto xi = x.begin() ; a < get_NArcs() ; ++a , ++xi ) {
   if( is_deleted( a ) ) {
    std::cerr << "static arc " << a << " deleted" << std::endl;
    continue;
    }

   if( xi->get_num_active() != expnc )
    std::cerr << "arc " << a << " active in " << xi->get_num_active()
              << " constraints" << std::endl;

   Index sna = SN[ a ];
   if( ! sna )
    std::cerr << "SN[ " << a << " ] == 0" << std::endl;
   else
    --sna;
   if( sna >= get_NArcs() )
    std::cerr << "SN[ " << a << " ] == " << sna << " >= |A|" << std::endl;

   if( ( SN[ a ] > 0 ) && ( sna < get_NArcs() ) ) {
    ++NRIncid[ sna ];
    auto snc = get_lfc( i2p_e( sna ) );
    auto sni = snc->is_active( &( *xi ) );
    if( sni >= snc->get_num_active_var() )
     std::cerr << "static arc " << a
               << " absent in flow constraint for SN[ a ] == " << sna
               << std::endl;
    }

   Index ena = EN[ a ];
   if( ! ena )
    std::cerr << "EN[ " << a << " ] == 0" << std::endl;
   else
    --ena;
   if( ena >= get_NArcs() )
    std::cerr << "EN[ " << a << " ] == " << ena << " >= |A|" << std::endl;

   if( ( EN[ a ] > 0 ) && ( ena < get_NArcs() ) ) {
    ++NRIncid[ ena ];
    auto enc = get_lfc( i2p_e( ena ) );
    auto eni = enc->is_active( &( *xi ) );
    if( eni >= enc->get_num_active_var() )
     std::cerr << "static arc " << a
               << " absent in flow constraint for EN[ a ] == " << ena
               << std::endl;
    }
   }

  // static nodes
  Index n = 0;
  for( auto ni = E.begin() ; n < get_NNodes() ; ++n , ++ni ) {
   auto lni = get_lfc( &( *ni ) );
   if( lni->get_num_active_var() != NRIncid[ n ] )
    std::cerr << "active variables in static flow constraint " << n
              << " == " << lni->get_num_active_var()
              << " do not match with incident arcs " << NRIncid[ n ]
              << std::endl;
   }
  } // end( if( AR & HasFlw ) )

 // check bound constraints - - - - - - - - - - - - - - - - - - - - - - - - -
 if( AR & HasBnd ) {
  if( UB.size() != get_NArcs() )
   std::cerr << "UB.size() != NArcs" << std::endl;
  for( Index a = 0 ; a < std::min( UB.size() , r.size() ) ; ++a )
   if( UB[a].get_active_var(0) != &r[a] || UB[a].get_rhs() != get_U(a) )
    std::cerr << "static arc " << a << " has an inconsistent rate bound"
              << std::endl;
  } // end( if( AR & HasBnd ) )

 // check objective - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( AR & HasObj ) {
  auto lfo = get_lfo();
  if( lfo->get_num_active_var() != get_NArcs() )
   std::cerr << "objective has " << lfo->get_num_active_var()
             << " variables while |A| = " << get_NArcs() << std::endl;

  Index a = 0;
  for( auto & xi : x ) {
   if( lfo->is_active( &xi ) >= get_NArcs() )
    std::cerr << "static arc " << a << " absent from objective " << std::endl;
   ++a;
   }

  } // end( if( AR & HasObj ) )
 } // end( SingleFlowDCRBlock::CheckAbsVSPhys )

#endif

/*--------------------------------------------------------------------------*/
/*------------------ METHODS OF SingleFlowDCRBlockChange -------------------*/
/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlockChange::deserialize( const netCDF::NcGroup & group )
{
 auto ftype = group.getAtt( "SingleFlowDCRBlock_chg_type" );
 auto farc = group.getAtt( "arc" );
 if( ftype.isNull() || farc.isNull() )
  throw( std::invalid_argument( "SingleFlowDCRBlockChange::deserialize: "
                                "type or arc not found" ) );
 ftype.getValues( &f_type );
 unsigned long long arc;
 farc.getValues( &arc );
 f_arc = Block::Index( arc );

 } // end( SingleFlowDCRBlockChange::deserialize )

/*--------------------------------------------------------------------------*/

void SingleFlowDCRBlockChange::serialize( netCDF::NcGroup & group ) const
{
 // always call the method of the base class first
 Change::serialize( group );

 group.putAtt( "SingleFlowDCRBlock_chg_type" , netCDF::NcInt() , f_type );
 group.putAtt( "arc" , netCDF::NcUint64() ,
               static_cast< unsigned long long >( f_arc ) );

 } // end( SingleFlowDCRBlockChange::serialize )

/*--------------------------------------------------------------------------*/

Change * SingleFlowDCRBlockChange::apply( Block * block , bool doUndo ,
                                          ModParam issueMod ,
                                          ModParam issueAMod )
{
 auto DCRB = dynamic_cast< SingleFlowDCRBlock * >( block );
 if( ! DCRB )
  throw( std::invalid_argument( "SingleFlowDCRBlockChange::apply: block "
                                "is not a SingleFlowDCRBlock" ) );
 if( f_arc >= DCRB->get_NArcs() )
  throw( std::invalid_argument( "SingleFlowDCRBlockChange::apply: invalid "
                                "arc " + std::to_string( f_arc ) ) );

 // the undo puts the arc back as it is now, whatever the Change does
 Change * undo = nullptr;
 if( doUndo )
  undo = new SingleFlowDCRBlockChange( DCRB->is_closed( f_arc ) ? eCloseArc
                                                                : eOpenArc ,
                                       f_arc );
 switch( f_type ) {
  case( eCloseArc ):
   DCRB->close_arc( f_arc , issueMod , issueAMod );
   break;
  case( eOpenArc ):
   DCRB->open_arc( f_arc , issueMod , issueAMod );
   break;
  default:
   delete undo;
   throw( std::invalid_argument( "SingleFlowDCRBlockChange::apply: invalid "
                                 "type " + std::to_string( f_type ) ) );
  }

 return( undo );

 } // end( SingleFlowDCRBlockChange::apply )

/*--------------------------------------------------------------------------*/
/*-------------------------- METHODS OF DCRSolution ------------------------*/
/*--------------------------------------------------------------------------*/

void DCRSolution::deserialize( const netCDF::NcGroup & group )
{
 netCDF::NcDim na = group.getDim( "NumArcs" );
 if( na.isNull() )
  v_x.clear();
 else {
  netCDF::NcVar fs = group.getVar( "ArcSolution" );
  if( fs.isNull() )
   v_x.clear();
  else {
   v_x.resize( na.getSize() );
   fs.getVar( v_x.data() );
   }
  }

 if( na.isNull() )
  v_r.clear();
 else {
  netCDF::NcVar fs = group.getVar( "FlowSolution" );
  if( fs.isNull() )
   v_r.clear();
  else {
   v_r.resize( na.getSize() );
   fs.getVar( v_r.data() );
   }
  }
 } // end( DCRSolution::deserialize )

/*--------------------------------------------------------------------------*/

void DCRSolution::read( const Block * block )
{
 auto DCRB = dynamic_cast< const SingleFlowDCRBlock * >( block );
 if( ! DCRB )
  throw( std::invalid_argument( "block is not a SingleFlowDCRBlock" ) );

 // read flows- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_x.empty() ) {
  if( v_x.size() < DCRB->get_NArcs() )
   v_x.resize( DCRB->get_NArcs() );

  DCRB->get_x( v_x.begin() );
  }

 // read potentials - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_r.empty() ) {
  if( v_r.size() < DCRB->get_NArcs() )
   v_r.resize( DCRB->get_NArcs() );

  DCRB->get_r( v_r.begin() );
  }
 } // end( DCRSolution::read )

/*--------------------------------------------------------------------------*/

void DCRSolution::write( Block * block )
{
 auto DCRB = dynamic_cast< SingleFlowDCRBlock * >( block );
 if( ! DCRB )
  throw( std::invalid_argument( "block is not a SingleFlowDCRBlock" ) );

 // write flows - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_x.empty() ) {
  if( v_x.size() < DCRB->get_NArcs() )
   throw( std::invalid_argument( "incompatible flow size" ) );

  DCRB->set_x( v_x.begin() );
  }

 if( ! v_r.empty() ) {
  if( v_r.size() < DCRB->get_NArcs() )
   throw( std::invalid_argument( "incompatible flow size" ) );

  DCRB->set_r( v_r.begin() );
  }
 } // end( DCRSolution::write )

/*--------------------------------------------------------------------------*/

void DCRSolution::serialize( netCDF::NcGroup & group ) const
{
 // always call the method of the base class first
 Solution::serialize( group );

 std::vector< size_t > startp = { 0 };

 if( ! v_x.empty() ) {
  netCDF::NcDim na = group.addDim( "NumArcs" , v_x.size() );

  std::vector< size_t > countpa = { v_x.size() };

  ( group.addVar( "ArcSolution" , netCDF::NcDouble() , na ) )
   .putVar( startp , countpa , v_x.data() );
  }

 if( ! v_r.empty() ) {
  netCDF::NcDim na = group.addDim( "NumArcs" , v_x.size() );

  std::vector< size_t > countpa = { v_r.size() };

  ( group.addVar( "FlowSolution" , netCDF::NcDouble() , na ) )
   .putVar( startp , countpa , v_r.data() );
  }

 } // end( DCRSolution::serialize )

/*--------------------------------------------------------------------------*/

DCRSolution * DCRSolution::scale( double factor ) const
{
 auto * sol = DCRSolution::clone( true );

 if( ! v_x.empty() )
  for( SingleFlowDCRBlock::Index i = 0 ; i < v_x.size() ; ++i )
   sol->v_x[ i ] = v_x[ i ] * factor;

 if( ! v_r.empty() )
  for( SingleFlowDCRBlock::Index i = 0 ; i < v_r.size() ; ++i )
   sol->v_r[ i ] = v_r[ i ] * factor;

 return( sol );

 } // end( DCRSolution::scale )

/*--------------------------------------------------------------------------*/

void DCRSolution::sum( const Solution * solution , double multiplier )
{
 auto DCRS = dynamic_cast< const DCRSolution * >( solution );
 if( ! DCRS )
  throw( std::invalid_argument( "solution is not a DCRSolution" ) );

 if( ! v_x.empty() ) {
  if( v_x.size() != DCRS->v_x.size() )
   throw( std::invalid_argument( "incompatible flow size" ) );

  for( SingleFlowDCRBlock::Index i = 0 ; i < v_x.size() ; ++i )
   v_x[ i ] += DCRS->v_x[ i ] * multiplier;
  }

 if( ! v_r.empty() ) {
  if( v_r.size() != DCRS->v_r.size() )
   throw( std::invalid_argument( "incompatible reserve size" ) );

  for( SingleFlowDCRBlock::Index i = 0 ; i < v_r.size() ; ++i )
   v_r[ i ] += DCRS->v_r[ i ] * multiplier;
  }
 } // end( DCRSolution::sum )

/*--------------------------------------------------------------------------*/

DCRSolution * DCRSolution::clone( bool empty ) const
{
 auto * sol = new DCRSolution();

 if( empty ) {
  if( ! v_x.empty() )
   sol->v_x.resize( v_x.size() );

  if( ! v_r.empty() )
   sol->v_r.resize( v_r.size() );
  }
 else {
  sol->v_x = v_x;
  sol->v_r = v_r;
  }

 return( sol );

 } // end( DCRSolution::clone )

/*--------------------------------------------------------------------------*/
/*------------------- End File SingleFlowDCRBlock.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
