/*--------------------------------------------------------------------------*/
/*---------------------------- File SPT.h ----------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class SPT, which computes a Shortest Path Tree from a
 * single source on a directed graph.
 *
 * SPT is the elementary building block used by DCRLagrangianSolver to
 * evaluate the Lagrangian relaxation of the (single-flow) Delay-Constrained
 * Routing problem: for a given value of the Lagrangian multiplier, the
 * subproblem reduces to finding a shortest path (in terms of "reduced"
 * arc costs) from the flow's source to every other node, which is exactly
 * what this class does.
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

/*<SPT for directed graphs with a single source*/

/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef SPT_H
#define SPT_H

#include "DCRDeadline.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/
#include <limits>

#include <vector>
#include <memory>

/*--------------------------------------------------------------------------*/
/*------------------------------- CLASS SPT --------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// Shortest Path Tree from a single source, directed graph, general costs
/** SPT computes a Shortest Path Tree from a given source node s to all
 * other nodes of a directed graph with arbitrary (possibly negative) real
 * arc costs, and in particular the shortest s-t path to a given sink node
 * t. FIFO label correction preserves the usual ordering and speed. A bounded
 * Bellman-Ford fallback uses synchronous rounds and detects reachable negative
 * cycles on the nth round. Unreachable sinks have status Infeasible;
 * negative cycles have status Unbounded, and invalid/nonfinite data or
 * inconsistent predecessor chains have status Error. A deadline sets
 * Interrupted and throws DCRDeadline::Expired. Only OK exposes a path. */

class SPT : public DCRDeadlineCheck
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

public:
/*--------------------------------------------------------------------------*/
/*--------------------------- Inf() and Eps() ------------------------------*/
/*--------------------------------------------------------------------------*/
 /** Very small class to simplify extracting the "+ infinity" value for a
    basic type; just use Inf<type>(). */

 template < typename T > class Inf
 {
 public:
  Inf() {}
  operator T() { return( std::numeric_limits< T >::max() ); }
 };

/*--------------------------------------------------------------------------*/
 /** Very small class to simplify extracting the "machine epsilon" for a
    basic type; just use Eps<type>(). */

 template < typename T > class Eps
 {
 public:
  Eps() {}
  operator T() { return( std::numeric_limits< T >::epsilon() ); }
  };

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Public types
  *  @{ */

 /// status of the Shortest Path computation
 enum Status {
  OK ,         ///<  solver found a feasible solution
  Infeasible , ///< sink unreachable from the source
  Unbounded ,  ///< reachable negative cycle; no shortest-path certificate
  Error ,      ///< invalid data, nonfinite arithmetic or broken predecessor chain
  Interrupted  ///< deadline expired; no path or labels are available
  };

/*--------------------------------------------------------------------------*/

 /// a simplified arc for SPT: only cost, start and end node
 struct SPTLink
 {
  int startnode; ///< index of the tail node of the arc
  int endnode;   ///< index of the head node of the arc
  double cost;   ///< (possibly negative) cost/length of the arc

  double rstar; // not very useful in SP, but avoids a double check
                // on input and output for the Lagrangian solution.
  };

 /// Immutable exact trees at one fixed set of costs. Arc IDs survive the
 /// renumbering of a reduced graph after deletions.
 struct TreeState {
  std::vector<double> distance;
  std::vector<int> predecessor;
  bool exact = false;
  std::vector<std::vector<int>> children;
 };
 struct State {
  int nodes = 0, source = -1, sink = -1;
  std::vector<SPTLink> links;
  std::vector<int> arc_ids;
  TreeState forward, backward;
 };
 struct ReoptStats {
  std::size_t fresh = 0, forward_repairs = 0, backward_repairs = 0;
  std::size_t affected_nodes = 0, rejected = 0, cutoffs = 0;
  std::size_t tree_builds = 0;
  std::size_t detours = 0;
  std::size_t partial_repairs = 0, repair_pruned = 0, bidirectional_searches = 0;
 };
 void setArcIds(const std::vector<int> & ids) {
  if(arc_ids!=ids) {arc_ids=ids;mapped_state.reset();mapping_checked=false;}
 }
 void setWarmState(std::shared_ptr<const State> state) { warm_state=std::move(state); }
 std::shared_ptr<const State> getState(bool backward = true);
 const ReoptStats & getReoptStats() const { return reopt_stats; }
 /// A surviving path is only an upper bound; it never replaces an SP solve.
 void setBidirectional(bool on) {bidirectional=on;}
 void setCutoffPath(const std::vector<int> & path) { cutoff_path=path; }
 double getDistance() const;

 /** @} ---------------------------------------------------------------------*/
/*---------------------------- CONSTRUCTOR ---------------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Constructor
  *  @{ */

 /// constructor of SPT: initializes all data members to "empty"

 SPT( void );

 /** @} ---------------------------------------------------------------------*/
/*---------------------------------- METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Loading the data of the problem
  *  @{ */

 /// loads a new graph, source and sink node
 /** Loads a directed graph with nnodes nodes and nlinks arcs (links,
  * given as a vector of SPTLink), and sets sourcenode/sinknode as the
  * source/sink for the Shortest Path computation performed by Solve().
  * Any previously loaded instance is discarded. */

 virtual void LoadProblem( int nnodes , int nlinks ,
                           std::vector< SPTLink > links , int sourcenode ,
                           int sinknode );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// updates the arc costs, keeping the same topology
 /** Replaces the cost of every arc with the corresponding entry of
  * links (the topology, i.e., startnode/endnode of each arc, must be
  * unchanged), clearing any previously computed solution; meant to be
  * used to solve a sequence of instances differing only in the arc
  * costs (e.g., across Lagrangian iterations), without the overhead of
  * reloading the whole topology. */

 virtual void updCosts( std::vector< SPTLink > links );

 /** @} ---------------------------------------------------------------------*/
/*----------------------------------SOLVE-----------------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Solving the problem
  *  @{ */

 /// computes the Shortest Path Tree from the source node
 /** Runs a FIFO-queue label-correcting (Bellman-Ford-type) algorithm to
  * compute shortest distances from the source node to every other node,
  * and reconstructs the shortest s-t path (see getPath()). See the
  * general notes of the class for the details of the algorithm; sets
  * Infeasible for an unreachable sink, Unbounded for a reachable negative
  * cycle, and Error for invalid data or an inconsistent predecessor chain. */

 virtual void Solve();

 /** @} ---------------------------------------------------------------------*/
/*---------------------------------GET RESULTS------------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Reading the results
  *  @{ */

 /// returns the number of arcs (hops) of the optimal s-t path

 virtual int getNHops( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the status of the last Solve() call

 virtual Status getStatus( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the optimal s-t path as a list of arc indices
 /** Returns the sequence of arc indices (into the Links loaded by
  * LoadProblem()/updCosts()) forming the shortest path from the source
  * to the sink, in source-to-sink order. Note that if SPT is used on a
  * "reduced" subgraph (a subset of arcs of some larger graph), these
  * indices refer to the reduced graph and do *not* in general coincide
  * with the corresponding arc indices in the original, full graph. */

 virtual std::vector< int > getPath( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the dual solution of SP, i.e., the shortest-distance labels
 /** Returns, for every node, its shortest distance from the source (the
  * dual variables/node potentials of the Shortest Path LP). */

 virtual std::vector< double > getLabel( void );

 /** @} ---------------------------------------------------------------------*/
/*------------------------------ DESTRUCTOR --------------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Destructor
  *  @{ */

 /// destructor of SPT: releases all dynamically allocated memory

 ~SPT();

 /** @} ---------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

private:
 std::vector< SPTLink > Links;  ///< the arcs of the graph
 int numNodes;                  ///< number of nodes of the graph
 int numLinks;                  ///< number of arcs of the graph
 int nhops;                     ///< number of arcs of the optimal s-t path
 int s;                         //sourceindex.
 int t;                         //sinkindex.
 std::vector< int > Sol;        //indices of the s-t path that solves SP.
 std::vector< double > DualSol; //dual solution of SP (labels).
 Status stat; //to check for the presence of negative-cost cycles.

 /// adjOut[ h ] lists the indices (into Links) of every arc leaving node
 /// h, built once in copyDataArrays() from the topology alone (which
 /// updCosts() never changes) and reused by every subsequent Solve():
 /// without it, finding the arcs leaving a node requires scanning all of
 /// Links, turning what should be an O( out-degree ) step into an
 /// O( numLinks ) one repeated for every node dequeued
 std::vector< std::vector< int > > adjOut,adjIn;
 std::vector<int> arc_ids, predecessor_arc;
 TreeState backward_tree;
 bool forward_exact = false;
 std::shared_ptr<const State> warm_state;
 std::vector<int> cutoff_path;
 ReoptStats reopt_stats;
 bool repair_from(const State & state, bool backward, TreeState & result,
                  std::vector<int> & path, std::size_t & affected,
                  bool allow_cutoff = false);
 std::shared_ptr<const State> mapped_state;
 std::vector<int> current_of_old,old_of_current;
 bool mapping_checked=false,mapping_valid=false;
 bool prepare_repair_mapping();
 bool try_repair();
 bool try_cutoff();
 bool bidirectional=false;
 bool try_bidirectional();
 std::vector<int> detour_path();
 void ensure_forward_labels();

/*--------------------------------------------------------------------------*/
 /// deep-copies links into the Links data member and (re)builds adjOut
 void copyDataArrays( std::vector< SPTLink > links );

 /// clears all container data members (Links, Sol, DualSol, adjOut)
 void clean_up( void );

 }; // end( class( SPT ) )

/*--------------------------------------------------------------------------*/

#endif

/*--------------------------------------------------------------------------*/
/*----------------------------- End File SPT.h -----------------------------*/
/*--------------------------------------------------------------------------*/
