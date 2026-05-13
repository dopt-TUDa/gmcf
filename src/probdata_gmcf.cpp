/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                           */
/*    This file is part of the program RODES                                 */
/*                                                                           */
/*    an implementation of a Column Generation approach to solve the         */
/*    Generalized Min Cost Flow problem.                                     */
/*                                                                           */
/*    Copyright (C) 2024-  Discrete Optimization Group, TU Darmstadt         */
/*                                                                           */
/*                                                                           */
/*    Based on SCIP  --- Solving Constraint Integer Programs                 */
/*    Copyright (c) 2002-2024 Zuse Institute Berlin (ZIB)                    */
/*                                                                           */
/*    Both are licensed under the Apache License, Version 2.0.               */
/*                                                                           */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

/**@file   probdata_gmcf.cpp
 * @brief  handling of problem data
 * @author Marc Pfetsch
 * @author Jonas Alker
 */

#include "probdata_gmcf.h"
#include "graph.h"
#include "generate_model.h"

#include <scip/cons_linear.h>

// default values for parameters
#define DEFAULT_EDGE_FORMULATION        FALSE     /**<  Use edge formulation? */
#define DEFAULT_SUPER_NODES             TRUE      /**<  create super-source and super-target? */
#define DEFAULT_DISPLAY_SOLUTION        FALSE     /**<  should the solution be printed? */
#define DEFAULT_CROSSOVERBASICSOL       FALSE     /**<  crossover to basic solution in post processing */
#define DEFAULT_SENSITIVITIES           TRUE      /**<  create sensitivities in post processing */
#define DEFAULT_LAZYCAPCONSS            FALSE     /**<  model capacity constraints as lazy? */
#define DEFAULT_MAXNVARSWHILEPRICING    1         /**<  maximum number of paths generated per pricinground */

#define DEFAULT_MAXNPREDEMAND           0         /**<  maximum number of demand nodes such that predemand nodes get stored */

#define DEFAULT_CONSTANTCOST           -1         /**< constant cost value; -1: use costs from input file */
#define DEFAULT_CONSTANTEFF            -1         /**< constant efficiency value; -1: use effs from input file */

//! init problem data (allocate memory, init variables)
SCIP_EXPORT
SCIP_RETCODE GMCFinitProblem(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA**       probdata            /**< problem data structure */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );

   SCIP_CALL( SCIPallocBlockMemory(scip, probdata) );

   (*probdata)->G = nullptr;
   (*probdata)->n = 0;
   (*probdata)->m = 0;
   SCIP_CALL( SCIPaddBoolParam(scip, "gmcf/edgeformulation", "Use edge formulation?", \
      &(*probdata)->edgeformulation, TRUE, DEFAULT_EDGE_FORMULATION, nullptr, nullptr) );
   SCIP_CALL( SCIPaddBoolParam(scip, "gmcf/super_nodes", "Use super-source and super-target?", \
      &(*probdata)->super_nodes, TRUE, DEFAULT_SUPER_NODES, nullptr, nullptr) );
   SCIP_CALL( SCIPaddBoolParam(scip, "gmcf/displaysolution", "Should the solution be printed?", \
      &(*probdata)->displaysolution, TRUE, DEFAULT_DISPLAY_SOLUTION, nullptr, nullptr) );
   SCIP_CALL( SCIPaddBoolParam(scip, "gmcf/crossoverbasicsol", "Compute crossover to basic solution for edge-formulation?", \
      &(*probdata)->crossoverbasicsol, TRUE, DEFAULT_CROSSOVERBASICSOL, nullptr, nullptr) );
   SCIP_CALL( SCIPaddBoolParam(scip, "gmcf/sensitivities", "create sensitivities in post processing?", \
      &(*probdata)->sensitivities, TRUE, DEFAULT_SENSITIVITIES, nullptr, nullptr) );
   SCIP_CALL( SCIPaddBoolParam(scip, "gmcf/lazycapconss", "model capacity constraints as lazy?", \
      &(*probdata)->lazycapconss, TRUE, DEFAULT_LAZYCAPCONSS, nullptr, nullptr) );
   SCIP_CALL( SCIPaddIntParam(scip, "gmcf/maxnvarswhilepric", "maximum number of paths generated per pricinground", \
      &(*probdata)->maxnvarswhilepric, TRUE, DEFAULT_MAXNVARSWHILEPRICING, 0, INT_MAX, nullptr, nullptr) );
   SCIP_CALL( SCIPaddRealParam(scip, "gmcf/constantcost", "constant cost value; -1: use costs from input file", \
      &(*probdata)->constantcost, TRUE, DEFAULT_CONSTANTCOST, -1, SCIP_REAL_MAX, nullptr, nullptr) );
   SCIP_CALL( SCIPaddRealParam(scip, "gmcf/constanteff", "constant efficiency value; -1: use effs from input file", \
      &(*probdata)->constanteff, TRUE, DEFAULT_CONSTANTEFF, -1, 1, nullptr, nullptr) );

   (*probdata)->capconss = nullptr;
   (*probdata)->demcons = nullptr;
   (*probdata)->demandnodes = nullptr;
   (*probdata)->demandedges = nullptr;
   (*probdata)->ndemand = 0;
   (*probdata)->storedpredemand = FALSE;
   (*probdata)->predemandedges = nullptr;
   (*probdata)->npredemand = nullptr;
   SCIP_CALL( SCIPaddIntParam(scip, "gmcf/maxnpredemand", "maximum number of demand nodes such that predemands are stored and used for heur and pricer", \
      &(*probdata)->maxnpredemand, TRUE, DEFAULT_MAXNPREDEMAND, 0, 1000, nullptr, nullptr) );

   return SCIP_OKAY;
}

//! free problem data
static
SCIP_RETCODE freeProblem(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA**       probdata            /**< problem data structure */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );

   if ( ! (*probdata)->edgeformulation)
   {
      // demcons
      SCIP_CALL( SCIPreleaseCons(scip, &(*probdata)->demcons) );

      // capconss
      for ( unsigned int i = 0; i < (*probdata)->m; ++i )
         {
            SCIP_CALL( SCIPreleaseCons(scip, &((*probdata)->capconss[i])) );
         }
      SCIPfreeBlockMemoryArray(scip, &(*probdata)->capconss, (*probdata)->m);
   }
   // demandnodes
   SCIPfreeBlockMemoryArrayNull(scip, &(*probdata)->demandnodes, (*probdata)->ndemand);
   SCIPfreeBlockMemoryArrayNull(scip, &(*probdata)->demandedges, (*probdata)->ndemand);

   // no need to free ndemand

   // predemandedges and npredemand
   if ( (*probdata)->storedpredemand )
   {
      for ( unsigned int i = 0; i < (*probdata)->ndemand; ++i)
      {
         SCIPfreeBlockMemoryArrayNull(scip, &(*probdata)->predemandedges[i], (*probdata)->npredemand[i]);
      }
      SCIPfreeBlockMemoryArrayNull(scip, &(*probdata)->predemandedges, (*probdata)->ndemand);
      SCIPfreeBlockMemoryArrayNull(scip, &(*probdata)->npredemand, (*probdata)->ndemand);
   }

   return SCIP_OKAY;
}


//! free problem data
SCIP_EXPORT
SCIP_RETCODE GMCFfreeProblem(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA**       probdata,           /**< problem data structure */
   SCIP_Bool             original            /**< boolean indicating whether free original probdata or transformed */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );

   if ( original && (*probdata)->G != nullptr )
      delete (*probdata)->G;

   // no need to free n, m, edgeformulation, super_nodes, displaysolution

   SCIP_CALL( freeProblem(scip, probdata) );

   // path variable data:
   if ( original && ! (*probdata)->edgeformulation )
   {
      int nvars = SCIPgetNVars(scip);
      SCIP_Var** vars = SCIPgetVars(scip);
      for ( int i = 0; i < nvars; ++i)
      {
         SCIP_VARDATA* vardata = SCIPvarGetData(vars[i]);
         SCIPfreeMemoryNull(scip, &vardata);
      }
   }
   SCIPfreeBlockMemory(scip, probdata);

   return SCIP_OKAY;
}

//! transform problem data
static
SCIP_RETCODE transProblem(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        sourcedata,         /**< problem data structure */
   SCIP_PROBDATA**       targetdata          /**< pointer to transformed problem data structure */
   )
{
   assert( scip != nullptr );
   assert( sourcedata != nullptr );
   assert( targetdata != nullptr );

   if ( ! sourcedata->edgeformulation )
   {
      // capconss
      assert( sourcedata->capconss != nullptr );
      SCIP_CALL( SCIPallocBlockMemoryArray(scip, &((*targetdata)->capconss), sourcedata->m) );
      SCIP_CALL( SCIPtransformConss(scip, (int) sourcedata->m, sourcedata->capconss, (*targetdata)->capconss) );

      // demcons
      assert( sourcedata->demcons != nullptr );
      SCIP_CALL( SCIPtransformCons(scip, sourcedata->demcons, &((*targetdata)->demcons)) );
   }
   // demandnodes, demandedges
   assert( sourcedata->demandnodes != nullptr );
   assert( sourcedata->demandedges != nullptr );
   SCIP_CALL( SCIPduplicateBlockMemoryArray(scip, &((*targetdata)->demandnodes), sourcedata->demandnodes, sourcedata->ndemand) );
   SCIP_CALL( SCIPduplicateBlockMemoryArray(scip, &((*targetdata)->demandedges), sourcedata->demandedges, sourcedata->ndemand) );

   // ndemand
   (*targetdata)->ndemand = sourcedata->ndemand;

   // predemandedges and npredemand
   if ( sourcedata->storedpredemand )
   {
      assert( sourcedata->predemandedges != nullptr );
      assert( sourcedata->npredemand != nullptr );

      (*targetdata)->storedpredemand = TRUE;

      SCIP_CALL( SCIPallocBlockMemoryArray(scip, &(*targetdata)->predemandedges, sourcedata->ndemand) );
      for ( size_t i = 0; i < sourcedata->ndemand; ++i )
      {
         SCIP_CALL( SCIPduplicateBlockMemoryArray(scip, &(*targetdata)->predemandedges[i], sourcedata->predemandedges[i], sourcedata->npredemand[i]) );
      }
      SCIP_CALL( SCIPduplicateBlockMemoryArray(scip, &(*targetdata)->npredemand, sourcedata->npredemand, sourcedata->ndemand) );
   }

   return SCIP_OKAY;
}


//! transform problem data
SCIP_EXPORT
SCIP_RETCODE GMCFtransProblem(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        sourcedata,         /**< problem data structure */
   SCIP_PROBDATA**       targetdata          /**< pointer to transformed problem data structure */
   )
{
   assert( scip != nullptr );
   assert( sourcedata != nullptr );
   assert( targetdata != nullptr );

   SCIP_CALL( SCIPallocBlockMemory(scip, targetdata) );

   (*targetdata)->G = sourcedata->G;
   (*targetdata)->n = sourcedata->n;
   (*targetdata)->m = sourcedata->m;
   (*targetdata)->edgeformulation = sourcedata->edgeformulation;
   (*targetdata)->super_nodes = sourcedata->super_nodes;
   (*targetdata)->displaysolution = sourcedata->displaysolution;
   (*targetdata)->lazycapconss = sourcedata->lazycapconss;
   (*targetdata)->maxnvarswhilepric = sourcedata->maxnvarswhilepric;
   (*targetdata)->constantcost = sourcedata->constantcost;
   (*targetdata)->constanteff = sourcedata->constanteff;

   (*targetdata)->capconss = nullptr;
   (*targetdata)->demcons = nullptr;
   (*targetdata)->demandnodes = nullptr;
   (*targetdata)->demandedges = nullptr;
   (*targetdata)->ndemand = 0;
   (*targetdata)->storedpredemand = sourcedata->storedpredemand;
   (*targetdata)->predemandedges = nullptr;
   (*targetdata)->npredemand = nullptr;
   (*targetdata)->maxnpredemand = sourcedata->maxnpredemand;

   SCIP_CALL( transProblem(scip, sourcedata, targetdata) );

   return SCIP_OKAY;
}


//! get next integer from string s
static
SCIP_Longint getNextInt(
   char*&                s                   /**< string pointer (modified) */
   )
{
   // skip whitespace
   while ( isspace(*s) )
      ++s;

   // get number
   SCIP_Longint tmp = std::atoi(s);

   // skip number
   while ( (*s != 0) && (! isspace(*s)) )
      ++s;

   return tmp;
}


//! get next real from string s
static
SCIP_Real getNextReal(
   char*&                s                   /**< string pointer (modified) */
   )
{
   // skip whitespace
   while ( isspace(*s) )
      ++s;

   // get number
   SCIP_Real tmp = std::atof(s);

   // skip number
   while ( (*s != 0) && (! isspace(*s)) )
      ++s;

   return tmp;
}


//! create edges from super-source to supplies and from demands to super-target
static
SCIP_RETCODE createSuperEdges(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   Graph*                G,                  /**< boost graph structure */
   size_t*               nedges              /**< pointer to counter of already created edges*/
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( G != nullptr );
   assert( nedges != nullptr);

   size_t n = boost::num_vertices(*G);

   size_t ndemand = 0;

   // create edges from super-source and to super-target:
   VertexIterator vit, vend;
   for ( boost::tie(vit, vend) = boost::vertices(*G); vit != vend; ++vit )
   {
      SCIP_Real supply = boost::get(vertex_supply_t(), *G, *vit);
      if ( SCIPisGT(scip, supply, 0.0) && (int) *vit > 0 )
      {
         std::pair<Edge, bool> p = boost::add_edge((Vertex) 0, *vit, *G);

         boost::put(edge_cost_t(), *G, p.first, 0.0);
         boost::put(edge_pricercost_t(), *G, p.first, 0.0);
         boost::put(edge_efficiency_t(), *G, p.first, 1.0);
         boost::put(edge_upperbound_t(), *G, p.first, supply);
         boost::put(edge_pricercapacity_t(), *G, p.first, supply);
         ++(*nedges);
      }
      else if ( SCIPisLT(scip, supply, 0.0) && *vit < n - 1 )
      {
         std::pair<Edge, bool> p = boost::add_edge(*vit, (Vertex) (n - 1), *G);

         boost::put(edge_cost_t(), *G, p.first, 0.0);
         boost::put(edge_pricercost_t(), *G, p.first, 0.0);
         boost::put(edge_efficiency_t(), *G, p.first, 1.0);
         boost::put(edge_upperbound_t(), *G, p.first, -supply);
         boost::put(edge_pricercapacity_t(), *G, p.first, -supply);
         ++(*nedges);

         probdata->demandedges[ndemand] = p.first;
         ++ndemand;
      }
   }
   assert( ndemand == probdata->ndemand );
   return SCIP_OKAY;
}


//! checking edge properties values
static
SCIP_Retcode checkEdgeValues(
   SCIP*                 scip,               /**< SCIP pointer */
   const char*           filename,           /**< name of graph file */
   unsigned int          line,               /**< current line of file*/
   char*                 buffer,             /**< current buffer */
   SCIP_Longint          nn,                 /**< number of nodes from input file */
   SCIP_Longint          source,             /**< source from input file */
   SCIP_Longint          target,             /**< target from input file */
   SCIP_Real             lowerbound,         /**< lowerbound from input file */
   SCIP_Real             upperbound,         /**< upperbound from input file */
   SCIP_Real             edgecost,           /**< edgecost from input file */
   SCIP_Real             efficiency,         /**< efficiency from input file */
   SCIP_Real             designcost          /**< efficiency from input file */
   )
{
   assert( scip != nullptr );
   assert( filename != nullptr );
   assert( buffer != nullptr );

   if ( source < 0 || source >= nn || target < 0 || target >= nn )
   {
      SCIPerrorMessage("%s: line %u: Node number invalid!\n%s\n", filename, line, buffer);
      SCIPfreeBufferArray(scip, &buffer);
      return SCIP_INVALIDDATA;
   }
   if ( SCIPisGT(scip, lowerbound, upperbound) )
   {
      SCIPerrorMessage("%s: line %u: Edge bounds invalid! assert lb <= ub \n%s\n", filename, line, buffer);
      SCIPfreeBufferArray(scip, &buffer);
      return SCIP_INVALIDDATA;
   }
   if ( SCIPisLE(scip, efficiency, 0) )
   {
      SCIPerrorMessage("%s: line %u: Edge efficiency invalid! assert eff > 0 \n%s\n", filename, line, buffer);
      SCIPfreeBufferArray(scip, &buffer);
      return SCIP_INVALIDDATA;
   }
   if ( SCIPisLT(scip, edgecost, 0) )
   {
      SCIPerrorMessage("%s: line %u: Edge cost invalid! assert c_e >= 0 \n%s\n", filename, line, buffer);
      SCIPfreeBufferArray(scip, &buffer);
      return SCIP_INVALIDDATA;
   }
   if ( SCIPisLT(scip, designcost, 0) )
   {
      SCIPerrorMessage("%s: line %u: Design cost invalid! assert d_e >= 0 \n%s\n", filename, line, buffer);
      SCIPfreeBufferArray(scip, &buffer);
      return SCIP_INVALIDDATA;
   }
   return SCIP_OKAY;
}


#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
//! read GMCF instance (single timestep)
SCIP_EXPORT
SCIP_RETCODE readGMCFInstance(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   const char*           filename,           /**< name of graph file to read */
   SCIP_FILE*            file,               /**< open file containing graph data */
   unsigned int          line,               /**< current line */
   char*                 buffer,             /**< current buffer */
   char*                 str                 /**< current position in buffer */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( filename != nullptr );
   assert( file != nullptr );
   assert( buffer != nullptr );
   assert( str != nullptr );
   assert( probdata->G == nullptr );
   assert( probdata->capconss == nullptr );
   assert( probdata->demcons == nullptr );
   assert( probdata->demandnodes == nullptr );
   assert( probdata->demandedges == nullptr );
   assert( probdata->ndemand == 0 );
   assert( probdata->predemandedges == nullptr );
   assert( probdata->npredemand == nullptr );
   assert( probdata->predemandedges == nullptr );
   assert( probdata->npredemand == nullptr );

   // read sizes
   SCIP_Longint nn = getNextInt(str);
   SCIP_Longint mm = getNextInt(str);

   if ( nn <= 0 )
   {
      SCIPerrorMessage("%s: line %u: Number of nodes must be positive!\n%s\n", filename, line, buffer);
      SCIPfreeBufferArray(scip, &buffer);
      (void) SCIPfclose(file);
      return SCIP_INVALIDDATA;
   }

   if ( mm < 0 )
   {
      SCIPerrorMessage("%s: line %u: Number of edges must be nonnegative!\n%s\n", filename, line, buffer);
      SCIPfreeBufferArray(scip, &buffer);
      (void) SCIPfclose(file);
      return SCIP_INVALIDDATA;
   }
   size_t n = (size_t) nn;
   size_t m = (size_t) mm;

   // store edges in vector
   std::vector<std::pair<size_t, size_t>> edges;
   edges.reserve(m);

   (void) SCIPfgets(buffer, SCIP_MAXSTRLEN, file);
   ++line;
   assert( ! SCIPfeof(file) );

   // detect isolated nodes, loops, and duplicate edges
   std::vector<SCIP_Real> supplies(n, 0.0);              // default supply value is 0
   SCIP_Real totalsupply = 0;
   SCIP_Real totaldemand = 0;
   size_t nsupply = 0;
   size_t ndemand = 0;
   size_t nedges = 0;
   std::vector<SCIP_Real> lowerbounds(m, 0.0);
   std::vector<SCIP_Real> upperbounds(m, 0.0);
   std::vector<SCIP_Real> edgecosts(m, 0.0);
   std::vector<SCIP_Real> efficiencies(m, 1.0);

   // loop through file
   while ( ! SCIPfeof(file) )
   {
      str = buffer;

      if ( str[0] == 'n' )
      {
         ++str;
         SCIP_Longint node = getNextInt(str) - 1;
         while ( isspace(*str) )
            ++str;
         SCIP_Real supply = atof(str);

         // check node
         if ( node < 0 || node >= nn )
         {
            SCIPerrorMessage("%s: line %u: Node number invalid!\n%s\n", filename, line, buffer);
            SCIPfreeBufferArray(scip, &buffer);
            return SCIP_INVALIDDATA;
         }
         supplies[(size_t) node] = supply;
         if ( SCIPisGT(scip, supply, 0.0) )
         {
            totalsupply += supply;
            ++nsupply;
         }

         else if ( SCIPisLT(scip, supply, 0.0) )
         {
            totaldemand += supply;
            ++ndemand;
         }

         else
            SCIPinfoMessage(scip, nullptr, "%s: line %u: Node with supply 0 found.\n%s\n", filename, line, buffer);
      }
      else if ( str[0] == 'a' )
      {
         ++str;
         SCIP_Longint source = getNextInt(str) - 1;
         SCIP_Longint target = getNextInt(str) - 1;

         SCIP_Real lowerbound = getNextReal(str);
         SCIP_Real upperbound = getNextReal(str);
         SCIP_Real edgecost = getNextReal(str);
         SCIP_Real efficiency = getNextReal(str);

         // update all edge costs to constant value if desired
         if ( ! SCIPisNegative(scip, probdata->constantcost) )
            edgecost = probdata->constantcost;

         // update all edge effs to constant value if desired
         if ( ! SCIPisNegative(scip, probdata->constanteff) )
            efficiency = probdata->constanteff;

         SCIP_CALL( checkEdgeValues(scip, filename, line, buffer, nn, source, target, lowerbound, upperbound, edgecost, efficiency, 0.0) );

         size_t s = (size_t)source;
         size_t t = (size_t)target;

         edges.push_back(std::make_pair(s, t));
         lowerbounds[nedges] = lowerbound;
         upperbounds[nedges] = upperbound;
         edgecosts[nedges] = edgecost;
         efficiencies[nedges] = efficiency;

         ++nedges;
      }

      // read next line
      (void) SCIPfgets(buffer, SCIP_MAXSTRLEN, file);
      ++line;
   }

   (void) SCIPfclose(file);

   // create graph
   probdata->G = new Graph();
   Graph &G = *probdata->G;

   // create vertices
   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &probdata->demandnodes, ndemand) );
   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &probdata->demandedges, ndemand) );
   if ( ndemand <= (size_t) probdata->maxnpredemand )
   {
      probdata->storedpredemand = TRUE;
      SCIP_CALL( SCIPallocClearBlockMemoryArray(scip, &probdata->npredemand, ndemand) );
      SCIP_CALL( SCIPallocBlockMemoryArray(scip, &probdata->predemandedges, ndemand) );
   }
   ndemand = 0;

   size_t nvertices = 0;
   if ( probdata->super_nodes )
   {
      // add super-source (index 0)
      Vertex v = boost::add_vertex(G);
      boost::put(vertex_supply_t(), G, v, totalsupply);
      ++nvertices;
   }

   for ( size_t i = 0; i < n; ++i )
   {
      Vertex v = boost::add_vertex(G);
      boost::put(vertex_supply_t(), G, v, supplies[i]);

      if (SCIPisLT(scip, supplies[i], 0.0) )
      {
         probdata->demandnodes[ndemand] = v;
         ++ndemand;
      }
      ++nvertices;
   }
   probdata->ndemand = ndemand;

   if ( probdata->super_nodes )
   {
      // add super-target (index n+1)
      Vertex v = boost::add_vertex(G);
      boost::put(vertex_supply_t(), G, v, totaldemand);
      ++nvertices;

      assert( nvertices == n + 2 );
   }
   else
   {
      assert( nvertices == n );
   }
   // this should hold either way
   assert( boost::num_vertices(G) == nvertices );

   // create edges
   nedges = 0;
   std::vector<std::pair<size_t, size_t> >::const_iterator eit, eend = edges.end();
   for ( eit = edges.begin(); eit != eend; ++eit )
   {
      size_t s = eit->first;
      size_t t = eit->second;

      if ( probdata->super_nodes )
      {
         // super-source is index 0, shift every node by one
         ++s;
         ++t;
      }
      //assert(! boost::edge(s, t, G).second);

      std::pair<Edge, bool> p = boost::add_edge(s, t, G);
      if ( ! p.second )
      {
         SCIPerrorMessage("Could not create edge {%lu,%lu}.\n", s, t);
         SCIPfreeBufferArray(scip, &buffer);
         return SCIP_INVALIDDATA;
      }
      boost::put(edge_cost_t(), G, p.first, edgecosts[nedges]);
      boost::put(edge_pricercost_t(), G, p.first, edgecosts[nedges]);
      boost::put(edge_efficiency_t(), G, p.first, efficiencies[nedges]);
      boost::put(edge_upperbound_t(), G, p.first, upperbounds[nedges]);
      boost::put(edge_pricercapacity_t(), G, p.first, upperbounds[nedges]);
      ++nedges;

      if ( probdata->storedpredemand && SCIPisLT(scip, boost::get(vertex_supply_t(), G, t), 0.0) )
      {
         for ( size_t i = 0; i < probdata->ndemand; ++i)
         {
            if ( t == probdata->demandnodes[i] )
            {
               ++probdata->npredemand[i];
               break;
            }
            // above break statement should always be executed
            assert( i < probdata->ndemand - 1);
         }
      }
   }

   if ( nedges != m )
   {
      SCIPerrorMessage("%s: line %u: Found %zu edges. There should be %zu.\n", filename, line, nedges, m);
      SCIPfreeBufferArray(scip, &buffer);
      return SCIP_INVALIDDATA;
   }

   if ( probdata->super_nodes )
   {
      SCIP_CALL( createSuperEdges(scip, probdata, &G, &nedges) );

      assert( nedges == m + nsupply + ndemand );
   }
   assert( boost::num_edges(G) == nedges );

   SCIPfreeBufferArray(scip, &buffer);

   // fill predemand data, may be expensive to do (iterate over all edges times demandnodes but generate more paths later)
   if ( probdata->storedpredemand )
   {
      size_t* foundpredem;
      SCIP_CALL( SCIPallocClearBufferArray(scip, &foundpredem, ndemand) );

      for ( size_t i = 0; i < probdata->ndemand; ++i )
         SCIP_CALL( SCIPallocBlockMemoryArray(scip, &(probdata->predemandedges[i]), probdata->npredemand[i]) );

      EdgeIterator ait, aend;
      for ( boost::tie(ait, aend) = boost::edges(G); ait != aend; ++ait )
      {
         Edge e = *ait;
         Vertex t = boost::target(e, G);

         // dont look for super-target does not count as demand node
         if ( t == nvertices - 1 )
            continue;

         // check whether t is demand node
         if ( SCIPisGE(scip, boost::get(vertex_supply_t(), G, t), 0.0) )
            continue;

         for ( size_t i = 0; i < probdata->ndemand; ++i)
         {
            if ( t == probdata->demandnodes[i] )
            {
               assert( foundpredem[i] < probdata->npredemand[i] );

               probdata->predemandedges[i][foundpredem[i]] = e;
               ++(foundpredem[i]);
               break;
            }
            // above break statement should always be executed
            assert( i < probdata->ndemand - 1);
         }
      }
      SCIPfreeBufferArray(scip, &foundpredem);
   }

   probdata->n = nvertices;
   probdata->m = nedges;

   if ( probdata->super_nodes )
   {
      SCIPinfoMessage(scip, nullptr, "Original number of nodes:\t %zu\n", n);
      SCIPinfoMessage(scip, nullptr, "Original number of edges:\t %zu\n", m);
      SCIPinfoMessage(scip, nullptr, "Original number of supplies:\t %zu\n", nsupply);
      SCIPinfoMessage(scip, nullptr, "Original number of demands:\t %zu\n\n", ndemand);

      SCIPinfoMessage(scip, nullptr, "Using super-source (index 0) and super-target (index %lu)\n", probdata->n - 1);
      ndemand = 1;
      nsupply = 1;
   }

   SCIPinfoMessage(scip, nullptr, "Number of nodes:\t\t %zu\n", probdata->n);
   SCIPinfoMessage(scip, nullptr, "Number of edges:\t\t %zu\n", probdata->m);
   SCIPinfoMessage(scip, nullptr, "Number of supplies:\t\t %zu\n", nsupply);
   SCIPinfoMessage(scip, nullptr, "Number of demands:\t\t %zu\n\n", ndemand);
   SCIPinfoMessage(scip, nullptr, "Totalsupply:\t\t %f\n", totalsupply);
   SCIPinfoMessage(scip, nullptr, "Totaldemand:\t\t %f\n\n", totaldemand);

   if ( ! SCIPisNegative(scip, probdata->constantcost) )
      SCIPinfoMessage(scip, nullptr, "using constant edge cost value:\t\t %f\n", probdata->constantcost);

   if ( ! SCIPisNegative(scip, probdata->constanteff) )
      SCIPinfoMessage(scip, nullptr, "using constant edge efficiency value:\t %f\n\n", probdata->constanteff);

   return SCIP_OKAY;
}


//! read graph
SCIP_EXPORT
SCIP_RETCODE GMCFreadGraph(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   const char*           filename            /**< name of graph file to read */
   )
{
   // should be run on fresh problem data
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( filename != nullptr );
   assert( probdata->G == nullptr );
   assert( probdata->capconss == nullptr );
   assert( probdata->demcons == nullptr );
   assert( probdata->demandnodes == nullptr );
   assert( probdata->demandedges == nullptr );
   assert( probdata->ndemand == 0 );

   // open file
   SCIP_FILE *file = SCIPfopen(filename, "r");
   if ( ! file )
   {
      SCIPerrorMessage("Error: could not open %s\n", filename);
      return SCIP_NOFILE;
   }

   SCIPverbMessage(scip, SCIP_VERBLEVEL_MINIMAL, 0, "Reading file %s ...\n", filename);

   // get buffer for reading input lines
   char *buffer = 0;
   SCIP_CALL( SCIPallocBufferArray(scip, &buffer, SCIP_MAXSTRLEN + 1) );

   // get number of nodes and edges: find line starting with 'p'
   unsigned int line = 1;
   char *str = buffer;
   do
   {
      (void) SCIPfgets(buffer, SCIP_MAXSTRLEN, file);
      ++line;

      // skip whitespace
      str = buffer;
      while ( isspace(*str) )
         ++str;
   }
   while ( ! SCIPfeof(file) && *str != 'p' );

   if ( SCIPfeof(file) )
   {
      SCIPerrorMessage("%s: Could not find line starting with 'p'.\n", filename);
      SCIPfreeBufferArray(scip, &buffer);
      (void)SCIPfclose(file);
      return SCIP_INVALIDDATA;
   }

   // skip 'p'
   ++str;

   // skip whitespace
   while ( isspace(*str) )
      ++str;

   if ( strncmp(str, "min", 3UL) == 0 )
   {
      // skip 'min'
      str = str + 4;
      SCIP_CALL( readGMCFInstance(scip, probdata, filename, file, line, buffer, str) );
   }
   else
   {
      SCIPerrorMessage("%s: line %u: Line starting with 'p' must continue with 'min' for GMCF or 'minT' for NWDesign instance!\n%s\n", filename, line, buffer);
      SCIPfreeBufferArray(scip, &buffer);
      (void)SCIPfclose(file);
      return SCIP_INVALIDDATA;
   }
   return SCIP_OKAY;
}


//! delete data (will automatically be called when SCIP problem is destructed)
static
SCIP_DECL_PROBDELORIG(GMCFdelorig)
{
   assert( scip != nullptr );
   assert( probdata != nullptr );

   SCIP_Bool original = TRUE;

   SCIP_CALL( GMCFfreeProblem(scip, probdata,  original) );

   return SCIP_OKAY;
}


//! transform data
static
SCIP_DECL_PROBTRANS(GMCFtrans)
{
   assert( scip != nullptr );
   assert( sourcedata != nullptr );
   assert( targetdata != nullptr );

   SCIP_CALL( GMCFtransProblem(scip, sourcedata, targetdata) );

   return SCIP_OKAY;
}


//! delete transformed probdata
static
SCIP_DECL_PROBDELORIG(GMCFdeltrans)
{
   assert( scip != nullptr );
   assert( probdata != nullptr );

   SCIP_Bool original = FALSE;

   SCIP_CALL( GMCFfreeProblem(scip, probdata, original) );

   return SCIP_OKAY;
}


//! setup problem (create variables and constraints)
SCIP_RETCODE GMCFsetupProblem(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata            /**< problem data structure */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );

   // create problem
   SCIP_CALL( SCIPcreateProb(scip, "GMCF", GMCFdelorig, GMCFtrans, GMCFdeltrans, nullptr, nullptr, nullptr, probdata) );
   SCIP_CALL( SCIPsetObjsense(scip, SCIP_OBJSENSE_MINIMIZE) );

   if ( probdata->edgeformulation )
   {
      SCIP_CALL( createEdgeFormulation(scip, probdata) );
   }
   else
   {
      SCIP_CALL( createEmptyConss(scip, probdata) );

      // if we do not use the initial heuristic, we generate exactly one cheap path, to avoid having an empty initial LP
      SCIP_HEUR* heur = SCIPfindHeur(scip, "greedypaths");
      if ( SCIPheurGetFreq(heur) < 0 )
      {
         SCIP_Bool infeasible;
         SCIP_CALL( createOneInitialPath(scip, probdata, infeasible) );

         if ( infeasible )
            printf("we might have a problem here\n");
      }

      SCIP_Pricer* pricer = SCIPfindPricer(scip, "dynamicpr");
      SCIP_CALL( SCIPactivatePricer(scip, pricer) );
   }
   return SCIP_OKAY;
}

/** write solution in "edge.solu" in edge form */
SCIP_EXPORT
SCIP_RETCODE GMCFwriteEdgeSolu(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_SOL*             sol,                /**< solution to print */
   const char*           solufilename        /**< file to store solution in edge_formulation */
   )
 {
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( solufilename != nullptr );

   FILE* solufile = fopen(solufilename, "w");

   if ( probdata->edgeformulation && ! probdata->super_nodes )
   {
      SCIPinfoMessage(scip, nullptr, "solution not written to %s file, use super-nodes or path formulation instead\n", solufilename);
   }
   else if ( probdata->edgeformulation && probdata->super_nodes )
   {
      SCIP_CALL( SCIPprintSol(scip, sol, solufile, TRUE) );
   }
   else
   {
      assert( probdata->capconss != nullptr );
      assert( probdata->G != nullptr );

      SCIPinfoMessage(scip, solufile, "objective value:\t\t\t\t\t %f\n", SCIPgetSolOrigObj(scip, sol));

      const Graph& G = *probdata->G;
      EdgeIterator eit, eend;
      for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
      {
         Edge e = *eit;
         Vertex s = boost::source(e, G);
         Vertex t = boost::target(e, G);

         size_t i = boost::get(edge_edgeindex_t(), G, e);

         SCIP_CONS* capcons;
         SCIP_CALL( SCIPgetTransformedCons(scip, probdata->capconss[i], &capcons) );
         assert( capcons != nullptr );

         SCIP_Real flowvalue = SCIPgetActivityLinear(scip, capcons, sol);
         SCIP_Real obj = boost::get(edge_cost_t(), G, e);

         SCIPinfoMessage(scip, solufile, "ye%lu_%lu \t\t\t\t\t\t\t\t %f \t (obj: %f)\n", s, t, flowvalue, obj);
      }
   }
   return SCIP_OKAY;
}

/** convert given solution in path formulation into edge based solution */
SCIP_EXPORT
SCIP_RETCODE GMCFconvertToEdgeSol(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_SOL*             sol,                /**< solution to print */
   SCIP_Real*            flowvals            /**< pointer to store flowvals at */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( sol != nullptr );
   assert( flowvals != nullptr );

   assert( ! probdata->edgeformulation );

   assert( probdata->capconss != nullptr );
   assert( probdata->G != nullptr );

   const Graph& G = *probdata->G;
   EdgeIterator eit, eend;
   for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
   {
      Edge e = *eit;
      size_t i = boost::get(edge_edgeindex_t(), G, e);

      SCIP_CONS* capcons;
      SCIP_CALL( SCIPgetTransformedCons(scip, probdata->capconss[i], &capcons) );
      assert( capcons != nullptr );

      flowvals[i] = SCIPgetActivityLinear(scip, capcons, sol);
      assert( SCIPisFeasGE(scip, flowvals[i], 0.0) );
      assert( SCIPisFeasLE(scip, flowvals[i], boost::get(edge_upperbound_t(), G, e)) );
   }

   return SCIP_OKAY;
}
#pragma GCC diagnostic warning "-Wmaybe-uninitialized"
