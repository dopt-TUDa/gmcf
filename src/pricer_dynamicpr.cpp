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

/**@file   pricer_dynamicpr.cpp
 * @ingroup PRICERS
 * @brief  dynamicpr variable pricer
 * @author Jonas Alker
 */

#include "pricer_dynamicpr.h"
#include "graph.h"
#include "probdata_gmcf.h"
#include <scip/cons_linear.h>
#include "struct_probdata.h"
#include "scip/var.h"
#include <lpi/lpi.h>


#define PRICER_NAME            "dynamicpr"
#define PRICER_DESC            "variable pricer for generalized mincost flow"
#define PRICER_PRIORITY        0
#define PRICER_DELAY           TRUE     /* only call pricer if all problem variables have non-negative reduced costs */

#define DEFAULT_INITIALPATHS   TRUE             /* run initial paths */

#define DEFAULT_STABILIZATION          FALSE    /* run stabilized pricing before every reduced cost pricing run */
#define DEFAULT_INIT_SMOOTHINGPARAM    0.5      /* default smoothing parameter in stabilized run */
#define DEFAULT_USEPREVDUALS           FALSE    /* use previous dual solution for stabilization */

#define DEFAULT_GETBASEINFO            FALSE    /* compute information about degeneracy */
/*
 * Data structures
 */


//! dynamic programming pricer data
struct SCIP_PricerData
{
   size_t                m;                  /**< number of edges of G */
   size_t                npricedvars;        /**< counter of priced vars - used for variable names */
   SCIP_Bool             runinitialpaths;    /**< boolean flag whether initial paths need to be generated*/
   int*                  npathsoflength;     /**< counter for paths of certain lengths */
   unsigned int          nfarkaspaths;       /**< counter for paths generated during farkaspricing */
   unsigned int          nstabilizedpaths;   /**< counter for paths generated during stabilized pricing */
   unsigned int          nredcostpaths;      /**< counter for paths generated during reduced cost pricing */
   SCIP_Bool             runstabilization;   /**< boolean flag whether stabilization method should be called before every round of RedCost Pricing */
   SCIP_Real             smoothingparam;     /**< smoothing parameter */
   SCIP_Real             initsmoothingparam; /**< initial smoothing parameter */
   SCIP_Bool             useprevduals;       /**< use previous dual solution for stabilization */
   SCIP_Real*            capconssduals;      /**< dual values for capacity constraints */
   SCIP_Real             demconsdual;        /**< dual value for demand constraint */

   SCIP_Bool             getbasisinfo;       /**< compute information about degeneracy */
   size_t                npricingrounds;     /**< counter of pricing rounds */
   SCIP_Real             averagedegeneracy;  /**< avarage degeneracy ( (|x_B == 0| - |x_B|) / |x_B| ) of LP-solution over all pricing rounds */
};

enum GMCFPricingType
{
   FarkasPricing     = 0,
   StabilizedPricing = 1,
   RedCostPricing    = 2,
};

//! get information about LP-base and update average degeneracy in pricerdata
static
SCIP_RETCODE getBaseInfo(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_PRICERDATA*      pricerdata          /**< problem data structure */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( pricerdata != nullptr );

   SCIP_LPI* lpi;
   SCIP_CALL( SCIPgetLPI(scip, &lpi) );

   if ( ! SCIPlpiWasSolved(lpi) )
      return SCIP_OKAY;

   int ncols;
   int nrows;
   SCIP_CALL( SCIPlpiGetNCols(lpi, &ncols) );
   SCIP_CALL( SCIPlpiGetNRows(lpi, &nrows) );

   assert( ncols <= SCIPgetNVars(scip) );

   int* cstat;
   int* rstat;
   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &cstat, ncols) );
   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &rstat, nrows) );
   SCIP_CALL( SCIPlpiGetBase(lpi, cstat, rstat) );

   SCIP_COL** cols = SCIPgetLPCols(scip);
   assert( cols != nullptr );

   int nbasic = 0;
   int nbasicpos = 0;
   int nlower = 0;
   int nupper = 0;
   int nzero = 0;
   for (int i = 0; i < ncols; ++i)
   {
      assert( cols[i] != nullptr );

      if ( cstat[i] == SCIP_BASESTAT_BASIC )
      {
         assert( SCIPcolGetBasisStatus(cols[i]) == SCIP_BASESTAT_BASIC );
         ++nbasic;

         SCIP_Real lpval = SCIPvarGetSol(SCIPcolGetVar(cols[i]), TRUE);
         if ( SCIPisGT(scip, lpval, 0.0) )
            ++nbasicpos;
      }

      else if ( cstat[i] == SCIP_BASESTAT_LOWER )
      {
         assert( SCIPcolGetBasisStatus(cols[i]) == SCIP_BASESTAT_LOWER );
         ++nlower;

         assert( SCIPisEQ(scip, SCIPvarGetSol(SCIPcolGetVar(cols[i]), TRUE), 0.0) );
      }

      else if ( cstat[i] == SCIP_BASESTAT_UPPER )
      {
         assert( SCIPcolGetBasisStatus(cols[i]) == SCIP_BASESTAT_UPPER );
         ++nupper;
      }

      else if ( cstat[i] == SCIP_BASESTAT_ZERO )
      {
         assert( SCIPcolGetBasisStatus(cols[i]) == SCIP_BASESTAT_ZERO );
         ++nzero;
      }
   }

   assert( nupper == 0 );
   assert( nzero == 0 );
   assert( nbasic > 0 );
   assert( nlower == ncols - nbasic );

   SCIPfreeBlockMemoryArray(scip, &cstat, ncols);
   SCIPfreeBlockMemoryArray(scip, &rstat, nrows);

   SCIP_Real degeneracy = (double) (nbasic - nbasicpos) / (double) nbasic;
   pricerdata->averagedegeneracy = ( pricerdata->npricingrounds * pricerdata->averagedegeneracy + degeneracy ) / ( pricerdata->npricingrounds + 1 );
   ++pricerdata->npricingrounds;
   return SCIP_OKAY;
}

//! print lengths of paths for output
static
SCIP_RETCODE printPathLengths(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_PRICERDATA*      pricerdata          /**< problem data structure */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( pricerdata != nullptr );
   assert( pricerdata->npathsoflength != nullptr );

   // get maxsize
   int maxSize = (int) probdata->m;
   for ( int i = (int) probdata->m - 1; i >= 0; --i )
   {
      if ( pricerdata->npathsoflength[i] > 0 )
         break;
      maxSize = i;
   }
   // get size statistics
   int* allSize = pricerdata->npathsoflength;

   // determine width of output
   int maxWidth = 0;
   for (int i = 0; i <= maxSize; ++i)
   {
      if ( allSize[i] > 0 )
      {
         int w = (int) ceil(log10(allSize[i]+0.1));
         if ( w > maxWidth )
            maxWidth = w;
      }
   }
   // print length of generated paths
   SCIPverbMessage(scip, SCIP_VERBLEVEL_MINIMAL, nullptr, "\nPath lengths of priced paths:\n");
   for (int i = 1; i <= maxSize; ++i)
   {
      int w = (int) ceil(log10(i+0.1));
      if ( allSize[i] > 0 )
         w = MAX(w, (int) ceil(log10(allSize[i]+0.1)));
      SCIPverbMessage(scip, SCIP_VERBLEVEL_MINIMAL, nullptr, "%*u ", w, i);
   }
   SCIPverbMessage(scip, SCIP_VERBLEVEL_MINIMAL, nullptr, "\n");
   for (int i = 1; i <= maxSize; ++i)
   {
      int w = (int) ceil(log10(i+0.1));
      if ( allSize[i] > 0 )
         w = MAX(w, (int) ceil(log10(allSize[i]+0.1)));
      SCIPverbMessage(scip, SCIP_VERBLEVEL_MINIMAL, nullptr, "%*u ", w, allSize[i]);
   }
   SCIPverbMessage(scip, SCIP_VERBLEVEL_MINIMAL, nullptr, "\n");

   return SCIP_OKAY;
}

/*
 * Local methods
 */

/**! find edge for given pair of nodes */
SCIP_EXPORT
SCIP_RETCODE findEdge(
   const Graph*          G,                  /**< graph */
   Vertex                source,             /**< sourcenode */
   Vertex                target,             /**< targetnode */
   Edge&                 edge                /**< pointer to store the edge */
   )
{
   assert( G != nullptr );
   assert( source < boost::num_vertices(*G) );
   assert( target < boost::num_vertices(*G) );

   OutEdgeIterator oit, oend;
   for ( boost::tie(oit, oend) = boost::out_edges(source, *G); oit != oend; ++oit )
   {
      Edge e = *oit;
      if ( boost::target(e, *G) == target )
      {
         edge = e;
         break;
      }
   }
   if ( oit == oend )
   {
      SCIPerrorMessage("edge from %lu to %lu seems not to exit\n", source, target);
      abort();
   }
   return SCIP_OKAY;
}


/**! create path variable and add it to demand and capacity constraint */
static
SCIP_RETCODE createPathVariable(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_PRICER*          pricer,             /**< current pricer */
   SCIP_Real             threshold,          /**< threshold a new variable reduced cost must fall below*/
   Edge*                 preedges,           /**< previous edges of each node */
   SCIP_Real*            redcost             /**< pointer to store reduced cost of created variable */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( pricer != nullptr );
   assert( preedges != nullptr );
   assert( redcost != nullptr );

   SCIP_PRICERDATA* pricerdata = SCIPpricerGetData(pricer);

   Graph& G = *probdata->G;

   // generate path from predecessors
   SCIP_VAR* var;

   char name[SCIP_MAXSTRLEN];
   (void) SCIPsnprintf(name, SCIP_MAXSTRLEN, "yp%lu", pricerdata->npricedvars);

   // calculate pathcost for objective
   SCIP_Real effprod = 1;
   SCIP_Real pathcost = 0;
   SCIP_Real pathscore = 0;
   size_t nedges = 0;

   Vertex v = probdata->n - 1;
   while ( v != 0 )
   {
      Edge e = preedges[v];
      if ( boost::target(e, G) != v || nedges > probdata->n ) // if n - 1 is not reachable via preedges this might happen.
         return SCIP_OKAY;

      effprod *= boost::get(edge_efficiency_t(), G, e);
      pathcost += boost::get(edge_cost_t(), G, e) / effprod;
      pathscore += boost::get(edge_pricercost_t(), G, e) / effprod;
      ++nedges;

      v = boost::source(e, G);
   }

   // compute reduced cost
   *redcost = pathscore - threshold;

   // only create paths with score smaller than the threshold
   if ( SCIPisDualfeasGE(scip, pathscore, threshold) )
      return SCIP_OKAY;

   // threshold infinity means we accept every variable, for pricingscore we only take the negative pathscore
   if ( SCIPisInfinity(scip, threshold) )
      threshold = 0.0;

   // count variable for statistic output
   pricerdata->npathsoflength[nedges] += 1;

   // create variable
   SCIP_Real lb = 0.0;
   SCIP_Real ub = SCIPinfinity(scip);

   SCIP_CALL( SCIPcreateVarBasic(scip, &var, name, lb, ub, pathcost, SCIP_VARTYPE_CONTINUOUS) );
   SCIP_CALL( SCIPvarSetInitial(var, FALSE) );
   SCIP_CALL( SCIPvarSetRemovable(var, TRUE) );

   SCIP_CALL( SCIPaddPricedVar(scip, var, threshold - pathscore) );

   // add var to constraints
   SCIP_CALL( SCIPconsAddCoef(scip, probdata->demcons, var, 1.0) );

   effprod = 1;

   v = probdata->n - 1;
   while ( v != 0 )
   {
      Edge e = preedges[v];
      effprod *= boost::get(edge_efficiency_t(), G, e);
      size_t edgeindex = boost::get(edge_edgeindex_t(), G, e);

      SCIP_CALL( SCIPconsAddCoef(scip, probdata->capconss[edgeindex], var, 1 / effprod) );

      v = boost::source(e, G);
   }
   SCIP_CALL( SCIPreleaseVar(scip, &var) );

   ++pricerdata->npricedvars;
   return SCIP_OKAY;
}


#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
/**! dynamic programming algorithm,
 * calculates solution based on edge costs stored in edge_pricercost,
 * make sure pricercost is initialized before calling dynamicProgramming,
 * this can be done by:
 *
 * @code{.cpp}
 * EdgeIterator eit, eend;
 * for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
 * {
 *    Edge e = *eit;
 *    SCIP_Real cost = boost::get(edge_cost_t(), G, e);
 *    boost::put(edge_pricercost_t(), G, e, cost);
 * }
 * @endcode
 *
 * Also, setting the pricercapacity property to zero will result in the dynamicProgramming algorithm to ignore this edge.
 * This is especially usefull for calculating greedy paths and switching capacities for multiple timesteps on the same graph.
 */
SCIP_EXPORT
SCIP_RETCODE dynamicProgramming(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_PRICER*          pricer,             /**< current pricer */
   int                   maxnvars,           /**< max vars to create */
   const Graph*          G,                  /**< boost graph structure */
   const Vertex          source,             /**< source node to start dynamic programming algorithm from, source = 0 for standard dynamic programming */
   const SCIP_Real       threshold,          /**< threshold a shortest path should fall below */
   SCIP_Real&            shortestpathcost,   /**< pointer to store cost of shortest path */
   Edge*                 preedges            /**< pointer to store previous edges of each node */
   )
{
   assert( scip != nullptr );
   assert( G != nullptr );
   assert( preedges != nullptr );

   // if we want to generate more than one variable per dynamic programming round, we need to have a pricer
   assert( pricer != nullptr || maxnvars == 0 );
   int nvars = 0;

   size_t n = boost::num_vertices(*G);
   assert( source <= n );

   SCIP_Real* dists;
   SCIP_CALL( SCIPallocBufferArray(scip, &dists, n) );

   // store the iteration when node was updated last
   size_t* node_updated;
   SCIP_CALL( SCIPallocClearBufferArray(scip, &node_updated, n) );

   // initialization
   for ( size_t i = 0; i < n; ++i )
      dists[i] = SCIPinfinity(scip);
   dists[source] = 0;

   // preprocessing for different source than 0, add edge (0, source) to path
   if ( source != 0 )
   {
      dists[0] = 0.0;

      SCIP_CALL( findEdge(G, 0, source, preedges[source])) ;
   }

   SCIP_Bool updated = TRUE;

   // main loop
   for ( size_t k = 1; k < n; ++k )
   {
      if ( ! updated ) // found no improvement in previous iteration
         break;

      updated = FALSE;
      /* loop over all vertices and all outgoing edges */
      VertexIterator vit, vend;
      for ( boost::tie(vit, vend) = boost::vertices(*G); vit!=vend; ++vit )
      {
         Vertex v = *vit;
         if ( SCIPisInfinity(scip, dists[v]) )
            continue;

         if ( node_updated[v] < k - 1)
            continue;

         assert( ! SCIPisInfinity(scip, dists[v]) );
         assert( ! SCIPisNegative(scip, dists[v]) );

         OutEdgeIterator eit, eend;
         for ( boost::tie(eit, eend) = boost::out_edges(v, *G); eit != eend; ++eit )
         {
            Edge e = *eit;

            if ( SCIPisFeasEQ(scip, boost::get(edge_pricercapacity_t(), *G, e), 0.0) )
               continue;

            Vertex t = boost::target(e, *G);
            SCIP_Real eff = boost::get(edge_efficiency_t(), *G, e);
            SCIP_Real weight = boost::get(edge_pricercost_t(), *G, e);

            assert( SCIPisGT(scip, eff, 0.0) );
            assert( SCIPisGE(scip, weight, 0.0) );

            if ( SCIPisGT(scip, dists[t], (weight + dists[v]) / eff) )
            {
               dists[t] = (weight + dists[v]) / eff;
               preedges[t] = e;
               updated = TRUE;
               node_updated[t] = k;

               assert( ! SCIPisInfinity(scip, dists[t]) );
               assert( ! SCIPisNegative(scip, dists[t]) );

               if ( t == n - 1 && nvars < maxnvars - 1 )
               {
                  SCIP_Real redcost;
                  SCIP_CALL( createPathVariable(scip, probdata, pricer, threshold, preedges, &redcost) );
                  ++nvars;
               }
            }
         }
      }
   }

   // save result
   shortestpathcost = dists[n - 1];

   // cleanup
   SCIPfreeBufferArray(scip, &node_updated);
   SCIPfreeBufferArray(scip, &dists);

   return SCIP_OKAY;
}


/**! main pricing function of dynamicpr pricer */
static
SCIP_RETCODE dynamicprPricing(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_PRICER*          pricer,             /**< current pricer */
   SCIP_Real*            lowerbound,         /**< a valid lowerbound found by the pricer, can be set if not in FarkasPricing */
   SCIP_RESULT*          result,             /**< pointer to store pricing result */
   GMCFPricingType       pricingtype         /**< type of pricing run */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( pricer != nullptr );
   assert( result != nullptr );

   assert( lowerbound != nullptr || pricingtype == FarkasPricing );

   *result = SCIP_DIDNOTRUN;

   SCIP_PRICERDATA* pricerdata = SCIPpricerGetData(pricer);
   Graph& G = *probdata->G;
   size_t maxnvars = (size_t) probdata->maxnvarswhilepric;

   size_t i = 0;
   EdgeIterator eit, eend;
   for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
   {
      Edge e = *eit;
      assert( i == boost::get(edge_edgeindex_t(), G, e) );

      SCIP_Real dualval;
      SCIP_Real edgeweight;

      if ( pricingtype == RedCostPricing )
      {
         dualval = SCIPgetDualsolLinear(scip, probdata->capconss[i]);
         edgeweight = boost::get(edge_cost_t(), G, e) - dualval;
      }
      else if ( pricingtype == FarkasPricing )
      {
         dualval = SCIPgetDualfarkasLinear(scip, probdata->capconss[i]);
         edgeweight = - dualval;
      }
      else if ( pricingtype == StabilizedPricing )
      {
         dualval = SCIPgetDualsolLinear(scip, probdata->capconss[i]);
         edgeweight = boost::get(edge_cost_t(), G, e) - pricerdata->smoothingparam * dualval;
         if ( pricerdata->useprevduals )
         {
            edgeweight -= (1 - pricerdata->smoothingparam ) * pricerdata->capconssduals[i];
            pricerdata->capconssduals[i] = dualval;
         }
      }
      assert( ! SCIPisNegative(scip, edgeweight) );
      if ( ! SCIPisPositive(scip, edgeweight) )
         edgeweight = 0.0;                   // for numerical reasons, dualvals from LP may be -1e-9

      boost::put(edge_pricercost_t(), G, e, edgeweight);
      ++i;
   }
   assert( i == probdata->m );

   SCIP_Real threshold;
   if ( pricingtype == RedCostPricing )
   {
      threshold = SCIPgetDualsolLinear(scip, probdata->demcons);
   }
   else if ( pricingtype == FarkasPricing )
   {
      threshold = SCIPgetDualfarkasLinear(scip, probdata->demcons);
   }
   else if ( pricingtype == StabilizedPricing )
   {
      threshold = pricerdata->smoothingparam * SCIPgetDualsolLinear(scip, probdata->demcons);
      if ( pricerdata->useprevduals )
      {
         threshold += (1 - pricerdata->smoothingparam ) * pricerdata->demconsdual;
         pricerdata->demconsdual = SCIPgetDualsolLinear(scip, probdata->demcons);
      }
   }

   // dynamic progr:
   SCIP_Real shortestpathcost = SCIPinfinity(scip);
   Edge* preedges;
   SCIP_CALL( SCIPallocBufferArray(scip, &preedges, probdata->n) );

   SCIP_CALL( dynamicProgramming(scip, probdata, pricer, (int) maxnvars, &G, (Vertex) 0, threshold, shortestpathcost, preedges) );

   if ( SCIPisDualfeasLT(scip, shortestpathcost, threshold) )
   {
      SCIP_Real minredcost = 0.0;
      SCIP_Real redcost;

      // update pricercost to dual solution again
      if ( pricingtype == StabilizedPricing )
      {
         i = 0;
         for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
         {
            Edge e = *eit;

            SCIP_Real weight = boost::get(edge_cost_t(), G, e) - SCIPgetDualsolLinear(scip, probdata->capconss[i]);
            boost::put(edge_pricercost_t(), G, e, weight);
            ++i;
         }
         threshold = SCIPgetDualsolLinear(scip, probdata->demcons);
      }

      for ( i = 0; i < probdata->ndemand; ++i )
      {
         // try creating a new variable for every demand (incoming edge for super-target)
         Vertex v = probdata->demandnodes[i];
         Edge e = probdata->demandedges[i];

         assert( boost::source(e, G) == v );
         assert( boost::target(e, G) == probdata->n - 1 );

         preedges[probdata->n - 1] = e;

         if ( probdata->storedpredemand )
         {
            // store backup preedge for v
            Edge prevedge = preedges[v];

            for ( size_t j = 0; j < probdata->npredemand[i]; ++j )
            {
               Edge a = probdata->predemandedges[i][j];
               assert( boost::target(a, G) == v );

               preedges[v] = a;

               // generate path variable with updated preedges such that path ends with (u, v, super-target)
               SCIP_CALL( createPathVariable(scip, probdata, pricer, threshold, preedges, &redcost) );
               minredcost = MIN(minredcost, redcost);
            }
            // reset preedge
            preedges[v] = prevedge;
         }
         else
         {
            // generate path variable with updated predecessors and preedges such that path ends with (v, super-target)
            SCIP_CALL( createPathVariable(scip, probdata, pricer, threshold, preedges, &redcost) );
            minredcost = MIN(minredcost, redcost);
         }
      }
      // compute lagrange lowerbound if we are not in farkas pricing
      if ( pricingtype != FarkasPricing )
      {
         assert( lowerbound != nullptr );
         SCIP_Real lpval = SCIPgetLPObjval(scip);
         SCIP_Real rhs = SCIPgetRhsLinear(scip, probdata->demcons);
         *lowerbound = MAX( 0.0, lpval + rhs * minredcost );
      }
   }
   *result = SCIP_SUCCESS;

   SCIPfreeBufferArray(scip, &preedges);

   return SCIP_OKAY;
}


/**! solving process initialization method of variable pricer (called when branch and bound process is about to begin) */
static
SCIP_RETCODE generateInitialPaths(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_PRICER*          pricer,             /**< current pricer */
   SCIP_RESULT*          result              /**< pointer to store pricing result */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( pricer != nullptr );
   assert( result != nullptr );

   *result = SCIP_DIDNOTRUN;

   Graph& G = *probdata->G;
   size_t maxnvars = probdata->maxnvarswhilepric;

   // initialize pricercosts
   size_t i = 0;
   EdgeIterator eit, eend;
   for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
   {
      Edge e = *eit;

      SCIP_Real weight = boost::get(edge_cost_t(), G, e);
      boost::put(edge_pricercost_t(), G, e, weight);
      ++i;
   }
   assert( i == probdata->m );

   // dynamic progr:
   SCIP_Real shortestpathcost;
   Edge* preedges;
   SCIP_CALL( SCIPallocBufferArray(scip, &preedges, probdata->n) );

   OutEdgeIterator oit, oend;
   for ( boost::tie(oit, oend) = boost::out_edges((Vertex) 0, G); oit != oend; ++oit )
   {
      BMSclearMemoryArray(preedges, probdata->n);

      // dynamic programming from every supply node to find initial paths from every source
      Edge e = *oit;
      Vertex t = boost::target(e, G);
      SCIP_CALL( dynamicProgramming(scip, probdata, pricer, (int) maxnvars, &G, t, SCIPinfinity(scip), shortestpathcost, preedges) );

      SCIP_Real redcost;
      if ( ! SCIPisInfinity(scip, shortestpathcost) )
         SCIP_CALL( createPathVariable(scip, probdata, pricer, SCIPinfinity(scip), preedges, &redcost) );

   }
   SCIPfreeBufferArray(scip, &preedges);
   *result = SCIP_SUCCESS;

   return SCIP_OKAY;
}
#pragma GCC diagnostic warning "-Wmaybe-uninitialized"


/*
 * Callback methods of variable pricer
 */


/** deinitialization method of variable pricer (called before transformed problem is freed) */
static
SCIP_DECL_PRICEREXIT(pricerExitDynamicpr)
{
   assert( scip != nullptr );
   assert( pricer != nullptr );

   SCIP_PROBDATA* probdata;
   probdata = SCIPgetProbData(scip);

   assert( probdata != nullptr );
   assert( ! probdata->edgeformulation );
   assert( probdata->super_nodes );

   SCIP_PRICERDATA* pricerdata;
   pricerdata = SCIPpricerGetData(pricer);

   assert( pricerdata != nullptr );
   assert( pricerdata->npathsoflength != nullptr );

   SCIP_CALL( printPathLengths(scip, probdata, pricerdata) );

   return SCIP_OKAY;
}


/** reduced cost pricing method of variable pricer for feasible LPs */
static
SCIP_DECL_PRICERREDCOST(pricerRedcostDynamicpr)
{
   assert( scip != nullptr );
   assert( pricer != nullptr );
   assert( result != nullptr );
   assert( lowerbound != nullptr );

   SCIP_PROBDATA* probdata;
   probdata = SCIPgetProbData(scip);

   assert( probdata != nullptr );
   assert( ! probdata->edgeformulation );
   assert( probdata->super_nodes );

   SCIP_PricerData* pricerdata = SCIPpricerGetData(pricer);

   if ( pricerdata->getbasisinfo )
      SCIP_CALL( getBaseInfo(scip, probdata, pricerdata) );

   int nvars = SCIPgetNVars(scip);
   if ( pricerdata->runstabilization )
      SCIP_CALL( dynamicprPricing(scip, probdata, pricer, lowerbound, result, StabilizedPricing) );

   int newvars = SCIPgetNVars(scip) - nvars;
   assert( newvars >= 0 );
   pricerdata->nstabilizedpaths += newvars;

   if ( newvars == 0 )
   {
      SCIP_CALL( dynamicprPricing(scip, probdata, pricer, lowerbound, result, RedCostPricing) );

      if ( pricerdata->runstabilization )
      {
         // update smoothinparam:
         pricerdata->smoothingparam = ( pricerdata->smoothingparam + ( 1 - pricerdata->smoothingparam ) * pricerdata->initsmoothingparam );
         //printf("update stabilization param: %.2f\n", pricerdata->smoothingparam);

         // disable stabilization if smoothingparam is sufficiently close to 1.0
         if ( SCIPisFeasGE(scip, pricerdata->smoothingparam, 0.99) )
         {
            pricerdata->runstabilization = FALSE;
            SCIPinfoMessage(scip, nullptr, "turning off stabilization\n");
         }
      }
      pricerdata->nredcostpaths += SCIPgetNVars(scip) - nvars;
   }

   return SCIP_OKAY;
}


/** Farkas pricing method of variable pricer for infeasible LPs */
static
SCIP_DECL_PRICERFARKAS(pricerFarkasDynamicpr)
{
   assert( scip != nullptr );
   assert( pricer != nullptr );
   assert( result != nullptr );

   SCIP_PROBDATA* probdata;
   probdata = SCIPgetProbData(scip);

   assert( probdata != nullptr );
   assert( ! probdata->edgeformulation );
   assert( probdata->super_nodes );

   SCIP_PricerData* pricerdata = SCIPpricerGetData(pricer);

   int nvars = SCIPgetNVars(scip);
   if ( pricerdata->runinitialpaths )
   {
      SCIP_CALL( generateInitialPaths(scip, probdata, pricer, result) );
      pricerdata->runinitialpaths = FALSE;
   }
   else
   {
      SCIP_CALL( dynamicprPricing(scip, probdata, pricer, nullptr, result, FarkasPricing) );
   }
   assert( SCIPgetNVars(scip) - nvars >= 0 );
   pricerdata->nfarkaspaths += SCIPgetNVars(scip) - nvars;

   return SCIP_OKAY;
}


/** destructor of variable pricer to free user data (called when SCIP is exiting) */
static
SCIP_DECL_PRICERFREE(pricerFreeDynamicpr)
{
   SCIP_PRICERDATA* pricerdata;

   assert(scip != nullptr);
   assert(pricer != nullptr);

   pricerdata = SCIPpricerGetData(pricer);

   if ( pricerdata->getbasisinfo )
      SCIPinfoMessage(scip, nullptr, "\nAverage degeneracy in LPs before pricing:\t %.2f\n", pricerdata->averagedegeneracy);

   SCIPinfoMessage(scip, nullptr, "\nPricer " PRICER_NAME " calls: %d\n", SCIPpricerGetNCalls(pricer));
   SCIPinfoMessage(scip, nullptr, "Pricer " PRICER_NAME " vars generated: %d\n", SCIPpricerGetNVarsFound(pricer));

   SCIPinfoMessage(scip, nullptr, "\nNumber of generated paths during farkas pricing:\t %u\n", pricerdata->nfarkaspaths);
   SCIPinfoMessage(scip, nullptr, "Number of generated paths during stabilized pricing:\t %u\n", pricerdata->nstabilizedpaths);
   SCIPinfoMessage(scip, nullptr, "Number of generated paths during reduced cost pricing:\t %u\n", pricerdata->nredcostpaths);

   if( pricerdata != nullptr)
   {
      if ( pricerdata->useprevduals )
         SCIPfreeBlockMemoryArray(scip, &pricerdata->capconssduals, pricerdata->m);

      if ( pricerdata->npathsoflength != nullptr )
         SCIPfreeBlockMemoryArray(scip, &pricerdata->npathsoflength, pricerdata->m);

      SCIPfreeBlockMemory(scip, &pricerdata);
   }

   return SCIP_OKAY;
}
/** initializer of variable pricer to initialize user data */
static
SCIP_DECL_PRICERINIT(pricerInitDynamicpr)
{
   assert(scip != nullptr);
   assert(pricer != nullptr);

   SCIP_PROBDATA* probdata;
   probdata = SCIPgetProbData(scip);

   assert( probdata != nullptr );
   assert( ! probdata->edgeformulation );
   assert( probdata->super_nodes );

   SCIP_PRICERDATA* pricerdata;
   pricerdata = SCIPpricerGetData(pricer);

   SCIP_CALL( SCIPallocClearBlockMemoryArray(scip, &pricerdata->npathsoflength, probdata->m) );

   pricerdata->m = probdata->m;
   pricerdata->smoothingparam = pricerdata->initsmoothingparam;

   if ( pricerdata->useprevduals )
      SCIP_CALL( SCIPallocClearBlockMemoryArray(scip, &pricerdata->capconssduals, probdata->m) );

   SCIPpricerSetData(pricer, pricerdata);

   return SCIP_OKAY;
}

/*
 * variable pricer specific interface methods
 */

/** creates the dynamicpr variable pricer and includes it in SCIP */
SCIP_EXPORT
SCIP_RETCODE GMCFincludePricerDynamicpr(
   SCIP*                 scip                /**< SCIP data structure */
   )
{
   SCIP_PRICER* pricer = nullptr;
   SCIP_PRICERDATA* pricerdata = nullptr;

   /* create binpacking variable pricer data */
   SCIP_CALL( SCIPallocBlockMemory(scip, &pricerdata) );

   pricerdata->m = 0;
   pricerdata->npricedvars = 0;
   pricerdata->npathsoflength = nullptr;
   pricerdata->nfarkaspaths = 0;
   pricerdata->nstabilizedpaths = 0;
   pricerdata->nredcostpaths = 0;

   pricerdata->capconssduals = nullptr;
   pricerdata->demconsdual = 0.0;

   pricerdata->averagedegeneracy = 0.0;
   pricerdata->npricingrounds = 0;

   SCIP_CALL( SCIPincludePricerBasic(scip, &pricer, PRICER_NAME, PRICER_DESC, PRICER_PRIORITY, PRICER_DELAY,
         pricerRedcostDynamicpr, pricerFarkasDynamicpr, pricerdata) );

   /* set non fundamental callbacks via setter functions */
   SCIP_CALL( SCIPsetPricerInit(scip, pricer, pricerInitDynamicpr) );
   SCIP_CALL( SCIPsetPricerFree(scip, pricer, pricerFreeDynamicpr) );
   SCIP_CALL( SCIPsetPricerExit(scip, pricer, pricerExitDynamicpr) );

   SCIP_CALL( SCIPaddBoolParam(scip, "pricing/" PRICER_NAME "/runinitialpaths", "Run initial paths at the beginning once?", \
      &pricerdata->runinitialpaths, TRUE, DEFAULT_INITIALPATHS, nullptr, nullptr) );

   SCIP_CALL( SCIPaddBoolParam(scip, "pricing/" PRICER_NAME "/stabilization", "Run stabilized pricing before reduced cost pricing?", \
      &pricerdata->runstabilization, TRUE, DEFAULT_STABILIZATION, nullptr, nullptr) );
   SCIP_CALL( SCIPaddRealParam(scip, "pricing/" PRICER_NAME "/initsmoothingparam", "smoothing parameter in stabilization run", \
      &pricerdata->initsmoothingparam, FALSE, DEFAULT_INIT_SMOOTHINGPARAM, 0.0, 1.0, nullptr, nullptr) );
   SCIP_CALL( SCIPaddBoolParam(scip, "pricing/" PRICER_NAME "/useprevduals", "Use dual values of previous pricing round for stabilization?", \
      &pricerdata->useprevduals, TRUE, DEFAULT_USEPREVDUALS, nullptr, nullptr) );

   SCIP_CALL( SCIPaddBoolParam(scip, "pricing/" PRICER_NAME "/getbasisinfo", "compute degeneracy information at every pricing call", \
      &pricerdata->getbasisinfo, FALSE, DEFAULT_GETBASEINFO, nullptr, nullptr) );

   assert(pricer != nullptr);

   return SCIP_OKAY;
}
