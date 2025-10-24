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

/**@file   generate_model.cpp
 * @brief  generation of variables and constraints for gmcf problem, suitable for path and edge formulation
 * @author Marc Pfetsch
 * @author Jonas Alker
 */

#include "probdata_gmcf.h"
#include "graph.h"
#include "scip/cons_linear.h"
#include "pricer_dynamicpr.h"

#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
//! create empty (modifyable) constraint for every edge in graph
SCIP_EXPORT
SCIP_RETCODE createEmptyConss(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata            /**< problem data structure */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( probdata->G != nullptr );
   assert( probdata->capconss == nullptr );
   assert( probdata->demcons == nullptr );

   assert( ! probdata->edgeformulation );
   assert( probdata->super_nodes );

   Graph &G = *probdata->G;

   char name[SCIP_MAXSTRLEN];

   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &probdata->capconss, probdata->m) );

   size_t ecounter = 0;
   EdgeIterator eit, eend;
   for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
   {
      Edge e = *eit;

      (void) SCIPsnprintf(name, SCIP_MAXSTRLEN, "");

      SCIP_Real lhs = -SCIPinfinity(scip);
      SCIP_Real rhs = boost::get(edge_upperbound_t(), G, e);
      boost::put(edge_edgeindex_t(), G, e, ecounter);

      SCIP_CALL( SCIPcreateConsBasicLinear(scip, &(probdata->capconss[ecounter]), name, 0, nullptr, nullptr, lhs, rhs) );
      SCIP_CALL( SCIPsetConsModifiable(scip, probdata->capconss[ecounter], TRUE) );
      if ( probdata->lazycapconss )
      {
         SCIP_CALL( SCIPsetConsInitial(scip, probdata->capconss[ecounter], FALSE) );
         //SCIP_CALL( SCIPsetConsRemovable(scip, probdata->capconss[ecounter], TRUE) );
      }
         SCIP_CALL( SCIPaddCons(scip, probdata->capconss[ecounter]) );

      ++ecounter;
   }

   (void) SCIPsnprintf(name, SCIP_MAXSTRLEN, "");

   SCIP_Real lhs = -boost::get(vertex_supply_t(), G, (Vertex) (probdata->n - 1));
   SCIP_Real rhs = -boost::get(vertex_supply_t(), G, (Vertex) (probdata->n - 1));

   SCIP_CALL( SCIPcreateConsBasicLinear(scip, &(probdata->demcons), name, 0, nullptr, nullptr, lhs, rhs) );
   SCIP_CALL( SCIPsetConsModifiable(scip, probdata->demcons, TRUE) );
   SCIP_CALL( SCIPaddCons(scip, probdata->demcons) );

   return SCIP_OKAY;
}


//! creation of vars and conss for edge formulation
SCIP_EXPORT
SCIP_RETCODE createEdgeFormulation(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata            /**< problem data structure */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( probdata->G != nullptr );
   assert( probdata->capconss == nullptr );
   assert( probdata->demcons == nullptr );
   assert( probdata->edgeformulation );

   Graph &G = *probdata->G;

   size_t maxdeg = 0;
   size_t* degree;
   SCIP_CALL( SCIPallocClearBlockMemoryArray(scip, &degree, probdata->n) );
   EdgeIterator eit, eend;
   for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
   {
      Edge e = *eit;
      Vertex s = boost::source(e, G);
      Vertex t = boost::target(e, G);
      ++(degree[s]);
      ++(degree[t]);
      maxdeg = MAX( MAX( maxdeg, degree[s] ), degree[t] );
   }
   SCIPfreeBlockMemoryArray(scip, &degree, probdata->n);

   // list of conss
   SCIP_Cons** conss;
   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &conss, probdata->n) );

   // list of all vars
   SCIP_VAR** vars;
   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &vars, probdata->m) );

   // create variable list of list of vars. consvars[i] collects the vars included in the i-th flow conservation constraint
   SCIP_VAR*** consvars;
   SCIP_Real** consvals;
   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &consvars, probdata->n) );
   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &consvals, probdata->n) );
   for ( size_t i = 0; i < probdata->n; ++i)
   {
      SCIP_CALL( SCIPallocBlockMemoryArray(scip, &(consvars[i]), maxdeg) );
      SCIP_CALL( SCIPallocBlockMemoryArray(scip, &(consvals[i]), maxdeg) );
   }
   size_t* varcounter;
   SCIP_CALL( SCIPallocClearBlockMemoryArray(scip, &varcounter, probdata->n) );

   char name[SCIP_MAXSTRLEN];
   size_t i = 0;
   for ( boost::tie(eit, eend) = boost::edges(G); eit != eend; ++eit )
   {
      Edge e = *eit;
      Vertex s = boost::source(e, G);
      Vertex t = boost::target(e, G);

      (void) SCIPsnprintf(name, SCIP_MAXSTRLEN, "ye%lu_%lu", s, t);

      SCIP_Real edgecost = boost::get(edge_cost_t(), G, e);
      SCIP_Real lowerbound = 0.0;
      SCIP_Real upperbound = boost::get(edge_upperbound_t(), G, e);
      SCIP_Real efficiency = boost::get(edge_efficiency_t(), G, e);
      boost::put(edge_edgeindex_t(), G, e, i);

      SCIP_CALL( SCIPcreateVar(scip, &vars[i], name, lowerbound, upperbound, edgecost, SCIP_VARTYPE_CONTINUOUS, TRUE, FALSE, nullptr, nullptr, nullptr, nullptr, nullptr) );
      SCIP_CALL( SCIPaddVar(scip, vars[i]) );

      consvars[s][varcounter[s]] = vars[i];
      consvals[s][varcounter[s]] = 1;
      ++(varcounter[s]);

      consvars[t][varcounter[t]] = vars[i];
      consvals[t][varcounter[t]] = - efficiency;
      ++(varcounter[t]);

      ++i;
   }

   // create constraints
   VertexIterator vit, vend;
   for ( boost::tie(vit, vend) = boost::vertices(G); vit != vend; ++vit )
   {
      Vertex v = *vit;

      // no constraint for super-source
      if ( probdata->super_nodes && v == 0 )
         continue;

      (void) SCIPsnprintf(name, SCIP_MAXSTRLEN, "Flowconservation_%u", v);

      SCIP_Real supply = boost::get(vertex_supply_t(), G, v);

      SCIP_Real lhs;
      SCIP_Real rhs;
      if ( probdata->super_nodes )
      {
         if ( v == probdata->n-1 )
         {
            // constraint for super-target
            lhs = supply;
            rhs = supply;
         }
         else
         {
            // flow conservation for every regular vertex
            assert( v > 0 && v < probdata->n-1 );
            lhs = 0.0;
            rhs = 0.0;
         }
      }
      else
      {
         if ( SCIPisFeasGT(scip, supply, 0.0) )
         {
            // excess \leq supply for input node
            lhs = -SCIPinfinity(scip);
            rhs = supply;
         }
         else if ( SCIPisFeasLE(scip, supply, 0.0) )
         {
            // excess == supply for output and regular nodes ( supply == 0 for regular)
            lhs = supply;
            rhs = supply;
         }
      }
      assert( varcounter[v] <= maxdeg );
      SCIP_CALL( SCIPcreateConsBasicLinear(scip, &(conss[v]), name, (int) varcounter[v], consvars[v], consvals[v], lhs, rhs) );

      SCIP_CALL( SCIPaddCons(scip, conss[v]) );
      SCIP_CALL( SCIPreleaseCons(scip, &(conss[v])) );
   }

   SCIPfreeBlockMemoryArray(scip, &varcounter, probdata->n);

   for ( i = 0; i < probdata->n; ++i)
   {
      SCIPfreeBlockMemoryArray(scip, &(consvars[i]), maxdeg);
      SCIPfreeBlockMemoryArray(scip, &(consvals[i]), maxdeg);
   }

   for ( i = 0; i < probdata->m; ++i)
   {
      SCIP_CALL( SCIPreleaseVar(scip, &(vars[i])) );
   }

   SCIPfreeBlockMemoryArray(scip, &consvars, probdata->n);
   SCIPfreeBlockMemoryArray(scip, &consvals, probdata->n);

   SCIPfreeBlockMemoryArray(scip, &conss, probdata->n);

   SCIPfreeBlockMemoryArray(scip, &vars, probdata->m);

   return SCIP_OKAY;
}


//! create one initial path for the path formulation to avoid empty LP
SCIP_EXPORT
SCIP_RETCODE createOneInitialPath(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_Bool&            infeasible          /**< whether infeasibility was detected */
   )
{
   assert( scip != nullptr );
   assert( probdata != nullptr );

   infeasible = FALSE;
   Graph& G = *probdata->G;

   // pricercosts should be initialized as standard costs at problem creating stage

   // dynamic progr:
   SCIP_Real shortestpathcost;
   Edge* preedges;
   SCIP_CALL( SCIPallocBufferArray(scip, &preedges, probdata->n) );

   SCIP_CALL( dynamicProgramming(scip, probdata, nullptr, 0, &G, 0, SCIPinfinity(scip), shortestpathcost, preedges) );

   // check whether infeasibiility was detected
   if ( SCIPisInfinity(scip, shortestpathcost) )
   {
      SCIPfreeBufferArray(scip, &preedges);
      SCIPinfoMessage(scip, nullptr, "target not reachable from source by path of finite cost");
      infeasible = TRUE;

      return SCIP_OKAY;
   }

   // generate path from predecessors
   SCIP_VAR* var;

   char name[SCIP_MAXSTRLEN];
   (void) SCIPsnprintf(name, SCIP_MAXSTRLEN, "yp_init");


   // create variable
   SCIP_Real lb = 0.0;
   SCIP_Real ub = SCIPinfinity(scip);

   SCIP_CALL( SCIPcreateVarBasic(scip, &var, name, lb, ub, 0.0, SCIP_VARTYPE_CONTINUOUS) );
   // var is by default initial
   SCIP_CALL( SCIPvarSetRemovable(var, TRUE) );

   SCIP_CALL( SCIPaddVar(scip, var) );

   // add var to constraints
   SCIP_CALL( SCIPconsAddCoef(scip, probdata->demcons, var, 1.0) );

   // calculate pathcost for objective
   SCIP_Real effprod = 1;
   SCIP_Real pathcost = 0;

   Vertex v = probdata->n - 1;
   while ( v != 0 )
   {
      Edge e = preedges[v];
      assert( boost::target(e, G) == v );

      effprod *= boost::get(edge_efficiency_t(), G, e);
      pathcost += boost::get(edge_cost_t(), G, e) / effprod;
      size_t edgeindex = boost::get(edge_edgeindex_t(), G, e);

      SCIP_CALL( SCIPconsAddCoef(scip, probdata->capconss[edgeindex], var, 1 / effprod) );

      v = boost::source(e, G);
   }
   SCIP_CALL( SCIPchgVarObj(scip, var, pathcost) );
   SCIP_CALL( SCIPreleaseVar(scip, &var) );

   SCIPfreeBufferArray(scip, &preedges);

   return SCIP_OKAY;
}

#pragma GCC diagnostic warning "-Wmaybe-uninitialized"