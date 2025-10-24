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

/**@file   pricer_dynamicpr.h
 * @ingroup PRICERS
 * @brief  dynamicpr variable pricer
 * @author Jonas Alker
 */

#ifndef __SCIP_PRICER_DYNAMICPR_H__
#define __SCIP_PRICER_DYNAMICPR_H__


#include <scip/scip.h>
#include "graph.h"

#ifdef __cplusplus
extern "C" {
#endif


/**! find edge for given pair of nodes */
SCIP_EXPORT
SCIP_RETCODE findEdge(
   const Graph*          G,                  /**< graph */
   Vertex                source,             /**< sourcenode */
   Vertex                target,             /**< targetnode */
   Edge&                 edge                /**< pointer to store the edge */
   );


/**! dynamic programming algorithm */
SCIP_EXPORT
SCIP_RETCODE dynamicProgramming(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_PRICER*          pricer,             /**< current pricer */
   int                   maxnvars,           /**< max vars to create */
   const Graph*          G,                  /**< boost graph structure */
   Vertex                source,             /**< source node to start dynamic programming algorithm from, source = 0 for standard dynamic programming */
   SCIP_Real             threshhold,         /**< threshhold a shortest path should fall below */
   SCIP_Real&            shortestpathcost,   /**< pointer to store cost of shortest path */
   Edge*                 preedges            /**< pointer to store previous edges of each node */
   );


/** creates the dynamicpr variable pricer and includes it in SCIP */
SCIP_EXPORT
SCIP_RETCODE GMCFincludePricerDynamicpr(
   SCIP*                 scip                /**< SCIP data structure */
   );

#ifdef __cplusplus
}
#endif

#endif
