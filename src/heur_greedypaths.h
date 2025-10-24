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

/**@file   heur_greedypaths.h
 * @ingroup PRIMALHEURISTICS
 * @brief  generates primal solution based on greedy algorithm
 * @author Jonas Alker
 */

#ifndef __SCIP_HEUR_GREEDY_PATHS_H__
#define __SCIP_HEUR_GREEDY_PATHS_H__


#include "scip/scip.h"

#ifdef __cplusplus
extern "C" {
#endif

/** creates the greedy paths primal heuristic and includes it in SCIP */
SCIP_EXPORT
SCIP_RETCODE GMCFincludeHeurGreedyPaths(
   SCIP*                 scip                /**< SCIP data structure */
   );

#ifdef __cplusplus
}
#endif

#endif
