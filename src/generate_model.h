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

/**@file   generate_model.h
 * @brief  generation of variables and constraints for gmcf problem, suitable for path and edge formulation
 * @author Marc Pfetsch
 * @author Jonas Alker
 */

#include "scip/scip.h"

//! create empty (modifyable) constraint for every edge in graph
SCIP_EXPORT
SCIP_RETCODE createEmptyConss(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata            /**< problem data structure */
   );

//! creation of vars and conss for edge formulation
SCIP_EXPORT
SCIP_RETCODE createEdgeFormulation(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata            /**< problem data structure */
   );

//! create one initial path for the path formulation to avoid empty LP
SCIP_EXPORT
SCIP_RETCODE createOneInitialPath(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_Bool&            infeasible          /**< whether infeasibility was detected */
   );
