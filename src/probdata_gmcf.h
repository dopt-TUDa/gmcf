// -*- C++ -*-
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

/**@file   probdata_gmcf.h
 * @brief  Problem class
 * @author Marc Pfetsch
 * @author Jonas Alker
 */

#ifndef PROBDATA_GMCF_H
#define PROBDATA_GMCF_H

#include <scip/scip.h>
#include "struct_probdata.h"

//! init problem data (allocate memory, init variables)
SCIP_EXPORT
SCIP_RETCODE GMCFinitProblem(
   SCIP*                 scip,               /**< SCIP data structure */
   SCIP_PROBDATA**       probdata            /**< problem data structure */
   );

//! free problem data
SCIP_EXPORT
SCIP_RETCODE GMCFfreeProblem(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA**       probdata,           /**< problem data structure */
   SCIP_Bool             original            /**< boolean indicating whether free original probdata or transformed */
   );

//! read graph
SCIP_EXPORT
SCIP_RETCODE GMCFreadGraph(
   SCIP*                 scip,               /**< SCIP data structure */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   const char*           filename            /**< name of graph file to read */
   );

//! setup problem (create variables and constraints)
SCIP_EXPORT
SCIP_RETCODE GMCFsetupProblem(
   SCIP*                 scip,               /**< SCIP data structure */
   SCIP_PROBDATA*        probdata            /**< problem data structure */
   );

//! init data structures
SCIP_EXPORT
SCIP_RETCODE GMCFinitDatastructures(
   SCIP*                 scip,               /**< SCIP data structure */
   SCIP_PROBDATA*        probdata            /**< problem data structure */
   );

/** write solution in "edge.solu" in edge form */
SCIP_EXPORT
SCIP_RETCODE GMCFwriteEdgeSolu(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_SOL*             sol,                /**< solution to print */
   const char*           solufilename        /**< file to store solution in edge_formulation */
   );

/** convert given solution in path formulation into edge based solution */
SCIP_EXPORT
SCIP_RETCODE GMCFconvertToEdgeSol(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   SCIP_SOL*             sol,                /**< solution to print */
   SCIP_Real*            flowvals            /**< pointer to store flowvals at */
   );

#endif
