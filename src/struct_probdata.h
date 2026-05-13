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

/**@file   struct_probdata.h
 * @brief  definition of problem data
 * @author Marc Pfetsch
 * @author Jonas Alker
 */

#ifndef STRUCT_PROBDATA_H
#define STRUCT_PROBDATA_H

#include "graph.h"

//! GMCF problem data
struct SCIP_ProbData
{
   // globally used fields
   Graph*                G;                  //!< graph
   size_t                n;                  //!< number of nodes of G
   size_t                m;                  //!< number of edges of G
   SCIP_Bool             edgeformulation;    //!< is edge formulation used. Default: false
   SCIP_Bool             super_nodes;        //!< are super-source and super-target introduced, if !edgeformulation: super-nodes = True. Default: true
   SCIP_Bool             displaysolution;    //!< should the solution be printed after the model is solved? Default: false
   SCIP_Bool             crossoverbasicsol;  //!< should the solution obtained be transformed into a basic solution of the edge formulation (post processing)
   SCIP_Bool             sensitivities;      //!< should sensitivities be constructed (post processing)
   SCIP_Bool             lazycapconss;       //!< set capacity constraints lazy
   int                   maxnvarswhilepric;  //!< maximum number of paths to be generated during pricing

   SCIP_Real             constantcost;       //!< constant cost value; -1 if not used
   SCIP_Real             constanteff;        //!< constant efficiency value; -1 if not used

   // used for standard (single timestep) gmcf solver
   SCIP_CONS**           capconss;           //!< capacity constraint for each edge (used for path formulation)
   SCIP_CONS*            demcons;            //!< demand constraint for super-target (used for path formulation)
   Vertex*               demandnodes;        //!< nodes in graph with positive demand value
   Edge*                 demandedges;        //!< edges in graph with positive demand value
   size_t                ndemand;            //!< number of demand nodes
   int                   maxnpredemand;      //!< maximum number of demand nodes such that predemand nodes are stored
   SCIP_Bool             storedpredemand;    //!< whether predemandedges have been stored
   Edge**                predemandedges;     //!< arcs in graph leading to a demandnode
   size_t*               npredemand;         //!< number of arcs to demand node
};
typedef struct SCIP_ProbData SCIP_PROBDATA;

#endif
