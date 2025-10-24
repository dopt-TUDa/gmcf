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

/**@file   main.cpp
 * @brief  main file for GMCF - Column Generation for Generalized Min Cost Flow Problem
 * @author Marc Pfetsch
 * @author Jonas Alker
 */

#include "probdata_gmcf.h"
#include <scip/scipdefplugins.h>
#include "pricer_dynamicpr.h"
#include "heur_greedypaths.h"


//! macro to check for a SCIP error and possibly exit
#define SCIP_CALL_ERROR(x)   do                                                                               \
                       {                                                                                      \
                          SCIP_RETCODE _restat_;                                                              \
                          if( (_restat_ = (x)) != SCIP_OKAY )                                                 \
                          {                                                                                   \
                             SCIPprintError(_restat_);                                                        \
                             return -1;                                                                       \
                           }                                                                                  \
                       }                                                                                      \
                       while( FALSE )


//! read comand line arguments
static
SCIP_Bool readArguments(
   SCIP*                 scip,               /**< SCIP pointer */
   SCIP_PROBDATA*        probdata,           /**< problem data structure */
   int                   argc,               /**< number of shell parameters */
   const char**          argv,               /**< array with shell parameters */
   const char**          filename,           /**< file name for network from arguments */
   const char**          settingsname,       /**< name of settings file */
   const char**          solutionfile,       /**< name of solution file */
   SCIP_Real&            timelimit,          /**< time limit read from arguments */
   SCIP_Real&            memlimit,           /**< memory limit read from arguments */
   SCIP_Longint&         nodelimit,          /**< node limit read from arguments */
   int&                  dispfreq,           /**< display frequency */
   int&                  verblvl             /**< display verbosity  */
   )
{
   char usage[5000];
   int i;

   assert( scip != nullptr );
   assert( probdata != nullptr );
   assert( argv != nullptr );
   assert( filename != nullptr );
   assert( settingsname != nullptr );

   // init usage text
   (void) snprintf(usage, (unsigned long)5000, "usage: <filename> [-s <setting file>] [-l <solution file>] [-t <time limit>] [-m <mem limit>] [-n <node limit>] [-d <display frequency>] [-v <display verbosity>]");
   assert( strlen(usage) < 5000 );

   // init arguments
   *filename  = nullptr;
   *settingsname = nullptr;
   *solutionfile = nullptr;
   timelimit = SCIPinfinity(scip);
   memlimit = SCIPinfinity(scip);
   nodelimit = SCIP_LONGINT_MAX;
   dispfreq = -1;
   verblvl = -1;

   if ( argc <= 1 )
   {
      SCIPinfoMessage(scip, nullptr, "%s\n", usage);
      return FALSE;
   }

   *filename = argv[1];

   // check all remaining arguments
   i = 2;
   while ( i < argc )
   {
      // check for settings file
      if ( strcmp(argv[i], "-s") == 0 )
      {
         ++i;
         if ( i >= argc || argv[i] == nullptr )
         {
            SCIPinfoMessage(scip, nullptr, "Error: No setting file name supplied.\n\n");
            SCIPinfoMessage(scip, nullptr, "%s\n", usage);
            return FALSE;
         }
         *settingsname = argv[i];
      }
      // check for solution file
      else if ( strcmp(argv[i], "-l") == 0 )
      {
         ++i;
         if ( i >= argc || argv[i] == nullptr )
         {
            SCIPinfoMessage(scip, nullptr, "Error: No solution file name supplied.\n\n");
            SCIPinfoMessage(scip, nullptr, "%s\n", usage);
            return FALSE;
         }
         *solutionfile = argv[i];
      }
      // check for time limit
      else if ( strcmp(argv[i], "-t") == 0 )
      {
         ++i;
         if ( i >= argc || argv[i] == nullptr )
         {
            SCIPinfoMessage(scip, nullptr, "No time limit supplied.\n\n");
            SCIPinfoMessage(scip, nullptr, "%s\n", usage);
            return FALSE;
         }
         timelimit = atof(argv[i]);
      }
      // check for memory limit
      else if ( strcmp(argv[i], "-m") == 0 )
      {
         ++i;
         if ( i >= argc || argv[i] == nullptr )
         {
            SCIPinfoMessage(scip, nullptr, "No memory limit supplied.\n\n");
            SCIPinfoMessage(scip, nullptr, "%s\n", usage);
            return FALSE;
         }
         memlimit = atof(argv[i]);
      }
      // check for node limit
      else if ( strcmp(argv[i], "-n") == 0 )
      {
         ++i;
         if ( i >= argc || argv[i] == nullptr )
         {
            SCIPinfoMessage(scip, nullptr, "No node limit supplied.\n\n");
            SCIPinfoMessage(scip, nullptr, "%s\n", usage);
            return FALSE;
         }
         nodelimit = atol(argv[i]);
      }
      // check for display frequency
      else if ( strcmp(argv[i], "-d") == 0 )
      {
         ++i;
         if ( i >= argc || argv[i] == nullptr )
         {
            SCIPinfoMessage(scip, nullptr, "No display frequency supplied.\n\n");
            SCIPinfoMessage(scip, nullptr, "%s\n", usage);
            return FALSE;
         }
         dispfreq = atoi(argv[i]);
      }
      // check for display verbosity
      else if ( strcmp(argv[i], "-v") == 0 )
      {
         ++i;
         if ( i >= argc || argv[i] == nullptr )
         {
            SCIPinfoMessage(scip, nullptr, "No verbosity level supplied.\n\n");
            SCIPinfoMessage(scip, nullptr, "%s\n", usage);
            return FALSE;
         }
         verblvl = atoi(argv[i]);
      }
      else
      {
	SCIPinfoMessage(scip, nullptr, "Unknown argument %s.\n\n", argv[i]);
	SCIPinfoMessage(scip, nullptr, "%s\n", usage);
        return FALSE;
      }
      ++i;
   }

   return TRUE;
}


//! main function for solving the generalized mincost flow problem
int main(
   int                   argc,               /**< number of command line arguments */
   const char**          argv                /**< array of command line arguments */
   )
{
   // initialize SCIP
   SCIP* scip;
   SCIP_CALL( SCIPcreate(&scip) );

   // output GMCF banner
   SCIPinfoMessage(scip, nullptr, "GMCF: Generalized Min-Cost Flows - Solving with Column Generation\n");
   SCIPinfoMessage(scip, nullptr, "Part of RODES Project - Robust Optimization for the Design of Energy Systems, TU Darmstadt, 2023-2026\n\n");

   // output SCIP banner
   SCIPprintVersion(scip, nullptr);
   SCIPinfoMessage(scip, nullptr, "\n");
   SCIPprintExternalCodes(scip, nullptr);
   SCIPinfoMessage(scip, nullptr, "\n");

   // include basic plugins
   SCIP_CALL( SCIPincludeDefaultPlugins(scip) );
   SCIP_CALL( GMCFincludePricerDynamicpr(scip) );
   SCIP_CALL( GMCFincludeHeurGreedyPaths(scip) );

   SCIP_CALL( SCIPsetIntParam(scip, "display/curcols/active", 2) );
   SCIP_CALL( SCIPsetIntParam(scip, "display/strongbranchs/active", 0) );

   // init problem data (allocate memory)
   SCIP_PROBDATA* probdata;
   SCIP_CALL_ERROR( GMCFinitProblem(scip, &probdata) );
   assert( probdata != nullptr );

   const char* filename;
   const char* settingsname;
   const char* solutionfile;
   SCIP_Real timelimit;
   SCIP_Real memlimit;
   SCIP_Longint nodelimit;
   int dispfreq;
   int verblvl;

   if ( ! readArguments(scip, probdata, argc, argv, &filename, &settingsname, &solutionfile, timelimit, memlimit, nodelimit, dispfreq, verblvl) )
   {
      SCIP_CALL_ERROR( GMCFfreeProblem(scip, &probdata, TRUE) );
      SCIP_CALL_ERROR( SCIPfree(&scip) );
      BMScheckEmptyMemory();
      return -1;
   }

   // set time, node, and memory limit
   if ( ! SCIPisInfinity(scip, timelimit) )
   {
      SCIP_CALL_ERROR( SCIPsetRealParam(scip, "limits/time", timelimit) );
   }

   if ( ! SCIPisInfinity(scip, memlimit) )
   {
      SCIP_CALL_ERROR( SCIPsetRealParam(scip, "limits/memory", memlimit) );
   }

   if ( nodelimit < SCIP_LONGINT_MAX )
   {
      SCIP_CALL_ERROR( SCIPsetLongintParam(scip, "limits/nodes", nodelimit) );
   }

   if ( dispfreq >= 0 )
   {
      SCIP_CALL_ERROR( SCIPsetIntParam(scip, "display/freq", dispfreq) );
   }

   if ( verblvl >= 0 && verblvl <= 5 )
   {
      SCIP_CALL_ERROR( SCIPsetIntParam(scip, "display/verblevel", verblvl) );
   }

   // check for parameters
   if ( settingsname != nullptr )
   {
      if ( SCIPfileExists(settingsname) )
      {
         SCIPinfoMessage(scip, nullptr, "Reading parameter file <%s> ...\n\n", settingsname);
         SCIP_CALL_ERROR( SCIPreadParams(scip, settingsname) );

         // cannot use path formulation without super-nodes
         assert( probdata->edgeformulation || probdata->super_nodes );
      }
      else
      {
         SCIPwarningMessage(scip, "parameter file <%s> not found - using default parameters.\n", settingsname);
      }
   }

   // read graph
   SCIP_CALL_ERROR( GMCFreadGraph(scip, probdata, argv[1]) );

   // setup problem (create variables and constraints)
   SCIP_CALL( GMCFsetupProblem(scip, probdata) );

   // print changed paramters
   SCIPinfoMessage(scip, nullptr, "\nChanged settings:\n");
   SCIP_CALL_ERROR( SCIPwriteParams(scip, nullptr, FALSE, TRUE) );
   SCIPinfoMessage(scip, nullptr, "\n");

   // possibly read solution
   if ( solutionfile != nullptr )
   {
      SCIPinfoMessage(scip, nullptr, "Reading solution file <%s> ...\n", solutionfile);
      SCIP_CALL_ERROR( SCIPreadSol(scip, solutionfile) );
   }
   else
   {
      SCIPinfoMessage(scip, nullptr, "\nOriginal problem has %d variables (%d bin, %d int, %d impl, %d cont) and %d constraints.\n",
         SCIPgetNOrigVars(scip), SCIPgetNOrigBinVars(scip), SCIPgetNOrigIntVars(scip), SCIPgetNOrigImplVars(scip), SCIPgetNOrigContVars(scip), SCIPgetNOrigConss(scip));
   }

   // SCIP_CALL( SCIPwriteOrigProblem(scip, "edge.lp", nullptr, FALSE ) );

   // solve problem
   SCIP_CALL( SCIPsolve(scip) );
   SCIP_CALL( SCIPprintStatistics(scip, nullptr) );

   SCIPinfoMessage(scip, nullptr, "\nNumber of LP iterations:\t %lld\n", SCIPgetNLPIterations(scip));

   // print solution
   if ( probdata->displaysolution && SCIPgetNSols(scip) > 0 )
   {
      SCIP_SOL* sol = SCIPgetBestSol(scip);
      SCIP_CALL( SCIPprintSol(scip, sol, nullptr, FALSE) );
   }

   if ( ! probdata->edgeformulation )
   {
      if ( SCIPgetNSols(scip) > 0 )
      {
         SCIP_SOL* sol= SCIPgetBestSol(scip);

         int nvars = SCIPgetNVars(scip);
         SCIP_Var** vars = SCIPgetVars(scip);

         SCIP_Real* vals;
         SCIP_CALL( SCIPallocBlockMemoryArray(scip, &vals, nvars) );

         SCIP_CALL( SCIPgetSolVals(scip, sol, nvars, vars, vals) );

         int nnonz = 0;
         int nheurnonz = 0;
         for ( int k = 0; k < nvars; ++k)
         {
            if ( SCIPisFeasLE(scip, vals[k], 0.0) )
            {
               continue;
            }
            ++nnonz;
            char name[SCIP_MAXSTRLEN];
            (void) SCIPsnprintf(name, SCIP_MAXSTRLEN, SCIPvarGetName(vars[k]));
            if ( ! probdata->edgeformulation && strncmp(name, "h", 1) == 0)
               ++nheurnonz;
         }

         SCIPinfoMessage(scip, nullptr, "\nNumber of non-zero variables in best solution:\t %d\n", nnonz);
         SCIPinfoMessage(scip, nullptr, "of that found in heuristic:\t\t\t %d\n", nheurnonz);

         SCIPfreeBlockMemoryArray(scip, &vals, nvars);
      }
   }

   // free SCIP
   // SCIPprintMemoryDiagnostic(scip);
   SCIP_CALL( SCIPfree(&scip) );

   BMScheckEmptyMemory();

   return SCIP_OKAY;
}
