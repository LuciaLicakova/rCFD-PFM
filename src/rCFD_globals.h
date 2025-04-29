/******************************************************************************
 * @internal
 * @file        rCFD_globals.h
 * @copyright   (C) 2021
 *              Particulate Flow Modelling,
 *              Johannes Kepler University, Linz, Austria
 * @website     www.particulate-flow.at
 * @authors     Stefan Pirker
 *****************************************************************************/

#ifndef RCFD_GLOBALS
#define RCFD_GLOBALS

// forward declaration
typedef struct Fluent_Topo_struct Fluent_Topo_type;

#if 1   /* global vars */

static int g_uds_offset = 0;
static int g_start_n_time = 0;
static void *myrcfd = NULL;
static Fluent_Topo_type *Fluent_Topo = NULL;

#endif

#endif
