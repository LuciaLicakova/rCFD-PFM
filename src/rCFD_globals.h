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

static void *myrcfd = NULL;
static Fluent_Topo_type *Fluent_Topo = NULL;

#if RP_NODE

static int g_uds_offset = 0;
static int g_start_timestep = 0;

void cheat_compiler(void){

    if(0 == 1){ // this crime was comitted by StPi to still nerving compiler warnings

        g_uds_offset = g_start_timestep;
        g_start_timestep = g_uds_offset;
    }
}

#endif

#endif
