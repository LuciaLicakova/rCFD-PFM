#include <stdio.h>
#include <string.h> //memset
#include <time.h>	// clock

#include "rCFD_types.h"
#include "rCFD_globals.h"
#include "rCFD_memory.h"
#include "rCFD_parallel.h"
#include "rCFD_defaults.h"
#include "rCFD_macros.h"
#include "rCFD_init.h"
#include "rCFD_layer.h"
//#include "rCFD_topo.h"
//#include "rCFD_run.h"
//#include "rCFD_shift.h"
//#include "rCFD_swap.h"
//#include "rCFD_balance.h"
#include "rCFD_post.h"
#include "rCFD_free.h"

#include "rCFD_user.h"

/* (C)  2021-23
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_init_all)
/*************************************************************************************/
{
    init_all_for_run();

	post_init_all();
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_free_all)
/*************************************************************************************/
{
    free_all();

    parallel_free_all();

	post_free();
}
