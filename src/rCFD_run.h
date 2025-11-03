/******************************************************************************
 * @internal
 * @file        rCFD_run.h
 * @copyright   (C) 2023
 *              Particulate Flow Modelling,
 *              Johannes Kepler University, Linz, Austria
 * @website     www.particulate-flow.at
 * @authors     Stefan Pirker
 *****************************************************************************/

#ifndef RCFD_RUN
#define RCFD_RUN

#include "rCFD_layer.h"
#include "rCFD_post.h"
#include "rCFD_balance.h"


    void run_update_state(rCFD_type* rcfd)
    {
#if RP_NODE
        rcfd->Solver->current_state = 0;

        rcfd->Solver->upcoming_state = 0;
#endif // RP_NODE
    }

    void run_update_layer(rCFD_type* rcfd)
    {
        int prev_layer = rcfd->Solver->current_layer;

        rcfd->Solver->current_layer = rcfd->rCFD_UDF->_user_set_layer(rcfd, rcfd->Solver->current_layer);

        if(rcfd->Solver->current_layer != prev_layer){

            layer_map_from_to(rcfd, prev_layer, rcfd->Solver->current_layer);
        }
    }

    void run_update_balance(rCFD_type* rcfd)
    {
#if RP_NODE
        int     i_layer, i_phase;

        i_layer = rcfd->Solver->current_layer;

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            balance_init_source(rcfd, i_layer, i_phase);
        }
#endif // RP_NODE
    }

#endif
