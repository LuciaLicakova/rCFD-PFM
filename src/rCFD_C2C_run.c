#include <stdio.h>
#include <string.h> //memset
#include <time.h>   // clock

#include "rCFD_library.h"
#include "rCFD_fluent.h"
#include "rCFD_types.h"
#include "rCFD_globals.h"
#include "rCFD_memory.h"
#include "rCFD_macros.h"
#include "rCFD_parallel.h"
#include "rCFD_defaults.h"
#include "rCFD_init.h"
#include "rCFD_layer.h"
#include "rCFD_topo.h"
#include "rCFD_run.h"
#include "rCFD_shift.h"
#include "rCFD_swap.h"
#include "rCFD_balance.h"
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
    fluent_init_topo();

    rcfd_register_user_function("user_init_cells",      (void(*)(void))fluent_init_cells);
    rcfd_register_user_function("user_init_faces",      (void(*)(void))fluent_init_faces);
    rcfd_register_user_function("user_init_cell_hosts", (void(*)(void))fluent_init_cell_hosts);

    init_all_for_run();

    post_init_all();
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_read_DB)
/*************************************************************************************/
{
    Solver.stopwatch[code_read] = clock();

    topo_read();

    shift_read();

    layer_read();

    post_read();
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_run)
/*************************************************************************************/
{

    int         i_run, i_phase;

    Solver.stopwatch[code_run] = clock();

    loop_runs{

        /* Update state, layer and frame */
        {
            run_update_state();

            run_update_layer();

            run_update_frame();

            run_update_balance();
        }

        /* User access before phase loop */
        {
            rCFD_UDF._user_access_data_before_phase_loop();
        }

        loop_phases{

            /* I: Initialization (weights, data_shift/swap, balance) */
            {
                run_init_loop_phases(i_phase);
            }

            /* User access before shift */
            {

                rCFD_UDF._user_access_data_before_shift(i_phase);
            }

            /* Cell shifts */
            {

                if(Solver_Dict.data_convection_on){

                    Solver.stopwatch[code_run_shift] = clock();

                    shift_data(i_phase);

                    shift_fill(i_phase);

                    post_run_shift(i_phase);
                }
            }

            /* Face swaps */
            {
                Solver.stopwatch[code_run_swap] = clock();

                if(Solver_Dict.face_swap_diffusion_on){

                    swap_data(i_phase);
                }

                if(Solver_Dict.data_drifting_on && Solver.current_layer == 0){

                    swap_drift_data(i_phase);
                }

                if(Solver_Dict.data_binarization_on){

                    swap_binarize_data(i_phase);
                }

                post_run_swap(i_phase);
            }

            /* User access after swap */
            {
                rCFD_UDF._user_access_data_after_swap(i_phase);
            }

            /* Balance correction */
            {
                Solver.stopwatch[code_run_balance] = clock();

                balance_update(i_phase);

                balance_correct(i_phase);

                balance_control_conc_sum(i_phase);

                post_run_balance(i_phase);
            }

        }

        /* User access after phase loop */
        {

            rCFD_UDF._user_post();
        }

        Solver.global_run_counter++;

        Solver.global_time += Solver.timestep_width[Solver.current_layer];

    }   // loop_runs

    post_run();
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_free_all)
/*************************************************************************************/
{
    free_all();

    parallel_free_all();

    post_free();

    fluent_free_topo();
}
