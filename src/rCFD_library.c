/* (C)  2021-23
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

#include "udf.h"

#include <stdio.h>
#include <string.h> //memset, strcmp
#include <time.h>   // clock

#include "rCFD_library.h"
#include "rCFD_types.h"
#include "rCFD_memory.h"
#include "rCFD_macros.h"
#include "rCFD_dict.h"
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


/**
 */
void rcfd_open()
{
    user_register_default_functions();
}

/**
 * @brief initialize all data structures for specified mode
 *
  * @param mode      preparation (0) or run (1) mode
 */
void rcfd_init(int mode)
{
    if(rCFD_UDF._user_init_cells == NULL){

        Message0("\nERROR: Initialization requires user function 'user_init_cells'");
        return;
    }
    if(rCFD_UDF._user_init_faces == NULL){

        Message0("\nERROR: Initialization requires user function 'user_init_faces'");
        return;
    }
    if(rCFD_UDF._user_init_cell_hosts == NULL){

        Message0("\nERROR: Initialization requires user function 'user_init_cell_hosts'");
        return;
    }

    switch(mode){

    case preparation_mode:
        init_all_for_prep();
        break;
    case run_mode:
        init_all_for_run();
        post_init_all();
        break;
    }
}

/**
 * @brief read rCFD database (cell-to-cell shift pattern)
 */
void rcfd_read_db()
{
    Solver.stopwatch[code_read] = clock();

    topo_read();

    shift_read();

    layer_read();

    post_read();
}

/**
 * @brief run rCFD timestep cycles
 */
void rcfd_run()
{
    int i_run, i_phase;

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

/**
 */
void rcfd_close()
{
    free_all();

    parallel_free_all();

    post_free();

    free_rcfd();
}

/**
 * @brief register user defined functions
 *
 * @param udf       name of user defined function to register to
 * @param callback  user function to be registered
 */
int rcfd_register_user_function(const char *udf, void (*callback)(void))
{

    if(strcmp(udf, "user_set_Solver_Dict") == 0){

        rCFD_UDF._user_set_Solver_Dict   = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_File_Dict") == 0){

        rCFD_UDF._user_set_File_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Phase_Dict") == 0){

        rCFD_UDF._user_set_Phase_Dict    = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Tracer_Dict") == 0){

        rCFD_UDF._user_set_Tracer_Dict   = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Norm_Dict") == 0){

        rCFD_UDF._user_set_Norm_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Rec_Dict") == 0){

        rCFD_UDF._user_set_Rec_Dict      = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Data_Dict") == 0){

        rCFD_UDF._user_set_Data_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Balance_Dict") == 0){

        rCFD_UDF._user_set_Balance_Dict  = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Topo_Dict") == 0){

        rCFD_UDF._user_set_Topo_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Cell_Dict") == 0){

        rCFD_UDF._user_set_Cell_Dict     = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_set_Face_Dict") == 0){

        rCFD_UDF._user_set_Face_Dict     = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_pre_proc") == 0){

        rCFD_UDF._user_pre_proc          = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_init_cells") == 0){

        rCFD_UDF._user_init_cells        = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_faces") == 0){

        rCFD_UDF._user_init_faces        = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_cell_hosts") == 0){

        rCFD_UDF._user_init_cell_hosts   = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_Data") == 0){

        rCFD_UDF._user_init_Data         = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_set_layer") == 0){

        rCFD_UDF._user_set_layer         = (short(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_access_data_before_phase_loop") == 0){

        rCFD_UDF._user_access_data_before_phase_loop = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_access_data_before_shift") == 0){

        rCFD_UDF._user_access_data_before_shift = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_access_data_after_swap") == 0){

        rCFD_UDF._user_access_data_after_swap    = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_post") == 0){

        rCFD_UDF._user_post              = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Norm") == 0){

        rCFD_UDF._user_set_Norm          = (void(*)(void*))callback;
    }
    else{

        return -1;
    }

    return 0;
}

