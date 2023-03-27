/* (C)  2021-23
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

#include "rCFD.h"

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
 * @brief create an instance of rCFD and return a pointer to it
 *        pass in command-line args and MPI communicator to run on
 *
 * @param argc  number of command-line arguments
 * @param argv  list of command-line arguments
 * @param comm  MPI communicator
 * @param ptr   pointer to a void pointer variable which serves as a handle
 */
void rcfd_open(int argc, char **argv, MPI_Comm comm, void **ptr)
{
    rCFD_type *rcfd = init_rcfd();

    if(ptr) *ptr = (void*)rcfd;

    user_register_default_functions(rcfd);

    parallel_init(rcfd, comm);
}

/**
 * @brief create an instance of rCFD and return pointer to it
 *        caller doesn't know MPI communicator, so use MPI_COMM_WORLD
 *        intialize MPI if needed
 *
 * @param argc  number of command-line arguments
 * @param argv  list of command-line arguments
 * @param ptr   pointer to a void pointer variable which serves as a handle
 */
void rcfd_open_no_mpi(int argc, char **argv, void **ptr)
{
#if defined(RCFD_LIB_MPI)
    int flag = 0;

    MPI_Initialized(&flag);

    if(!flag){

        int argc = 0;
        char **argv = NULL;

        MPI_Init(&argc,&argv);
    }
#endif

    rcfd_open(argc, argv, MPI_COMM_WORLD, ptr);

#if defined(RCFD_LIB_MPI)
    if(!flag){

        rCFD_type *rcfd = (rCFD_type*)(*ptr);

        rcfd->Parallel->finalize = 1;
    }
#endif
}

/**
 * @brief initialize all data structures for specified mode
 *
 * @param handle    pointer to previously created rCFD instance
 * @param mode      preparation (0) or run (1) mode
 */
void rcfd_init(void *handle, int mode)
{
    rCFD_type *rcfd = (rCFD_type*)handle;

    if(rcfd->rCFD_UDF->_user_init_cells == NULL){

        Message0("\nERROR: Initialization requires user function 'user_init_cells'");
        return;
    }
    if(rcfd->rCFD_UDF->_user_init_faces == NULL){

        Message0("\nERROR: Initialization requires user function 'user_init_faces'");
        return;
    }
    if(rcfd->rCFD_UDF->_user_init_cell_hosts == NULL){

        Message0("\nERROR: Initialization requires user function 'user_init_cell_hosts'");
        return;
    }

    switch(mode){

    case preparation_mode:
        init_all_for_prep(rcfd);
        break;
    case run_mode:
        init_all_for_run(rcfd);
        post_init_all(rcfd);
        break;
    }
}

/**
 * @brief read rCFD database (cell-to-cell shift pattern)
 *
 * @param handle    pointer to previously created rCFD instance
 */
void rcfd_read_db(void *handle)
{
    rCFD_type *rcfd = (rCFD_type*)handle;

    rcfd->Solver->stopwatch[code_read] = clock();

    topo_read(rcfd);

    shift_read(rcfd);

    layer_read(rcfd);

    post_read(rcfd);
}

/**
 * @brief run rCFD timestep cycles
 *
 * @param handle    pointer to previously created rCFD instance
 */
void rcfd_run(void *handle)
{
    int i_run, i_phase;

    rCFD_type *rcfd = (rCFD_type*)handle;

    rcfd->Solver->stopwatch[code_run] = clock();

    loop_runs{

        /* Update state, layer and frame */
        {
            run_update_state(rcfd);

            run_update_layer(rcfd);

            run_update_frame(rcfd);

            run_update_balance(rcfd);
        }

        /* User access before phase loop */
        {
            rcfd->rCFD_UDF->_user_access_data_before_phase_loop(handle);
        }

        loop_phases{

            /* I: Initialization (weights, data_shift/swap, balance) */
            {
                run_init_loop_phases(rcfd, i_phase);
            }

            /* User access before shift */
            {

                rcfd->rCFD_UDF->_user_access_data_before_shift(handle, i_phase);
            }

            /* Cell shifts */
            {

                if(rcfd->Solver_Dict->data_convection_on){

                    rcfd->Solver->stopwatch[code_run_shift] = clock();

                    shift_data(rcfd, i_phase);

                    shift_fill(rcfd, i_phase);

                    post_run_shift(rcfd, i_phase);
                }
            }

            /* Face swaps */
            {
                rcfd->Solver->stopwatch[code_run_swap] = clock();

                if(rcfd->Solver_Dict->face_swap_diffusion_on){

                    swap_data(rcfd, i_phase);
                }

                if(rcfd->Solver_Dict->data_drifting_on && rcfd->Solver->current_layer == 0){

                    swap_drift_data(rcfd, i_phase);
                }

                if(rcfd->Solver_Dict->data_binarization_on){

                    swap_binarize_data(rcfd, i_phase);
                }

                post_run_swap(rcfd, i_phase);
            }

            /* User access after swap */
            {
                rcfd->rCFD_UDF->_user_access_data_after_swap(handle, i_phase);
            }

            /* Balance correction */
            {
                rcfd->Solver->stopwatch[code_run_balance] = clock();

                balance_update(rcfd, i_phase);

                balance_correct(rcfd, i_phase);

                balance_control_conc_sum(rcfd, i_phase);

                post_run_balance(rcfd, i_phase);
            }

        }

        /* User access after phase loop */
        {
            rcfd->rCFD_UDF->_user_post(handle);
        }

        rcfd->Solver->global_run_counter++;

        rcfd->Solver->global_time += rcfd->Solver->timestep_width[rcfd->Solver->current_layer];

    }   // loop_runs

    post_run(rcfd);
}

/**
 * @brief delete rCFD instance created by rcfd_open() or its variants
 *
 * @param handle    pointer to previously created rCFD instance
 */
void rcfd_close(void *handle)
{
    rCFD_type *rcfd = (rCFD_type*)handle;

    free_all(rcfd);

#if defined(RCFD_LIB_MPI)
    if(rcfd->Parallel->finalize){

        int flag = 0;
        MPI_Initialized(&flag);

        if(flag){

            MPI_Finalized(&flag);
            if(!flag){

                MPI_Barrier(MPI_COMM_WORLD);
                MPI_Finalize();
            }
        }
    }
#endif

    parallel_free_all(rcfd);

    post_free(rcfd);

    free_rcfd(rcfd);
}

/**
 * @brief register user defined functions
 *
 * @param handle    pointer to previously created rCFD instance
 * @param udf       name of user defined function to register to
 * @param callback  user function to be registered
 * @retval -1 Error (invalid udf string)
 * @retval 0 OK
 */
int  rcfd_register_user_function(void *handle, const char *udf, void (*callback)(void))
{
    rCFD_type *rcfd = (rCFD_type*)handle;

    if(strcmp(udf, "user_set_Solver_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Solver_Dict   = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_File_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_File_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Phase_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Phase_Dict    = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Tracer_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Tracer_Dict   = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Norm_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Norm_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Rec_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Rec_Dict      = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Data_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Data_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Balance_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Balance_Dict  = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Topo_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Topo_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Cell_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Cell_Dict     = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_set_Face_Dict") == 0){

        rcfd->rCFD_UDF->_user_set_Face_Dict     = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_pre_proc") == 0){

        rcfd->rCFD_UDF->_user_pre_proc          = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_init_cells") == 0){

        rcfd->rCFD_UDF->_user_init_cells        = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_faces") == 0){

        rcfd->rCFD_UDF->_user_init_faces        = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_cell_hosts") == 0){

        rcfd->rCFD_UDF->_user_init_cell_hosts   = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_Data") == 0){

        rcfd->rCFD_UDF->_user_init_Data         = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_set_layer") == 0){

        rcfd->rCFD_UDF->_user_set_layer         = (short(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_access_data_before_phase_loop") == 0){

        rcfd->rCFD_UDF->_user_access_data_before_phase_loop = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_access_data_before_shift") == 0){

        rcfd->rCFD_UDF->_user_access_data_before_shift  = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_access_data_after_swap") == 0){

        rcfd->rCFD_UDF->_user_access_data_after_swap    = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_post") == 0){

        rcfd->rCFD_UDF->_user_post              = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Norm") == 0){

        rcfd->rCFD_UDF->_user_set_Norm          = (void(*)(void*))callback;
    }
    else{

        return -1;
    }

    return 0;
}


/**
 * @brief set integer dict property
 *
 * @param handle    pointer to previously created rCFD instance
 * @param dict      name of the dictonary holding the property
 * @param i_layer   specifies the layer if the property is per-layer
 * @param i_phase   specifies the phase if the property is per-phase
 * @param i_data    specifies the data index if the property is per-data
 * @param property  name of the property to be set
 * @param value     integer value to assign to the property
 * @retval -1 Error
 * @retval 0 OK
 */
int rcfd_set_dict_property_i(void *handle, const char *dict, int i_layer, int i_phase, int i_data, const char *property, int value)
{
    if(handle){

        if(strcmp(dict, "File_Dict") == 0){

            return -1;
        }
        else if(strcmp(dict, "Solver_Dict") == 0){

            return set_solver_dict_property_i(handle, property, value);
        }
        else if(strcmp(dict, "Phase_Dict") == 0){

            return set_phase_dict_property_i(handle, i_phase, property, value);
        }
        else if(strcmp(dict, "Tracer_Dict") == 0){

            return set_tracer_dict_property_i(handle, i_phase, property, value);
        }
        else if(strcmp(dict, "Norm_Dict") == 0){

            return set_norm_dict_property_i(handle, property, value);
        }
        else if(strcmp(dict, "Rec_Dict") == 0){

            return set_rec_dict_property_i(handle, property, value);
        }
        else if(strcmp(dict, "Data_Dict") == 0){

            return set_data_dict_property_i(handle, i_phase, i_data, property, value);
        }
        else if(strcmp(dict, "Balance_Dict") == 0){

            return set_balance_dict_property_i(handle, i_phase, i_data, property, value);
        }
#if 0
        else if(strcmp(dict, "Topo_Dict") == 0){

            return -1;
        }
#endif
        else if(strcmp(dict, "Cell_Dict") == 0){

            return set_cell_dict_property_i(handle, i_layer, property, value);
        }
        else if(strcmp(dict, "Face_Dict") == 0){

            return set_face_dict_property_i(handle, i_layer, property, value);
        }
    }

    return -1;
}

/**
 * @brief set floating point dict property
 *
 * @param handle    pointer to previously created rCFD instance
 * @param dict      name of the dictonary holding the property
 * @param i_layer   specifies the layer if the property is per-layer
 * @param i_phase   specifies the phase if the property is per-phase
 * @param i_data    specifies the data index if the property is per-data
 * @param property  name of the property to be set
 * @param value     floating point value to assign to the property
 * @retval -1 Error
 * @retval 0 OK
 */
int rcfd_set_dict_property_r(void *handle, const char *dict, int i_layer, int i_phase, int i_data, const char *property, double value)
{
    if(handle){

        if(strcmp(dict, "File_Dict") == 0){

            return -1;
        }
        else if(strcmp(dict, "Solver_Dict") == 0){

            return set_solver_dict_property_r(handle, property, value);
        }
        else if(strcmp(dict, "Phase_Dict") == 0){

            return set_phase_dict_property_r(handle, i_phase, i_data, property, value);
        }
        else if(strcmp(dict, "Tracer_Dict") == 0){

            return set_tracer_dict_property_r(handle, property, value);
        }
#if 0
        else if(strcmp(dict, "Norm_Dict") == 0){

            return -1;
        }
        else if(strcmp(dict, "Rec_Dict") == 0){

            return -1;
        }
#endif
        else if(strcmp(dict, "Data_Dict") == 0){

            return set_data_dict_property_r(handle, i_phase, i_data, property, value);
        }
        else if(strcmp(dict, "Balance_Dict") == 0){

            return set_balance_dict_property_r(handle, i_phase, i_data, property, value);
        }
#if 0
        else if(strcmp(dict, "Topo_Dict") == 0){

            return -1;
        }
        else if(strcmp(dict, "Cell_Dict") == 0){

            return -1;
        }
        else if(strcmp(dict, "Face_Dict") == 0){

            return -1;
        }
#endif
    }

    return -1;
}

/**
 * @brief set 3d vector dict property
 *
 * @param handle    pointer to previously created rCFD instance
 * @param dict      name of the dictonary holding the property
 * @param i_layer   specifies the layer if the property is per-layer
 * @param i_phase   specifies the phase if the property is per-phase
 * @param i_data    specifies the data index if the property is per-data
 * @param property  name of the property to be set
 * @param value     3d array of double values to assign to the property
 * @retval -1 Error
 * @retval 0 OK
 */
int rcfd_set_dict_property_r_3d(void *handle, const char *dict, int i_layer, int i_phase, int i_data, const char *property, double *value)
{
    if(handle){

        if(strcmp(dict, "Data_Dict") == 0){

            return set_data_dict_property_r_3d(handle, i_phase, i_data, property, value);
        }
    }

    return -1;
}

/**
 * @brief set string dict property
 *
 * @param handle    pointer to previously created rCFD instance
 * @param dict      name of the dictonary holding the property
 * @param i_layer   specifies the layer if the property is per-layer
 * @param i_phase   specifies the phase if the property is per-phase
 * @param i_data    specifies the data index if the property is per-data
 * @param property  name of the property to be set
 * @param value     string value to assign to the property
 * @retval -1 Error
 * @retval 0 OK
 */
int rcfd_set_dict_property_s(void *handle, const char *dict, int i_layer, int i_phase, int i_data, const char *property, const char *value)
{
    if(handle){

        if(strcmp(dict, "File_Dict") == 0){

            return set_file_dict_property_s(handle, property, value);
        }
#if 0
        else if(strcmp(dict, "Solver_Dict") == 0){

            return -1;
        }
        else if(strcmp(dict, "Phase_Dict") == 0){

            return -1;
        }
#endif
        else if(strcmp(dict, "Tracer_Dict") == 0){

            return set_tracer_dict_property_s(handle, property, value);
        }
#if 0
        else if(strcmp(dict, "Norm_Dict") == 0){

            return -1;// only one format option ...
        }
#endif
        else if(strcmp(dict, "Rec_Dict") == 0){

            return set_rec_dict_property_s(handle, property, value);
        }
        else if(strcmp(dict, "Data_Dict") == 0){

            return set_data_dict_property_s(handle, i_phase, i_data, property, value);
        }
        else if(strcmp(dict, "Balance_Dict") == 0){

            return set_balance_dict_property_s(handle, i_phase, i_data, property, value);
        }
#if 0
        else if(strcmp(dict, "Topo_Dict") == 0){

            return -1;
        }
        else if(strcmp(dict, "Cell_Dict") == 0){

            return -1;
        }
        else if(strcmp(dict, "Face_Dict") == 0){

            return -1;
        }
#endif
    }

    return -1;
}


