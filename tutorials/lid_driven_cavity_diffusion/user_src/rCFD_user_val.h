#ifndef RCFD_USER
#define RCFD_USER

#include "rCFD_library.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/


    /* user names, definitions, global vars & auxiliary functions */
    /*************************************************************************************/

#if 1
        // names of phases
        enum{
            water,
            _number_of_phase_names
        };

        // names of data
        enum{
            c_val,
            _number_of_data_names
        };

#endif

    /* user dictionaries */
    /*************************************************************************************/

#if 1

    void user_set_solver_dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "report_priority", 2);  // RP_INFO

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 1.5);  // 1.0/1.5

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 15); // 10/15

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 75); // 100/75

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_fill_loops", 1); // 5

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "balance_correction_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "control_conc_sum_on", 0);  // since val fields do not sum up to one

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "local_diff_on", 1);

        rcfd_set_dict_property_s(handle, "Solver_Dict", -1, -1, -1, "local_diff_format", "field_based_format");

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_max_loops", 500);
    }

    void user_set_phase_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, water, -1, "number_of_data", 1);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, water, -1, "density", 1000.0);
#endif
    }

    void user_set_rec_dict(void *handle)
    {
        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "replay_format");
    }

    void user_set_data_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Data_Dict", -1, water, c_val, "type", "concentration_data");
#endif
    }

    void user_set_cell_dict(void *handle, const short i_layer)
    {
#if RP_NODE
#ifndef RCFD_STANDALONE
        fluent_set_cell_dict(handle, i_layer);
#endif

        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_user_vars", 20);
#endif
    }

    void user_set_face_dict(void *handle, const short i_layer)
    {
#if RP_NODE
#ifndef RCFD_STANDALONE
        fluent_set_face_dict(handle, i_layer);
#endif
#endif
    }

    void user_set_dump_dict(void *handle)
    {
#if RP_NODE
#ifdef RCFD_STANDALONE
        rcfd_set_dict_property_i(handle, "Dump_Dict", -1, -1, -1, "dump_interval", 1);

        rcfd_set_dict_property_i(handle, "Dump_Dict", -1, -1, -1, "multifile_output_on", 0);

        rcfd_set_dict_property_i(handle, "Dump_Dict", -1, water, c_val, "dump_cell_data", 1);
#endif
#endif
    }

#endif

    /* user initialization */
    /*************************************************************************************/

    void user_init_data(void *handle, const short i_layer)
    {
#if RP_NODE

        int     i_cell;

        int     cell_count;

        double  **cell_center = NULL, **cell_data = NULL;

        // access data
        {
            cell_count  = rcfd_get_cell_count(handle, i_layer);

            cell_center = rcfd_get_cell_center(handle, i_layer);

            cell_data = rcfd_get_cell_data(handle, i_layer, water);
        }

        // init data
        {
            for(i_cell = 0; i_cell < cell_count; i_cell ++){

                if(cell_center[i_cell][0] < 0.0){

                    cell_data[i_cell][c_val] = 1.0;
                }
                else{

                    cell_data[i_cell][c_val] = 0.0;
                }
            }
        }

        rcfd_report0(handle, RCFD_REPORT_INFO, "\nuser_init_data");
#endif
    }

    /* user data access */
    /*************************************************************************************/

    void user_post(void *handle)
    {
#if RP_NODE

        int     i_layer, i_cell, i_thread, i_fluent_cell, i_data, i_user;

        int     data_count, user_count;

        double  **cell_data = NULL, **cell_user = NULL;

        // assess data
        {
            i_layer = 0;

            data_count = rcfd_get_phase_data_count(handle, water);

            user_count = rcfd_get_cell_user_count(handle, i_layer);

            cell_data = rcfd_get_cell_data(handle, i_layer, water);

            cell_user = rcfd_get_cell_user(handle, i_layer);

            if((cell_data == NULL) || (cell_user == NULL)){

                rcfd_report0(handle, RCFD_REPORT_ERROR, "user_post: failed to access rcfd vars");

                return;
            }
        }

#ifndef RCFD_STANDALONE
        // nodes write user to UDMI
        {
            Domain  *d = Get_Domain(1);
            Thread  *t;

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                for(i_data = 0; i_data < data_count; i_data++){

                    C_UDMI(i_fluent_cell, t, i_data) = cell_data[i_cell][i_data];
                }

                for(i_user = 0; i_user < user_count; i_user++){

                    C_UDMI(i_fluent_cell, t, (data_count + i_user)) = cell_user[i_cell][i_user];
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }
#endif

        rcfd_report0(handle, RCFD_REPORT_INFO, "user_post finished");

#endif
    }


    /* register user functions */
    /*************************************************************************************/

    void user_register_functions(void *handle)
    {
        REGISTER_RCFD_UDF( user_set_solver_dict );
        REGISTER_RCFD_UDF( user_set_phase_dict );
        REGISTER_RCFD_UDF( user_set_rec_dict );
        REGISTER_RCFD_UDF( user_set_data_dict );

        REGISTER_RCFD_UDF( user_set_cell_dict );
        REGISTER_RCFD_UDF( user_set_face_dict );
        REGISTER_RCFD_UDF( user_set_dump_dict );

        REGISTER_RCFD_UDF( user_init_data );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
