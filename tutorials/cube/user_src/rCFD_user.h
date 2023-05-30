#ifndef RCFD_USER
#define RCFD_USER

#include "udf.h"
#include "rCFD_library.h"

/* (C)  2021-22
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/


    /* user Names */
    /*************************************************************************************/

#if 1
        /* names of phases */
        enum{
            air,
            number_of_phase_names
        };

        /* names of phase user vars - phase_0 */
        enum{
            number_of_phase0_user_vars_names
        };

        /* names of data - phase_0 */
        enum{
            c_drift_0p0,
            c_drift_0p001,
            c_drift_0p002,
            number_of_phase0_data_names
        };

#endif

    /* user set Dicts */
    /*************************************************************************************/

#if 1

    void user_set_Solver_Dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_number_of_cells_per_time_step", 30);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.005);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 25);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 10);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_layers", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "data_drifting_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "control_conc_sum_on", 0);
    }

    void user_set_Phase_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, air, -1, "number_of_data", 3);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, air, -1, "time_step", rcfd_get_global_timestep(handle));

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, air, -1, "density", 1.25);
#endif
    }

    void user_set_Cell_Dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_cell_dict(handle, i_layer);
#endif
    }

    void user_set_Face_Dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_face_dict(handle, i_layer);
#endif
    }

    void user_set_Data_Dict(void *handle)
    {
#if RP_NODE
        double drift_velocity[3];

        rcfd_set_dict_property_s(handle, "Data_Dict", -1, air, c_drift_0p0, "type", "concentration_data");


        drift_velocity[0] = 0.0;
        drift_velocity[1] = 0.0;
        drift_velocity[2] = -0.015;

        rcfd_set_dict_property_s   (handle, "Data_Dict", -1, air, c_drift_0p001, "type", "concentration_data");

        rcfd_set_dict_property_i   (handle, "Data_Dict", -1, air, c_drift_0p001, "drifting_data", 1);

        rcfd_set_dict_property_r_3d(handle, "Data_Dict", -1, air, c_drift_0p001, "drift_velocity", drift_velocity);


        drift_velocity[0] = 0.0;
        drift_velocity[1] = 0.0;
        drift_velocity[2] = -0.03;

        rcfd_set_dict_property_s   (handle, "Data_Dict", -1, air, c_drift_0p002, "type", "concentration_data");

        rcfd_set_dict_property_i   (handle, "Data_Dict", -1, air, c_drift_0p002, "drifting_data", 1);

        rcfd_set_dict_property_r_3d(handle, "Data_Dict", -1, air, c_drift_0p002, "drift_velocity", drift_velocity);
#endif
    }

    void user_set_Balance_Dict(void *handle)
    {
#if RP_NODE
       int i_phase, i_data;

        int phase_count, phase_data_count;

        phase_count = rcfd_get_phase_count(handle);

        for(i_phase = 0; i_phase < phase_count; ++i_phase){

            phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

            for(i_data = 0; i_data < phase_data_count; ++i_data){

                rcfd_set_dict_property_i(handle, "Balance_Dict", -1, i_phase, i_data, "write_balance_to_file", 1);

                rcfd_set_dict_property_i(handle, "Balance_Dict", -1, i_phase, i_data, "write_balance_to_file_interval", 1);
            }
        }
#endif
    }

#endif

    /* user init */
    /*************************************************************************************/

#if 1
    void user_pre_proc(void *handle)
    {
#if RP_NODE
        Domain  *d=Get_Domain(1);
        Thread  *t;

        int i_phase, i_fluent_cell, i_cell, i_thread, i_UDMI, i_layer;

        int phase_count = rcfd_get_phase_count(handle);

        i_layer = 0;

        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

            i_UDMI = 0;     /* start index */

            for(i_phase = 0; i_phase < phase_count; ++i_phase){

                double *crossing_time = rcfd_get_cell_crossing_time(handle, i_layer, i_phase);
                double *ave_velocity  = rcfd_get_cell_ave_velocity (handle, i_layer, i_phase);

                C_UDMI(i_fluent_cell, t, i_UDMI) = crossing_time[i_cell];

                C_UDMI(i_fluent_cell, t, (i_UDMI+1)) = ave_velocity[i_cell];

                i_UDMI += 2;
            }

        }end_c_loop_int(i_fluent_cell, t)}}
#endif
    }

    void user_init_Data(void *handle, const short i_layer)
    {
#if RP_NODE
        int     i_phase, i_cell, i_data;

        int     cell_count  = rcfd_get_cell_count(handle, i_layer);

        int     phase_count = rcfd_get_phase_count(handle);

        for(i_phase = 0; i_phase < phase_count; ++i_phase){

            int     phase_data_count= rcfd_get_phase_data_count(handle, i_phase);

            double  **cell_data     = rcfd_get_cell_data(handle, i_layer, i_phase);

            for(i_cell = 0; i_cell < cell_count; ++i_cell){

                for(i_data = 0; i_data < phase_data_count; i_data++){

                    cell_data[i_cell][i_data] = 0.0;
                }
            }
        }

        Message0("\n\n...user_init_Data\n");
#endif
    }

#endif

    /* user accesses Data */
    /*************************************************************************************/

#if 1

    short user_set_layer(void *handle, const short i_layer)
    {
        return 1;
    }

    void user_access_data_before_shift(void *handle, const short i_phase)
    {
#if RP_NODE
        int     i_cell, i_data, i_dim;

        double  x[3];

        double  radius_in_sq, tracer_gas_flowrate, V_in, V_in_global;

        int     i_layer = rcfd_get_current_layer(handle);

        int     int_cell_count  = rcfd_get_int_cell_count(handle, i_layer);
        int     phase_data_count= rcfd_get_phase_data_count(handle, i_phase);

        double  timestep_width  = rcfd_get_timestep(handle, i_layer);
        double  density         = rcfd_get_phase_density(handle, i_phase);

        double  *cell_volume    = rcfd_get_cell_volume  (handle, i_layer);
        double  **cell_center   = rcfd_get_cell_center  (handle, i_layer);
        double  **cell_data     = rcfd_get_cell_data    (handle, i_layer, i_phase);

        V_in = 0.0;

        tracer_gas_flowrate = 1.0e-6;   /* (kg/s) */

        /* inflow bc volume */
        for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

            for(i_dim = 0; i_dim < 3; ++i_dim){

                x[i_dim] = cell_center[i_cell][i_dim];
            }

            radius_in_sq = x[0]*x[0] + x[1]*x[1];

            if((radius_in_sq <= 0.01*0.01) && (x[2] < 0.075)){

                V_in += cell_volume[i_cell];
            }
        }

        V_in_global = PRF_GRSUM1(V_in);

        for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

            /* coord's */
            for(i_dim = 0; i_dim < 3; ++i_dim){

                x[i_dim] = cell_center[i_cell][i_dim];
            }

            /* inflow bc */
            {
                radius_in_sq = x[0]*x[0] + x[1]*x[1];

                if((radius_in_sq <= 0.01*0.01) && (x[2] < 0.075)){

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        cell_data[i_cell][i_data] = (cell_data[i_cell][i_data] * cell_volume[i_cell] * density +

                            cell_volume[i_cell]/V_in_global * tracer_gas_flowrate * timestep_width) /

                            (cell_volume[i_cell] * density);  /* (.) */

                        rcfd_modify_balance_mass_source_one(handle, i_phase, i_data, cell_volume[i_cell]/V_in_global * tracer_gas_flowrate * timestep_width); /* (kg) */
                    }
                }
            }

            /* outflow bc */
            {
                if(x[0] > 0.6){

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        rcfd_modify_balance_mass_source_one(handle, i_phase, i_data, -cell_data[i_cell][i_data] * cell_volume[i_cell] * density); /* (kg) */

                        cell_data[i_cell][i_data] = 0.0;  /* (kg) */
                    }
                }
            }
        }
#endif
    }

    void user_post(void *handle)
    {
#if RP_NODE
        Domain  *d=Get_Domain(1);
        Thread  *t;

        int i_layer, i_phase, i_fluent_cell, i_cell, i_thread, i_data, i_UDMI;

        int phase_count = rcfd_get_phase_count(handle);

        int current_layer = rcfd_get_current_layer(handle);

        i_layer = 0;

        if(current_layer > 0){

            rcfd_map_layer(handle, current_layer, i_layer);
        }

        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

            i_UDMI = 0;     /* start index */

            for(i_phase = 0; i_phase < phase_count; ++i_phase){

                double **cell_data = rcfd_get_cell_data(handle, i_layer, i_phase);

                int phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

                for(i_data = 0; i_data < phase_data_count; ++i_data){

                    C_UDMI(i_fluent_cell, t, i_UDMI) = cell_data[i_cell][i_data];

                    i_UDMI++;
                }
            }

        }end_c_loop_int(i_fluent_cell, t)}}
#endif
    }
#endif

    /* register user functions */
    /*************************************************************************************/

    void user_register_functions(void *handle)
    {
        REGISTER_RCFD_UDF( user_set_Solver_Dict );
        REGISTER_RCFD_UDF( user_set_Phase_Dict );
        REGISTER_RCFD_UDF( user_set_Cell_Dict );
        REGISTER_RCFD_UDF( user_set_Face_Dict );
        REGISTER_RCFD_UDF( user_set_Data_Dict );
        REGISTER_RCFD_UDF( user_set_Balance_Dict );
        REGISTER_RCFD_UDF( user_pre_proc );
        REGISTER_RCFD_UDF( user_init_Data );
        REGISTER_RCFD_UDF( user_set_layer );
        REGISTER_RCFD_UDF( user_access_data_before_shift );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
