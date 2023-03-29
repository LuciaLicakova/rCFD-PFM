#ifndef RCFD_USER
#define RCFD_USER

#include "udf.h"
#include "rCFD_library.h"

/* (C)  2021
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
            gas,
            solid,
            number_of_phase_names
        };

        /* names of data - phase_0 */
        enum{
            c_gas_A,
            c_gas_B,
            number_of_phase0_data_names
        };

        /* names of data - phase_1 */
        enum{
            c_drift_0,
            c_drift_z_pos,
            c_drift_z_neg,
            number_of_phase1_data_names
        };

#endif

    /* user set Dicts */
    /*************************************************************************************/

#if 1

    void user_set_Solver_Dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_phases", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_layers", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_number_of_cells_per_time_step", 30);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.005);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 10);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 50);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "data_drifting_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 0);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "recurrence_process_on", 1);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "face_swap_max_per_loop", (1./8.));

    }

    void user_set_Phase_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, gas, -1, "number_of_data", 2);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, gas, -1, "time_step", rcfd_get_global_timestep(handle));

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, gas, -1, "density", 1.0);


        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, solid, -1, "number_of_data", 3);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, solid, -1, "time_step", rcfd_get_global_timestep(handle));

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, solid, -1, "density", 1000.0);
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

        rcfd_set_dict_property_s(handle, "Data_Dict", -1, gas, c_gas_A, "type", "concentration_data");

        rcfd_set_dict_property_s(handle, "Data_Dict", -1, gas, c_gas_B, "type", "concentration_data");


        rcfd_set_dict_property_s(handle, "Data_Dict", -1, solid, c_drift_0, "type", "concentration_data");


        drift_velocity[0] = 0.0;
        drift_velocity[1] = 0.0;
        drift_velocity[2] = 0.01;

        rcfd_set_dict_property_s   (handle, "Data_Dict", -1, solid, c_drift_z_pos, "type", "concentration_data");

        rcfd_set_dict_property_i   (handle, "Data_Dict", -1, solid, c_drift_z_pos, "drifting_data", 1);

        rcfd_set_dict_property_r_3d(handle, "Data_Dict", -1, solid, c_drift_z_pos, "drift_velocity", drift_velocity);


        drift_velocity[0] = 0.0;
        drift_velocity[1] = 0.0;
        drift_velocity[2] = -0.01;

        rcfd_set_dict_property_s   (handle, "Data_Dict", -1, solid, c_drift_z_neg, "type", "concentration_data");

        rcfd_set_dict_property_i   (handle, "Data_Dict", -1, solid, c_drift_z_neg, "drifting_data", 1);

        rcfd_set_dict_property_r_3d(handle, "Data_Dict", -1, solid, c_drift_z_neg, "drift_velocity", drift_velocity);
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
        int     i_phase, i_cell, i_data, i_dim;

        double  x[3];

        int     cell_count      = rcfd_get_cell_count(handle, i_layer);
        int     phase_count     = rcfd_get_phase_count(handle);

        double  **cell_center   = rcfd_get_cell_center(handle, i_layer);
        double  **gas_data      = rcfd_get_cell_data(handle, i_layer, gas);
        double  **solid_data    = rcfd_get_cell_data(handle, i_layer, solid);

        for(i_phase = 0; i_phase < phase_count; ++i_phase){

            int phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

            for(i_cell = 0; i_cell < cell_count; ++i_cell){

                for(i_dim = 0; i_dim < 3; ++i_dim){

                    x[i_dim] = cell_center[i_cell][i_dim];
                }

                for(i_data = 0; i_data < phase_data_count; i_data++){

                    if(i_phase == solid){

                        solid_data[i_cell][i_data] = 1./3.;
                    }

                    if(i_phase == gas){

                        if(x[1] < -0.074){

                            gas_data[i_cell][c_gas_A] = 1.0;
                            gas_data[i_cell][c_gas_B] = 0.0;
                        }
                        else{

                            gas_data[i_cell][c_gas_A] = 0.0;
                            gas_data[i_cell][c_gas_B] = 1.0;
                        }
                    }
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

    void user_access_data_before_shift(void *handle, const short i_phase)
    {
#if RP_NODE

        if(i_phase == gas){

            int     i_cell, i_frame;

            double  *mean_value;

            double  volume_in, volume_in_global, volume_in2, volume_in2_global, volume_out, volume_out_global;

            double  primary_inflow, secondary_inflow;

            int     i_layer = rcfd_get_current_layer(handle);

            int     cell_count      = rcfd_get_cell_count      (handle, i_layer);
            int     phase_data_count= rcfd_get_phase_data_count(handle, i_phase);

            double  timestep_width  = rcfd_get_timestep(handle, i_layer);

            int     *global_frame   = rcfd_get_rec_global_frame (handle);
            short   *island_id      = rcfd_get_cell_island_id   (handle, i_layer); // [i_cell]

            double  **cell_center   = rcfd_get_cell_center  (handle, i_layer);
            double  **gas_data      = rcfd_get_cell_data    (handle, i_layer, i_phase);
            double  *cell_volume    = rcfd_get_cell_volume  (handle, i_layer); // [i_cell]
            double  **cell_vof_iframe = NULL;


            mean_value = (double*)malloc(sizeof(double) * phase_data_count);

            mean_value[c_gas_A] = 0.0; mean_value[c_gas_B] = 0.0;

            volume_in = 0.0; volume_in2 = 0.0; volume_out = 0.0;

            primary_inflow = 3.28e-3;       /* (kg/s) */

            secondary_inflow = 7.14e-5;

            for(i_cell = 0; i_cell < cell_count; ++i_cell){

                i_frame = global_frame[island_id[i_cell]];

                cell_vof_iframe = rcfd_get_cell_vof(handle, i_layer, i_frame);

                if(cell_center[i_cell][2] < 0.02){

                    gas_data[i_cell][c_gas_A] = 0.0;

                    gas_data[i_cell][c_gas_B] = 1.0;

                    volume_in += cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];
                }

                if(cell_center[i_cell][1] < -0.075){

                    gas_data[i_cell][c_gas_A] = 1.0;

                    gas_data[i_cell][c_gas_B] = 0.0;

                    volume_in2 += cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];
                }

                if(cell_center[i_cell][2] > 0.4){

                    mean_value[c_gas_A] += gas_data[i_cell][c_gas_A] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];

                    mean_value[c_gas_B] += gas_data[i_cell][c_gas_B] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];

                    volume_out += cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];
                }
            }

            volume_in_global =  PRF_GRSUM1(volume_in);
            volume_in2_global = PRF_GRSUM1(volume_in2);
            volume_out_global = PRF_GRSUM1(volume_out);

            if(volume_in > 0.0){

                rcfd_modify_balance_mass_source_one(handle, gas, c_gas_B, primary_inflow * timestep_width * volume_in / volume_in_global);
            }

            if(volume_in2 > 0.0){

                rcfd_modify_balance_mass_source_one(handle, gas, c_gas_A, secondary_inflow * timestep_width * volume_in2 / volume_in2_global);
            }

            if(volume_out > 0.0){

                mean_value[c_gas_A] /= volume_out;
                mean_value[c_gas_B] /= volume_out;

                rcfd_modify_balance_mass_source_one(handle, gas, c_gas_A, -mean_value[c_gas_A] * (primary_inflow + secondary_inflow) * timestep_width * volume_out / volume_out_global);
                rcfd_modify_balance_mass_source_one(handle, gas, c_gas_B, -mean_value[c_gas_B] * (primary_inflow + secondary_inflow) * timestep_width * volume_out / volume_out_global);
            }

            free(mean_value);
        }

#if 0
        if(Solver_Dict.verbose){

            Message0("\n\nUser before Shift: i_phase %d, i_layer %d", i_phase, Solver.current_layer);
        }
#endif
#endif
    }

    void user_post(void *handle)
    {
#if RP_NODE
        Domain  *d=Get_Domain(1);
        Thread  *t;

        int i_layer = 0, i_phase, i_fluent_cell, i_cell, i_thread, i_data, i_UDMI, i_frame;

        int     phase_data_count;

        int     *global_frame   = rcfd_get_rec_global_frame (handle);
        short   *island_id      = rcfd_get_cell_island_id   (handle, i_layer);
        double  **solid_data    = rcfd_get_cell_data        (handle, i_layer, solid);
        double  **gas_data      = rcfd_get_cell_data        (handle, i_layer, gas);
        double  **cell_vof_iframe = NULL;

        int current_layer = rcfd_get_current_layer(handle);

        if(current_layer > 0){

            rcfd_map_layer(handle, current_layer, i_layer);
        }


        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

            i_UDMI = 0;     /* start index */

            i_frame = global_frame[island_id[i_cell]];

            cell_vof_iframe = rcfd_get_cell_vof(handle, i_layer, i_frame);

            C_UDMI(i_fluent_cell, t, i_UDMI) = cell_vof_iframe[i_cell][i_phase];

            i_UDMI++;

            i_phase = gas;

            phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

            for(i_data = 0; i_data < phase_data_count; ++i_data){

                i_frame = global_frame[island_id[i_cell]];

                C_UDMI(i_fluent_cell, t, i_UDMI) = gas_data[i_cell][i_data];

                i_UDMI++;
            }

            i_phase = solid;

            phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

            for(i_data = 0; i_data < phase_data_count; ++i_data){

                i_frame = global_frame[island_id[i_cell]];

                cell_vof_iframe = rcfd_get_cell_vof(handle, i_layer, i_frame);

                C_UDMI(i_fluent_cell, t, i_UDMI) = solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase];

                i_UDMI++;
            }

        }end_c_loop_int(i_fluent_cell, t)}}

        /* eval segregation */
        if(i_phase == solid){

            int     i_layer = 0;

            int     cell_count  = rcfd_get_cell_count(handle, i_layer);

            double  data_z_0, data_z_pos, data_z_neg;
            double  vol_z_0, vol_z_pos, vol_z_neg;

            double  *cell_volume = rcfd_get_cell_volume(handle, i_layer);
            double  **cell_center = rcfd_get_cell_center(handle, i_layer);

            data_z_0 = 0.0; data_z_pos = 0.0; data_z_neg = 0.0;
            vol_z_0 =  0.0; vol_z_pos =  0.0; vol_z_neg =  0.0;

            for(i_cell = 0; i_cell < cell_count; ++i_cell){

                i_frame = global_frame[island_id[i_cell]];

                cell_vof_iframe = rcfd_get_cell_vof(handle, i_layer, i_frame);

                i_data = c_drift_0;

                data_z_0 += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * cell_center[i_cell][2];

                vol_z_0  += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];

                i_data = c_drift_z_pos;

                data_z_pos += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * cell_center[i_cell][2];

                vol_z_pos  += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];

                i_data = c_drift_z_neg;

                data_z_neg += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * cell_center[i_cell][2];

                vol_z_neg  += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];
            }

            data_z_0 =      PRF_GRSUM1(data_z_0);
            data_z_pos =    PRF_GRSUM1(data_z_pos);
            data_z_neg =    PRF_GRSUM1(data_z_neg);

            vol_z_0 =       PRF_GRSUM1(vol_z_0);
            vol_z_pos =     PRF_GRSUM1(vol_z_pos);
            vol_z_neg =     PRF_GRSUM1(vol_z_neg);

            if(vol_z_0 > 0.0){

                data_z_0 /=     vol_z_0;

                Message0("\n\nPost: i_phase %d data_z_0 %e ", i_phase, data_z_0);
            }

            if(vol_z_pos > 0.0){

                data_z_pos /=   vol_z_pos;

                Message0("data_z_pos %e ", data_z_pos);
            }

            if(vol_z_neg > 0.0){

                data_z_neg /=   vol_z_neg;

                Message0("data_z_neg %e ", data_z_neg);
            }
        }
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
        REGISTER_RCFD_UDF( user_access_data_before_shift );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
