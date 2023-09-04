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

#if RP_NODE

        static short    rCFD_monitors_initiated = 0;
#endif

        /* names of phases */
        enum{
            ph_gas,
            ph_solid,
            number_of_phase_names
        };

        /* names of data - phase_0 */
        enum{
            number_of_phase0_data_names
        };

        /* names of data - phase_1 */
        enum{
            c_drift_y_pos,  /* small particles */
            c_drift_y_neg,
            c_drift_0,
            number_of_phase1_data_names
        };

#define     diam_large  2.0e-3
#define     diam_small  1.0e-3

#define     _batch_run  0

#endif

    /* user set Dicts */
    /*************************************************************************************/

#if 1

    void user_set_solver_dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "report_priority", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_phases", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_layers", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_number_of_cells_per_time_step", 5);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 2.0 * 5.0e-3);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 49);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 48);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_fill_loops", 5);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "data_drifting_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_drift_loops", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 0);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "recurrence_process_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "control_conc_sum_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "balance_correction_on", 1);
    }

    void user_set_phase_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, ph_gas, -1, "number_of_data", 0);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, ph_gas, -1, "time_step", rcfd_get_global_timestep(handle));

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, ph_gas, -1, "density", 1.0);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, ph_gas, -1, "vof_max", 1.0);


        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, ph_solid, -1, "number_of_data", 2);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, ph_solid, -1, "time_step", rcfd_get_global_timestep(handle));

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, ph_solid, -1, "density", 1450.0);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, ph_solid, -1, "vof_max", 0.65);

        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, ph_solid, -1, "hindered_drift_on", 1);
#endif
    }

    void user_set_tracer_dict(void *handle)
    {
#if RP_NODE

        rcfd_set_dict_property_s(handle, "Tracer_Dict", -1, -1, -1, "format", "guide_by_value_format");
#endif
    }

    void user_set_rec_dict(void *handle)
    {
        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "replay_format");
    }

    void user_set_cell_dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_cell_dict(handle, i_layer);
#endif
    }

    void user_set_face_dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_face_dict(handle, i_layer);
#endif
    }

    void user_set_data_dict(void *handle)
    {
#if RP_NODE
        double drift_velocity[3];

        drift_velocity[0] = 0.0;
        drift_velocity[1] = 0.0032;
        drift_velocity[2] = 0.0;

        rcfd_set_dict_property_s   (handle, "Data_Dict", -1, ph_solid, c_drift_y_pos, "type", "concentration_data");

        rcfd_set_dict_property_i   (handle, "Data_Dict", -1, ph_solid, c_drift_y_pos, "drifting_data", 1);

        rcfd_set_dict_property_r_3d(handle, "Data_Dict", -1, ph_solid, c_drift_y_pos, "drift_velocity", drift_velocity);


        drift_velocity[0] = 0.0;
        drift_velocity[1] = -0.02;
        drift_velocity[2] = 0.0;

        rcfd_set_dict_property_s   (handle, "Data_Dict", -1, ph_solid, c_drift_y_neg, "type", "concentration_data");

        rcfd_set_dict_property_i   (handle, "Data_Dict", -1, ph_solid, c_drift_y_neg, "drifting_data", 1);

        rcfd_set_dict_property_r_3d(handle, "Data_Dict", -1, ph_solid, c_drift_y_neg, "drift_velocity", drift_velocity);


        rcfd_set_dict_property_s   (handle, "Data_Dict", -1, ph_solid, c_drift_0, "type", "concentration_data");

        rcfd_set_dict_property_i   (handle, "Data_Dict", -1, ph_solid, c_drift_0, "drifting_data", 0);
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

        int i_phase, i_cell, i_fluent_cell, i_thread, i_UDMI, i_layer;

        int phase_count = rcfd_get_phase_count(handle);

        i_layer = 0;

        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

            i_UDMI = 0;     /* start index */

            for(i_phase = 0; i_phase < phase_count; ++i_phase){

                double *crossing_time = rcfd_get_cell_crossing_time(handle, i_layer, i_phase);
                double *ave_velocity  = rcfd_get_cell_ave_velocity (handle, i_layer, i_phase);

                C_UDMI(i_fluent_cell, t, i_UDMI) = ave_velocity[i_cell];

                C_UDMI(i_fluent_cell, t, (i_UDMI+1)) = crossing_time[i_cell];

                i_UDMI += 2;
            }

        }end_c_loop_int(i_fluent_cell, t)}}
#endif
    }

    void user_init_data(void *handle, const short i_layer)
    {
#if RP_NODE
        int     i_cell;

        int     cell_count      = rcfd_get_cell_count(handle, i_layer);

        double  **solid_data    = rcfd_get_cell_data(handle, i_layer, ph_solid);

        for(i_cell = 0; i_cell < cell_count; ++i_cell){

            solid_data[i_cell][c_drift_y_pos] = 3./4.;

            solid_data[i_cell][c_drift_y_neg] = 1./4.;
        }

        Message0("\n\n...user_init_data\n");
#endif
    }

#endif

    /* user accesses Data */
    /*************************************************************************************/

#if 1

    void user_access_data_before_shift(void *handle, const short i_phase)
    {
#if RP_NODE
        rcfd_report0(handle, 0, 2, "User before Shift: i_phase %d", i_phase);
#endif
    }

    void user_post(void *handle)
    {
#if RP_NODE

#if 1   /* local vars */
        int     i_layer = 0, i_phase, i_cell, i_fluent_cell, i_thread, i_data, i_UDMI;

        double  mass_of_large_part = 0.0, y_mean_of_large_part = 0.0;

        double  mass_of_small_part = 0.0, y_mean_of_small_part = 0.0;

        double  mass_of_part = 0.0, y_mean_of_part = 0.0;

        Domain  *d=Get_Domain(1);

        Thread  *t = NULL;

        int     i_frame         = rcfd_get_rec_global_frame (handle);
        int     current_layer   = rcfd_get_current_layer    (handle);
        int     int_cell_count  = rcfd_get_int_cell_count   (handle, i_layer);
        double  solid_density   = rcfd_get_phase_density    (handle, ph_solid);

        double  *cell_volume    = rcfd_get_cell_volume      (handle, i_layer);
        double  **cell_center   = rcfd_get_cell_center      (handle, i_layer);
        double  **solid_data    = rcfd_get_cell_data        (handle, i_layer, ph_solid);
        double  **cell_vof_iframe=rcfd_get_cell_vof         (handle, i_layer, i_frame);
#endif

        if(current_layer > 0){

            rcfd_map_layer(handle, current_layer, i_layer);
        }

        /* 1. eval y_mean_large/small */
        {
            i_phase = ph_solid;

            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                i_data = c_drift_y_neg;

                mass_of_large_part += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * solid_density;

                y_mean_of_large_part += cell_center[i_cell][1] * solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * solid_density;

                i_data = c_drift_y_pos;

                mass_of_small_part += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * solid_density;

                y_mean_of_small_part += cell_center[i_cell][1] * solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * solid_density;

                mass_of_part += cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * solid_density;

                y_mean_of_part += cell_center[i_cell][1] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * solid_density;
            }

            mass_of_large_part =    PRF_GRSUM1(mass_of_large_part);

            y_mean_of_large_part =  PRF_GRSUM1(y_mean_of_large_part);

            mass_of_small_part =    PRF_GRSUM1(mass_of_small_part);

            y_mean_of_small_part =  PRF_GRSUM1(y_mean_of_small_part);

            mass_of_part =          PRF_GRSUM1(mass_of_part);

            y_mean_of_part =        PRF_GRSUM1(y_mean_of_part);

            if(mass_of_large_part > 0.0){

                y_mean_of_large_part /= mass_of_large_part;
            }

            if(mass_of_small_part > 0.0){

                y_mean_of_small_part /= mass_of_small_part;
            }

            if(mass_of_part > 0.0){

                y_mean_of_part /= mass_of_part;
            }

        }

        /* 2. node-0 writes values to monitor file */
        if(myid == 0){

            FILE    *f_out = NULL;

            if(rCFD_monitors_initiated == 0){

                f_out = fopen("./post/monitor_rCFD.out","w");

                rCFD_monitors_initiated = 1;
            }
            else{
                f_out = fopen("./post/monitor_rCFD.out","a");
            }

            if(f_out == NULL){

                Message0("\nERROR: Could not open monitor file\n");

                return;
            }

            fprintf(f_out, "%e %e %e %e\n", rcfd_get_time(handle),

                y_mean_of_part, y_mean_of_large_part, y_mean_of_small_part);

            fclose(f_out);
        }

        /* 3. nodes write to UDMI */
        {
            int number_of_large_part, number_of_small_part, phase_data_count;

            double volume_large, volume_small;

            volume_large = M_PI / 6.0 * diam_large * diam_large * diam_large;

            volume_small = M_PI / 6.0 * diam_small * diam_small * diam_small;

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_UDMI = 0;     /* start index */

                i_phase = ph_solid;

                phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

                for(i_data = 0; i_data < phase_data_count; i_data++){

                    C_UDMI(i_fluent_cell, t, i_UDMI) = solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase];

                    i_UDMI++;
                }

                i_UDMI = 3;

                C_UDMI(i_fluent_cell, t, i_UDMI) = cell_vof_iframe[i_cell][i_phase];

                i_UDMI++;

                /* Sauter mean diameter d32 */
                {
                    i_phase = ph_solid;

                    i_data = c_drift_y_neg;

                    number_of_large_part = solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] / volume_large;

                    i_data = c_drift_y_pos;

                    number_of_small_part = solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] / volume_small;

                    if((number_of_large_part * diam_large * diam_large + number_of_small_part * diam_small * diam_small) >= 1.0e-10){

                        C_UDMI(i_fluent_cell, t, i_UDMI) =

                            (number_of_large_part * diam_large * diam_large * diam_large +

                             number_of_small_part * diam_small * diam_small * diam_small) /

                            (number_of_large_part * diam_large * diam_large + number_of_small_part * diam_small * diam_small);
                    }
                    else{
                        C_UDMI(i_fluent_cell, t, i_UDMI) = 0.0;
                    }

                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }

        Message0("\n\n...rCFD_monitors\n");
#endif
    }

#endif

    /* register user functions */
    /*************************************************************************************/

    void user_register_functions(void *handle)
    {
        REGISTER_RCFD_UDF( user_set_solver_dict );
        REGISTER_RCFD_UDF( user_set_phase_dict );
        REGISTER_RCFD_UDF( user_set_tracer_dict );
        REGISTER_RCFD_UDF( user_set_rec_dict );
        REGISTER_RCFD_UDF( user_set_cell_dict );
        REGISTER_RCFD_UDF( user_set_face_dict );
        REGISTER_RCFD_UDF( user_set_data_dict );
        REGISTER_RCFD_UDF( user_pre_proc );
        REGISTER_RCFD_UDF( user_init_data );
        REGISTER_RCFD_UDF( user_access_data_before_shift );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
