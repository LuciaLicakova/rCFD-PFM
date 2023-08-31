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

        /* names of ANSYS/fluent UDMIs */
        enum{
            c_vof_small,
            c_vof_large,
            c_vof_mix,
            c_vof,
            c_d23,
            c_vof_small_ref,            /* 5    */
            c_vof_large_ref,
            c_d23_ref,
            c_vof_average,              /* 8    */
            c_vof_small_average,
            c_vof_large_average,
            c_vof_small_ref_average,
            c_vof_large_ref_average,
            number_of_UDMI_names
        };

#if RP_NODE

    static  int average_counter = 0;
#endif

    #define     diam_large  4.0e-3
    #define     diam_small  2.0e-3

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

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", (1480 / 2));

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 1);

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

        int i_face, i_diff_loop;

        int     c0, c1, c, i_frame_c0, i_frame_c1;

        double  mass_of_large_part = 0.0, y_mean_of_large_part = 0.0, mass_of_large_part_ref = 0.0, y_mean_of_large_part_ref = 0.0;

        double  mass_of_small_part = 0.0, y_mean_of_small_part = 0.0, mass_of_small_part_ref = 0.0, y_mean_of_small_part_ref = 0.0;

        double  mass_of_part = 0.0, y_mean_of_part = 0.0, mass_of_part_ref = 0.0, y_mean_of_part_ref = 0.0;

        double  number_of_large_part, number_of_small_part;

        double  volume_large, volume_small, vol_flip;

        double  *number_count_large = NULL, *number_count_small = NULL, *conc_large = NULL, *conc_small = NULL, *swap_large = NULL, *swap_small = NULL;

        Domain  *d=Get_Domain(1);

        Thread  *t = NULL, *t_mix = NULL, *t_gas = NULL;

        int     i_frame         = rcfd_get_rec_global_frame (handle);
        int     current_layer   = rcfd_get_current_layer    (handle);
        int     int_cell_count  = rcfd_get_int_cell_count   (handle, i_layer);
        int     int_face_count  = rcfd_get_int_face_count   (handle, i_layer);
        double  solid_density   = rcfd_get_phase_density    (handle, ph_solid);

        int     *face_c0        = rcfd_get_face_c0          (handle, i_layer); // [i_face]
        int     *face_c1        = rcfd_get_face_c1          (handle, i_layer); // [i_face]
        double  *cell_volume    = rcfd_get_cell_volume      (handle, i_layer);
        double  **cell_center   = rcfd_get_cell_center      (handle, i_layer);
        double  **solid_data    = rcfd_get_cell_data        (handle, i_layer, ph_solid);
        double  **cell_vof_iframe=rcfd_get_cell_vof         (handle, i_layer, i_frame);
#endif

        if(current_layer > 0){

            rcfd_map_layer(handle, current_layer, i_layer);
        }

        /* 1. allocate number_count_large/small, conc_large/small and corresponding swap vars */
        {
            number_count_small = (double*)malloc(int_cell_count * sizeof(double));
            number_count_large = (double*)malloc(int_cell_count * sizeof(double));
            conc_small = (double*)malloc(int_cell_count * sizeof(double));
            conc_large = (double*)malloc(int_cell_count * sizeof(double));
            swap_small = (double*)malloc(int_cell_count * sizeof(double));
            swap_large = (double*)malloc(int_cell_count * sizeof(double));

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){

                t_mix = t;

                t_gas = THREAD_SUB_THREAD(t, 0);

                i_thread =  Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                begin_c_loop_int(i_fluent_cell, t){

                    i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                    number_count_large[i_cell] = C_U(i_fluent_cell, t_gas);

                    number_count_small[i_cell] = C_V(i_fluent_cell, t_gas);

                    if((cell_volume[i_cell] * cell_vof_iframe[i_cell][ph_solid]) > 0.0){

                        conc_small[i_cell] = (number_count_small[i_cell] * diam_small * diam_small * diam_small * M_PI/6.0) /

                            (cell_volume[i_cell] * cell_vof_iframe[i_cell][ph_solid]);

                        conc_large[i_cell] = (number_count_large[i_cell] * diam_large * diam_large * diam_large * M_PI/6.0) /

                            (cell_volume[i_cell] * cell_vof_iframe[i_cell][ph_solid]);
                    }
                    else{

                        conc_small[i_cell] = 0.0;

                        conc_large[i_cell] = 0.0;
                    }

                    swap_large[i_cell] = 0.0;

                    swap_small[i_cell] = 0.0;

                }end_c_loop_int(i_fluent_cell, t)
            }}
        }

        /* 3. eval y_mean_large/small (rCFD data and ref data) */
        {
            /* rCFD data */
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

            /* ref data */
            {
                for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                    mass_of_large_part_ref += number_count_large[i_cell] * diam_large * diam_large * diam_large * M_PI / 6.0 * solid_density;

                    y_mean_of_large_part_ref += cell_center[i_cell][1] * number_count_large[i_cell] * diam_large * diam_large * diam_large * M_PI / 6.0 * solid_density;


                    mass_of_small_part_ref += number_count_small[i_cell] * diam_small * diam_small * diam_small * M_PI / 6.0 * solid_density;

                    y_mean_of_small_part_ref += cell_center[i_cell][1] * number_count_small[i_cell] * diam_small * diam_small * diam_small * M_PI / 6.0 * solid_density;


                    mass_of_part_ref += M_PI / 6.0 * solid_density *

                        (number_count_large[i_cell] * diam_large * diam_large * diam_large + number_count_small[i_cell] * diam_small * diam_small * diam_small);

                    y_mean_of_part_ref += cell_center[i_cell][1] *  M_PI / 6.0 * solid_density *

                        (number_count_large[i_cell] * diam_large * diam_large * diam_large + number_count_small[i_cell] * diam_small * diam_small * diam_small);
                }

                mass_of_large_part_ref =    PRF_GRSUM1(mass_of_large_part_ref);

                y_mean_of_large_part_ref =  PRF_GRSUM1(y_mean_of_large_part_ref);

                mass_of_small_part_ref =    PRF_GRSUM1(mass_of_small_part_ref);

                y_mean_of_small_part_ref =  PRF_GRSUM1(y_mean_of_small_part_ref);

                mass_of_part_ref =          PRF_GRSUM1(mass_of_part_ref);

                y_mean_of_part_ref =        PRF_GRSUM1(y_mean_of_part_ref);

                if(mass_of_large_part_ref > 0.0){

                    y_mean_of_large_part_ref /= mass_of_large_part_ref;
                }

                if(mass_of_small_part_ref > 0.0){

                    y_mean_of_small_part_ref /= mass_of_small_part_ref;
                }

                if(mass_of_part_ref > 0.0){

                    y_mean_of_part_ref /= mass_of_part_ref;
                }
            }

        }

        /* 4. node-0 writes values to monitor file */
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

            fprintf(f_out, "%e %e %e %e %e %e %e %e %e %e %e\n", rcfd_get_time(handle),

                y_mean_of_part, y_mean_of_large_part, y_mean_of_small_part,

                y_mean_of_part_ref, y_mean_of_large_part_ref, y_mean_of_small_part_ref,

                mass_of_part_ref, mass_of_large_part_ref, mass_of_small_part_ref, mass_of_part);

            fclose(f_out);
        }

        /* 5. diffuse reference particle information to ref. vof field */
        {
            i_phase = ph_solid;

            for(i_diff_loop = 0; i_diff_loop < 5; i_diff_loop++){

                /* initialize swap's */
                for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                    swap_large[i_cell] = 0;

                    swap_small[i_cell] = 0;
                }

                /* define swap masses */
                for(i_face = 0; i_face < int_face_count; ++i_face){

                    c0 = face_c0[i_face];
                    c1 = face_c1[i_face];

                    if((c0 < int_cell_count) && (c1 < int_cell_count)){

                        /* large reference particles */
                        {

                            if(conc_large[c0] > conc_large[c1]){

                                c = c0; c0 = c1; c1 = c;
                            }

                            if(conc_large[c1] > conc_large[c0]){

                                if((cell_volume[c0] * cell_vof_iframe[c0][i_phase]) < (cell_volume[c1] * cell_vof_iframe[c1][i_phase])){

                                    vol_flip = cell_volume[c0] * cell_vof_iframe[c0][i_phase];
                                }
                                else{
                                    vol_flip = cell_volume[c1] * cell_vof_iframe[c1][i_phase];
                                }

                                swap_large[c1] -= vol_flip * conc_large[c1] / 2. * (1./8.);

                                swap_large[c0] += vol_flip * conc_large[c1] / 2. * (1./8.);
                            }
                        }

                        /* small reference particles */
                        {

                            if(conc_small[c0] > conc_small[c1]){

                                c = c0; c0 = c1; c1 = c;
                            }

                            if(conc_small[c1] > conc_small[c0]){

                                if((cell_volume[c0] * cell_vof_iframe[c0][i_phase]) < (cell_volume[c1] * cell_vof_iframe[c1][i_phase])){

                                    vol_flip = cell_volume[c0] * cell_vof_iframe[c0][i_phase];
                                }
                                else{
                                    vol_flip = cell_volume[c1] * cell_vof_iframe[c1][i_phase];
                                }

                                swap_small[c1] -= vol_flip * conc_small[c1] / 2. * (1./8.);

                                swap_small[c0] += vol_flip * conc_small[c1] / 2. * (1./8.);
                            }
                        }
                    }
                }

                /* update data by swap's */
                for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                     if((cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase]) > 0.0){

                        conc_large[i_cell] += swap_large[i_cell] / (cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase]);

                        conc_small[i_cell] += swap_small[i_cell] / (cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase]);

                    }
                }
            }
        }

        /* 6. nodes write to UDMI */
        {
            volume_large = M_PI / 6.0 * diam_large * diam_large * diam_large;

            volume_small = M_PI / 6.0 * diam_small * diam_small * diam_small;

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_phase = ph_solid;

                i_data = c_drift_y_pos;  /* small particles */

                C_UDMI(i_fluent_cell, t_mix, c_vof_small) = solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase];

                i_data = c_drift_y_neg;  /* small particles */

                C_UDMI(i_fluent_cell, t_mix, c_vof_large) = solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase];

                C_UDMI(i_fluent_cell, t_mix, c_vof) = cell_vof_iframe[i_cell][i_phase];

                /* Sauter mean diameter d32 */
                if(cell_vof_iframe[i_cell][i_phase] > 0.1){

                    i_data = c_drift_y_neg;

                    number_of_large_part = solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] / volume_large;

                    i_data = c_drift_y_pos;

                    number_of_small_part = solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] / volume_small;

                    if((number_of_large_part + number_of_small_part) >= 1.0e-10){

                        C_UDMI(i_fluent_cell, t_mix, c_d23) =

                            (number_of_large_part * diam_large * diam_large * diam_large +

                             number_of_small_part * diam_small * diam_small * diam_small) /

                            (number_of_large_part * diam_large * diam_large + number_of_small_part * diam_small * diam_small);
                    }
                    else{
                        C_UDMI(i_fluent_cell, t_mix, c_d23) = 0.0;
                    }
                }
                else{

                    C_UDMI(i_fluent_cell, t_mix, c_d23) = 0.0;
                }

                if((conc_large[i_cell] + conc_small[i_cell]) > 0.0){

                    C_UDMI(i_fluent_cell, t_mix, c_vof_small_ref) = C_UDMI(i_fluent_cell, t_mix, c_vof) *

                        (conc_small[i_cell] / (conc_small[i_cell] + conc_large[i_cell]));

                    C_UDMI(i_fluent_cell, t_mix, c_vof_large_ref) = C_UDMI(i_fluent_cell, t_mix, c_vof) *

                        (conc_large[i_cell] / (conc_small[i_cell] + conc_large[i_cell]));

                    number_of_large_part = conc_large[i_cell] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] / volume_large;

                    number_of_small_part = conc_small[i_cell] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] / volume_small;

                    if(cell_vof_iframe[i_cell][i_phase] > 0.1){

                        C_UDMI(i_fluent_cell, t_mix, c_d23_ref) =

                            (number_of_large_part * diam_large * diam_large * diam_large +

                             number_of_small_part * diam_small * diam_small * diam_small) /

                            (number_of_large_part * diam_large * diam_large + number_of_small_part * diam_small * diam_small);
                    }
                    else{

                        C_UDMI(i_fluent_cell, t_mix, c_d23_ref) = 0.0;
                    }
                }
                else{

                    C_UDMI(i_fluent_cell, t_mix, c_vof_small_ref) = 0.0;

                    C_UDMI(i_fluent_cell, t_mix, c_vof_large_ref) = 0.0;

                    C_UDMI(i_fluent_cell, t_mix, c_d23_ref) = 0.0;
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }

        /* 2. average vof and conc in between 4s and 7s */
        {
            if((rcfd_get_time(handle) > 4.0) && (rcfd_get_time(handle) < 7.0)){

                i_phase = ph_solid;

                thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                    i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                    i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                    C_UDMI(i_fluent_cell, t_mix, c_vof_average) = (double)average_counter * C_UDMI(i_fluent_cell, t_mix, c_vof_average) + cell_vof_iframe[i_cell][i_phase];

                    C_UDMI(i_fluent_cell, t_mix, c_vof_small_average) = (double)average_counter * C_UDMI(i_fluent_cell, t_mix, c_vof_small_average) + C_UDMI(i_fluent_cell, t_mix, c_vof_small);

                    C_UDMI(i_fluent_cell, t_mix, c_vof_large_average) = (double)average_counter * C_UDMI(i_fluent_cell, t_mix, c_vof_large_average) + C_UDMI(i_fluent_cell, t_mix, c_vof_large);

                    C_UDMI(i_fluent_cell, t_mix, c_vof_small_ref_average) = (double)average_counter * C_UDMI(i_fluent_cell, t_mix, c_vof_small_ref_average) + C_UDMI(i_fluent_cell, t_mix, c_vof_small_ref);

                    C_UDMI(i_fluent_cell, t_mix, c_vof_large_ref_average) = (double)average_counter * C_UDMI(i_fluent_cell, t_mix, c_vof_large_ref_average) + C_UDMI(i_fluent_cell, t_mix, c_vof_large_ref);

                    for(i_UDMI = c_vof_average; i_UDMI <= c_vof_large_ref_average; i_UDMI++){

                        C_UDMI(i_fluent_cell, t_mix, i_UDMI) /= (double)(average_counter + 1);
                    }

                }end_c_loop_int(i_fluent_cell, t)}}

                average_counter++;
            }
        }

        /* 7. free local vars */
        {
            free(number_count_large);
            free(number_count_small);

            free(swap_large);
            free(swap_small);

            free(conc_large);
            free(conc_small);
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
