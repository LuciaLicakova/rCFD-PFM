#ifndef RCFD_USER
#define RCFD_USER

#include "udf.h"
#include "rCFD_library.h"

/* (C)  2023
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

    // diam definitions

    #define     _diam_1     (2.0 * 0.002)
    #define     _diam_2     (2.0 * 0.001)

    #define     _diam_23    (2.0 * 0.001142)

    #define     _k_diam     0.5     // also tested 3.0, 5.0

    #define     _m_diam_1   0.25
    #define     _m_diam_2   0.75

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
        c_r1,   // r1 = 0.002 (y-neg drift)
        c_r2,   // r2 = 0.001 (y-pos drift)

        number_of_phase1_data_names
    };

    /* names of ANSYS/fluent UDMIs */
    enum{
        c_vf_small,
        c_vf_large,
        c_vof_mix,
        c_vof,
        c_d23,
        c_vf_small_ref,            /* 5    */
        c_vf_large_ref,
        c_d23_ref,
        c_vof_average,              /* 8    */
        c_vf_small_average,
        c_vf_large_average,
        c_vf_small_average_ref,
        c_vf_large_average_ref,
        number_of_UDMI_names
    };

    #define     _number_of_bins     25

    #define     _y_min      0.00
    #define     _y_max      0.25

#if RP_NODE

    static  int average_counter = 0;
#endif

    #define     _batch_run  0

#endif

    /* user set Dicts */
    /*************************************************************************************/

#if 1
    void user_set_file_dict(void *handle)
    {
        rcfd_set_dict_property_s(handle, "File_Dict", -1, -1, -1, "Jump_filename", "./data/rec/jump");
    }

    void user_set_solver_dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "report_priority", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_phases", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_layers", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_number_of_cells_per_time_step", 5);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 2.0 * 5.0e-3);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", (300 / 2));

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_fill_loops", 5);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "data_drifting_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_drift_loops", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 0);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "vof_cutoff_limit", 1.0e-6);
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

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, ph_solid, -1, "d32_diam", _diam_23);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, ph_solid, -1, "vof_max", 0.65);

        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, ph_solid, -1, "hindered_drift_on", 1);

        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, ph_solid, -1, "drift_control_conc_sum_on", 1);

        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, ph_solid, -1, "local_drift_on", 1);
#endif
    }

    void user_set_rec_dict(void *handle)
    {
        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "quarter_jumps_format");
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
        double drift_velocity[3] = {0};

        rcfd_set_dict_property_s(handle, "Data_Dict", -1, ph_solid, c_r1, "type", "concentration_data");

        rcfd_set_dict_property_r(handle, "Data_Dict", -1, ph_solid, c_r1, "d1_diam", _diam_1);

        rcfd_set_dict_property_i(handle, "Data_Dict", -1, ph_solid, c_r1, "drifting_data", 1);

        drift_velocity[1] = - _k_diam * (_diam_1 - _diam_23);
        rcfd_set_dict_property_r_3d(handle, "Data_Dict", -1, ph_solid, c_r1, "drift_velocity", drift_velocity);


        rcfd_set_dict_property_s(handle, "Data_Dict", -1, ph_solid, c_r2, "type", "concentration_data");

        rcfd_set_dict_property_r(handle, "Data_Dict", -1, ph_solid, c_r2, "d1_diam", _diam_2);

        rcfd_set_dict_property_i(handle, "Data_Dict", -1, ph_solid, c_r2, "drifting_data", 1);

        drift_velocity[1] = - _k_diam * (_diam_2 - _diam_23);
        rcfd_set_dict_property_r_3d(handle, "Data_Dict", -1, ph_solid, c_r2, "drift_velocity", drift_velocity);
#endif
    }

#endif

    /* user init */
    /*************************************************************************************/

#if 1

    void user_init_data(void *handle, const short i_layer)
    {
#if RP_NODE
        int     i_cell;

        int     cell_count      = rcfd_get_cell_count(handle, i_layer);

        double  **solid_data    = rcfd_get_cell_data(handle, i_layer, ph_solid);

        for(i_cell = 0; i_cell < cell_count; ++i_cell){

            solid_data[i_cell][c_r1] = _m_diam_1;

            solid_data[i_cell][c_r2] = _m_diam_2;
        }

        Message0("\n\n...user_init_data\n");
#endif
    }

#endif

    /* user accesses Data */
    /*************************************************************************************/

#if 1

    void user_post(void *handle)
    {
#if RP_NODE

#if 1   /* local vars */
        int     i_layer = 0, i_phase, i_cell, i_data, i_bin;

        double  vol_small, vol_large, vf_all_ref;

        double  mass_of_large_part = 0.0, y_mean_of_large_part = 0.0, mass_of_large_part_ref = 0.0, y_mean_of_large_part_ref = 0.0;

        double  mass_of_small_part = 0.0, y_mean_of_small_part = 0.0, mass_of_small_part_ref = 0.0, y_mean_of_small_part_ref = 0.0;

        double  mass_of_part = 0.0, y_mean_of_part = 0.0, mass_of_part_ref = 0.0, y_mean_of_part_ref = 0.0;

        double  *number_count_large_ref = NULL, *number_count_small_ref = NULL, *vf_large_ref = NULL, *vf_small_ref = NULL;

        double  bin_width, bin_y_coord;

        double  *bin_CFD_large = NULL, *bin_CFD_small = NULL, *bin_rCFD_vof = NULL, *bin_rCFD_large = NULL, *bin_rCFD_small = NULL;

        Domain  *d=Get_Domain(1);

        Thread  *t = NULL, *t_mix = NULL, *t_gas = NULL;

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

        // 1. eval. rCFD volume fractions
        {
            number_count_small_ref = (double*)malloc(int_cell_count * sizeof(double));
            number_count_large_ref = (double*)malloc(int_cell_count * sizeof(double));

            vf_small_ref = (double*)malloc(int_cell_count * sizeof(double));
            vf_large_ref = (double*)malloc(int_cell_count * sizeof(double));

            // get particle counts from ip files, set t_mix, t_gas
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){

                t_mix = t;

                t_gas = THREAD_SUB_THREAD(t, 0);

                begin_c_loop_int(i_cell, t){

                    number_count_large_ref[i_cell] = C_U(i_cell, t_gas);    // ... from ip file

                    number_count_small_ref[i_cell] = C_V(i_cell, t_gas);

                }end_c_loop_int(i_cell, t)
            }}

            // set volume fraction of small/large particles (reference)
            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                i_phase = ph_solid;

                vol_large = number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 * M_PI / 6.0;

                vol_small = number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2 * M_PI / 6.0;

                if((vol_small + vol_large) < (cell_volume[i_cell] * 0.65)){

                    vf_all_ref = (vol_small + vol_large) / cell_volume[i_cell];
                }
                else{

                    vf_all_ref = 0.65;
                }

                if((vol_small + vol_large) > 0.0){

                    vf_small_ref[i_cell] = vol_small / (vol_small + vol_large) * vf_all_ref;

                    vf_large_ref[i_cell] = vol_large / (vol_small + vol_large) * vf_all_ref;
                }
                else{

                    vf_small_ref[i_cell] = 0.0;

                    vf_large_ref[i_cell] = 0.0;
                }
            }

            // write ref volume fractions to UDMI
            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                C_UDMI(i_cell, t_mix, c_vf_small_ref) = vf_small_ref[i_cell];

                C_UDMI(i_cell, t_mix, c_vf_large_ref) = vf_large_ref[i_cell];
            }

            // write rCFD volume fractions to UDMI
            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                i_phase = ph_solid;

                C_UDMI(i_cell, t_mix, c_vof) = cell_vof_iframe[i_cell][i_phase];

                i_data = c_r2;

                C_UDMI(i_cell, t_mix, c_vf_small) = solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase];

                i_data = c_r1;

                C_UDMI(i_cell, t_mix, c_vf_large) = solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase];
            }

        }

        /* 2. eval y_mean_large/small (rCFD data) */
        {
            /* rCFD data */
            {
                i_phase = ph_solid;

                for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                    i_data = c_r1;

                    mass_of_large_part += solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * solid_density;

                    y_mean_of_large_part += cell_center[i_cell][1] * solid_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase] * solid_density;

                    i_data = c_r2;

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

                    mass_of_large_part_ref += number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 * M_PI / 6.0 * solid_density;

                    y_mean_of_large_part_ref += cell_center[i_cell][1] * number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 * M_PI / 6.0 * solid_density;


                    mass_of_small_part_ref += number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2 * M_PI / 6.0 * solid_density;

                    y_mean_of_small_part_ref += cell_center[i_cell][1] * number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2 * M_PI / 6.0 * solid_density;


                    mass_of_part_ref += M_PI / 6.0 * solid_density *

                        (number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 + number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2);

                    y_mean_of_part_ref += cell_center[i_cell][1] *  M_PI / 6.0 * solid_density *

                        (number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 + number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2);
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

        /* 3. node-0 writes y-mean values to monitor file */
        if(myid == 0){

            FILE    *f_out = NULL;

            if(rCFD_monitors_initiated == 0){

                f_out = fopen("./monitor_rCFD.out","w");

                rCFD_monitors_initiated = 1;
            }
            else{
                f_out = fopen("./monitor_rCFD.out","a");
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

        /* 4. average in between 4s and 5s (based on UDMI values) */
        {
            if((rcfd_get_time(handle) > 4.0) && (rcfd_get_time(handle) < 5.0)){

                for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                    // rCFD

                    C_UDMI(i_cell, t_mix, c_vof_average) = (double)average_counter * C_UDMI(i_cell, t_mix, c_vof_average) +

                        C_UDMI(i_cell, t_mix, c_vof);

                    C_UDMI(i_cell, t_mix, c_vof_average) /= (double)(average_counter + 1);

                    C_UDMI(i_cell, t_mix, c_vf_small_average) = (double)average_counter * C_UDMI(i_cell, t_mix, c_vf_small_average) +

                        C_UDMI(i_cell, t_mix, c_vf_small);

                    C_UDMI(i_cell, t_mix, c_vf_small_average) /= (double)(average_counter + 1);

                    C_UDMI(i_cell, t_mix, c_vf_large_average) = (double)average_counter * C_UDMI(i_cell, t_mix, c_vf_large_average) +

                        C_UDMI(i_cell, t_mix, c_vf_large);

                    C_UDMI(i_cell, t_mix, c_vf_large_average) /= (double)(average_counter + 1);

                    // CFD

                    C_UDMI(i_cell, t_mix, c_vf_small_average_ref) = (double)average_counter * C_UDMI(i_cell, t_mix, c_vf_small_average_ref) +

                        C_UDMI(i_cell, t_mix, c_vf_small_ref);

                    C_UDMI(i_cell, t_mix, c_vf_small_average_ref) /= (double)(average_counter + 1);

                    C_UDMI(i_cell, t_mix, c_vf_large_average_ref) = (double)average_counter * C_UDMI(i_cell, t_mix, c_vf_large_average_ref) +

                        C_UDMI(i_cell, t_mix, c_vf_large_ref);

                    C_UDMI(i_cell, t_mix, c_vf_large_average_ref) /= (double)(average_counter + 1);

                }

                average_counter++;
            }
            else{

                C_UDMI(i_cell, t_mix, c_vof_average) = 0.0;

                C_UDMI(i_cell, t_mix, c_vf_small_average) = 0.0;
                C_UDMI(i_cell, t_mix, c_vf_large_average) = 0.0;

                C_UDMI(i_cell, t_mix, c_vf_small_average_ref) = 0.0;
                C_UDMI(i_cell, t_mix, c_vf_large_average_ref) = 0.0;
            }
        }

        /* 5. write vertical profile of average conc */
        {
            // generate vertical bins
            {
                bin_rCFD_vof = (double*)malloc(_number_of_bins * sizeof(double));

                bin_rCFD_small = (double*)malloc(_number_of_bins * sizeof(double));

                bin_rCFD_large = (double*)malloc(_number_of_bins * sizeof(double));

                bin_CFD_small = (double*)malloc(_number_of_bins * sizeof(double));

                bin_CFD_large = (double*)malloc(_number_of_bins * sizeof(double));

                for(i_bin = 0; i_bin < _number_of_bins; i_bin ++){

                    bin_rCFD_vof[i_bin] = 0.0;

                    bin_rCFD_small[i_bin] = 0.0;

                    bin_rCFD_large[i_bin] = 0.0;

                    bin_CFD_small[i_bin] = 0.0;

                    bin_CFD_large[i_bin] = 0.0;
                }
            }

            // loop cells and fill bins (CFD, rCFD)
            {
                for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                    if((cell_center[i_cell][0] > 0.09) && (cell_center[i_cell][0] < 0.11)){

                        i_bin = (int) floor((cell_center[i_cell][1] - _y_min) / (_y_max - _y_min) * (double) _number_of_bins);

                        if((i_bin >= 0) && (i_bin < _number_of_bins)){

                            bin_rCFD_vof[i_bin] += C_UDMI(i_cell, t_mix, c_vof_average);

                            bin_rCFD_small[i_bin] += C_UDMI(i_cell, t_mix, c_vf_small_average) * C_UDMI(i_cell, t_mix, c_vof_average);

                            bin_rCFD_large[i_bin] += C_UDMI(i_cell, t_mix, c_vf_large_average) * C_UDMI(i_cell, t_mix, c_vof_average);

                            bin_CFD_small[i_bin] += C_UDMI(i_cell, t_mix, c_vf_small_average_ref) * C_UDMI(i_cell, t_mix, c_vof_average);

                            bin_CFD_large[i_bin] += C_UDMI(i_cell, t_mix, c_vf_large_average_ref) * C_UDMI(i_cell, t_mix, c_vof_average);
                        }
                    }
                }
            }

            // global reduction
            {
                for(i_bin = 0; i_bin < _number_of_bins; i_bin ++){

                    bin_rCFD_vof[i_bin] = PRF_GRSUM1(bin_rCFD_vof[i_bin]);

                    bin_rCFD_small[i_bin] = PRF_GRSUM1(bin_rCFD_small[i_bin]);

                    bin_rCFD_large[i_bin] = PRF_GRSUM1(bin_rCFD_large[i_bin]);

                    bin_CFD_small[i_bin] = PRF_GRSUM1(bin_CFD_small[i_bin]);

                    bin_CFD_large[i_bin] = PRF_GRSUM1(bin_CFD_large[i_bin]);
                }
            }

            // mean vf's
            {

                for(i_bin = 0; i_bin < _number_of_bins; i_bin ++){

                    if(bin_rCFD_vof[i_bin] > 0.0){

                        bin_rCFD_small[i_bin] /= bin_rCFD_vof[i_bin];

                        bin_rCFD_large[i_bin] /= bin_rCFD_vof[i_bin];

                        bin_CFD_small[i_bin]  /= bin_rCFD_vof[i_bin];

                        bin_CFD_large[i_bin]  /= bin_rCFD_vof[i_bin];
                    }
                }
            }

            // node-0 writes profiles in "w" mode
            if(myid == 0){

                FILE    *f_out = NULL;

                f_out = fopen("./profiles.out","w");

                if(f_out == NULL){

                    Message0("\nERROR: Could not open profile file\n");

                    return;
                }

                for(i_bin = 0; i_bin < _number_of_bins; i_bin ++){

                    bin_width = (double)( _y_max - _y_min) / (double)_number_of_bins;

                    bin_y_coord = _y_min + i_bin * bin_width + bin_width / 2.0;

                    fprintf(f_out, "%e %e %e %e %e \n",

                        bin_y_coord, bin_rCFD_large[i_bin], bin_rCFD_small[i_bin], bin_CFD_large[i_bin], bin_CFD_small[i_bin]);
                }

                fclose(f_out);
            }

        }

        /* 6. free local vars */
        {
            free(number_count_large_ref);
            free(number_count_small_ref);

            free(vf_large_ref);
            free(vf_small_ref);

            free(bin_rCFD_vof);
            free(bin_rCFD_large);
            free(bin_rCFD_small);

            free(bin_CFD_large);
            free(bin_CFD_small);
        }

        Message0("\n\n...user_post\n");
#endif
    }

#endif

    /* register user functions */
    /*************************************************************************************/

    void user_register_functions(void *handle)
    {
        REGISTER_RCFD_UDF( user_set_file_dict );
        REGISTER_RCFD_UDF( user_set_solver_dict );
        REGISTER_RCFD_UDF( user_set_phase_dict );
        REGISTER_RCFD_UDF( user_set_rec_dict );
        REGISTER_RCFD_UDF( user_set_cell_dict );
        REGISTER_RCFD_UDF( user_set_face_dict );
        REGISTER_RCFD_UDF( user_set_data_dict );
        REGISTER_RCFD_UDF( user_init_data );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
