#ifndef RCFD_USER
#define RCFD_USER

#ifndef RCFD_STANDALONE
#include "udf.h"
#endif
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
        static short    ref_species_initiated = 0;

        static double   _mean_solid_marker_conc = 0.0;
#endif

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

#define _reset_data_fields_interval ((int)(15./rcfd_get_global_timestep(handle)))

#define _turbulence_intensity   0.1

#define _adapt_outgoing_conc_of_gas_A   0.6

#endif

    /* user set Dicts */
    /*************************************************************************************/

#if 1

    void user_set_solver_dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_phases", 2);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_layers", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_number_of_cells_per_time_step", 30);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.005);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 10);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 100);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "data_drifting_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "recurrence_process_on", 1);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "face_swap_max_per_loop", (1./8.));

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "control_conc_sum_on", 1);
    }

    void user_set_phase_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, gas, -1, "number_of_data", 2);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, gas, -1, "time_step", rcfd_get_global_timestep(handle));

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, gas, -1, "density", 1.0);


        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, solid, -1, "number_of_data", 1);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, solid, -1, "time_step", rcfd_get_global_timestep(handle));

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, solid, -1, "density", 1000.0);
#endif
    }

    void user_set_tracer_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Tracer_Dict", -1, -1, -1, "format", "guide_by_value_format");

        rcfd_set_dict_property_i(handle, "Tracer_Dict", -1, -1, -1, "avoid_information_lock_cells_on", 1);
#endif
    }

    void user_set_rec_dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "monitor_rec_frames_on", 1);

        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "adapt_vof_stitching_on", 1);

        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "number_of_adapt_vof_loops", 10);

        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "off_diagonal_band_format");

        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "off_diagonal_band_width", 30);
    }

    void user_set_cell_dict(void *handle, const short i_layer)
    {
#if RP_NODE
#ifndef RCFD_STANDALONE
        fluent_set_cell_dict(handle, i_layer);
#endif

        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_user_vars", 3);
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

    void user_set_data_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Data_Dict", -1, gas, c_gas_A, "type", "concentration_data");

        rcfd_set_dict_property_r(handle, "Data_Dict", -1, gas, c_gas_A, "face_swap_diffusion", -1./8);


        rcfd_set_dict_property_s(handle, "Data_Dict", -1, gas, c_gas_B, "type", "concentration_data");

        rcfd_set_dict_property_r(handle, "Data_Dict", -1, gas, c_gas_B, "face_swap_diffusion", -1./8);


        rcfd_set_dict_property_s(handle, "Data_Dict", -1, solid, c_drift_0, "type", "concentration_data");
#endif
    }

    void user_set_balance_dict(void *handle)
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

    void user_set_dump_dict(void *handle)
    {
#if RP_NODE
#ifdef RCFD_STANDALONE
        int i_phase, i_data;

        int phase_count, phase_data_count;

        phase_count = rcfd_get_phase_count(handle);

        rcfd_set_dict_property_i(handle, "Dump_Dict", -1, -1, -1, "dump_interval", 10);

        rcfd_set_dict_property_i(handle, "Dump_Dict", -1, -1, -1, "multifile_output_on", 0);

        rcfd_set_dict_property_i(handle, "Dump_Dict", -1, -1, -1, "dump_vof", 1);

        for(i_phase = 0; i_phase < phase_count; ++i_phase){

            phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

            for(i_data = 0; i_data < phase_data_count; ++i_data){

                rcfd_set_dict_property_i(handle, "Dump_Dict", -1, i_phase, i_data, "dump_cell_data", 1);
            }
        }

        {
            double probe0[3] = { 0.0, -0.07, 0.1 };
            double probe1[3] = { 0.0,  0.00, 0.1 };

            rcfd_set_dict_property_i    (handle, "Dump_Dict", -1, -1, -1, "probe_interval", 10);

            rcfd_set_dict_property_r_3d (handle, "Dump_Dict", 0, gas,   c_gas_A,    "probe_cell_data",  probe0);

            rcfd_set_dict_property_r_3d (handle, "Dump_Dict", 0, solid, c_drift_0,  "probe_cell_data",  probe1);

            rcfd_set_dict_property_r_3d (handle, "Dump_Dict", 0, solid, -1,         "probe_vof",        probe1);
        }
#endif
#endif
    }

#endif

    /* user init */
    /*************************************************************************************/

#if 1

    void user_pre_proc(void *handle)
    {
#if RP_NODE
#ifndef RCFD_STANDALONE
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

                C_UDMI(i_fluent_cell, t, i_UDMI) = crossing_time[i_cell];

                C_UDMI(i_fluent_cell, t, (i_UDMI+1)) = ave_velocity[i_cell];

                i_UDMI += 2;
            }

        }end_c_loop_int(i_fluent_cell, t)}}
#endif
#endif
    }

    void user_init_data(void *handle, const short i_layer)
    {
#if RP_NODE

#if 1
        int     i_phase, i_cell, i_data, i_dim;

        double  x[3], conc_volume, volume;

        int     i_frame         = rcfd_get_rec_global_frame(handle);
        int     cell_count      = rcfd_get_cell_count(handle, i_layer);

        double  **cell_center   = rcfd_get_cell_center(handle, i_layer);
        double  **gas_data      = rcfd_get_cell_data(handle, i_layer, gas);
        double  **solid_data    = rcfd_get_cell_data(handle, i_layer, solid);
#endif

        /* 1. set concentration values */
        {

            for(i_cell = 0; i_cell < cell_count; ++i_cell){

                for(i_dim = 0; i_dim < 3; ++i_dim){

                    x[i_dim] = cell_center[i_cell][i_dim];
                }

                /* mixing condition for solid phase */
                {
                    if(x[1] > 0.0){

                        solid_data[i_cell][c_drift_0] = 1.0;
                    }
                    else{

                        solid_data[i_cell][c_drift_0] = 0.0;
                    }
                }

                /* mixing condition for gas phase */
                {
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

        /* 2. calc. initial mean solid concentration (needed for mixing index) */
        {
            int     int_cell_count  = rcfd_get_int_cell_count(handle, i_layer);

            double  *cell_volume    = rcfd_get_cell_volume(handle, i_layer); // [i_cell]

            double  **cell_vof_iframe = rcfd_get_cell_vof(handle, i_layer, i_frame);

            volume = 0.0;

            conc_volume = 0.0;

            i_phase = solid;

            i_data = c_drift_0;

            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                conc_volume += solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase] * cell_volume[i_cell];

                volume += cell_vof_iframe[i_cell][i_phase] * cell_volume[i_cell];
            }

            conc_volume = PRF_GRSUM1(conc_volume);

            volume = PRF_GRSUM1(volume);

            if(volume > 0.0){

                _mean_solid_marker_conc = conc_volume / volume;
            }
            else{

                _mean_solid_marker_conc = 0.0;
            }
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

        if(i_phase == gas){

#if 1       // local vars

            int     i_cell;

            double  volume_in, volume_in_global, volume_in2, volume_in2_global, volume_out, volume_out_global;

            double  mean_conc_out_A, mean_conc_out_B, sum_of_outgoing_conc;

            double  primary_inflow, secondary_inflow;

            int     i_layer = rcfd_get_current_layer(handle);
            int     i_frame = rcfd_get_rec_global_frame(handle);

            int     cell_count      = rcfd_get_cell_count   (handle, i_layer);

            double  timestep_width  = rcfd_get_timestep     (handle, i_layer);

            double  **cell_center   = rcfd_get_cell_center  (handle, i_layer);
            double  **gas_data      = rcfd_get_cell_data    (handle, i_layer, i_phase);
            double  *cell_volume    = rcfd_get_cell_volume  (handle, i_layer);
            double  **cell_vof_iframe=rcfd_get_cell_vof     (handle, i_layer, i_frame);
#endif

            // initializations
            {
                volume_in = 0.0; volume_in2 = 0.0; volume_out = 0.0;

                mean_conc_out_A = 0.0, mean_conc_out_B = 0.0;

                primary_inflow = 3.28e-3; secondary_inflow = 7.14e-5;      // (kg/s)
            }

            // set conc at inlets, calc volumes, get mean conc at outlet
            {
                for(i_cell = 0; i_cell < cell_count; ++i_cell){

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

                        mean_conc_out_A += gas_data[i_cell][c_gas_A] * (cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase]);

                        mean_conc_out_B += gas_data[i_cell][c_gas_B] * (cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase]);

                        volume_out += cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];
                    }
                }

                volume_in_global =  PRF_GRSUM1(volume_in);

                volume_in2_global = PRF_GRSUM1(volume_in2);

                volume_out_global = PRF_GRSUM1(volume_out);
            }

            // inlet mass sources
            {
                rcfd_modify_balance_mass_source_one(handle, gas, c_gas_A, secondary_inflow * timestep_width * volume_in2 / volume_in2_global); // (kg, per node )

                rcfd_modify_balance_mass_source_one(handle, gas, c_gas_B, primary_inflow * timestep_width * volume_in / volume_in_global);
            }

            // outlet mass sources
            {
                if((volume_out > 0) && (volume_out_global > 0.0)){

                    mean_conc_out_A /= volume_out;

                    mean_conc_out_B /= volume_out;

                    mean_conc_out_A *= _adapt_outgoing_conc_of_gas_A;

                    sum_of_outgoing_conc = (mean_conc_out_A + mean_conc_out_B);

                    if(sum_of_outgoing_conc > 0.0){

                        mean_conc_out_A /= sum_of_outgoing_conc;

                        mean_conc_out_B /= sum_of_outgoing_conc;
                    }

                    rcfd_modify_balance_mass_source_one(handle, gas, c_gas_A, -mean_conc_out_A * (primary_inflow + secondary_inflow) * timestep_width * (volume_out / volume_out_global)); // (kg, per node )

                    rcfd_modify_balance_mass_source_one(handle, gas, c_gas_B, -mean_conc_out_B * (primary_inflow + secondary_inflow) * timestep_width * (volume_out / volume_out_global));
                }
            }

            rcfd_report0(handle, 0, 2, "User before Shift: i_phase %d, i_layer %d", i_phase, i_layer);
        }
#endif
    }

    void user_post(void *handle)
    {
#if RP_NODE

#if 1   /* local vars */
        int i_layer = 0, i_phase, i_cell, i_fluent_cell, i_thread, i_dim, i_data, i_UDMI;

        double x[3], mass_c_gas_A, mixing_index, mixing_nom, mixing_denom, volume, conc_volume;

#ifndef RCFD_STANDALONE
        Domain  *d=Get_Domain(1);

        Thread  *t;
#endif

        int     current_layer   = rcfd_get_current_layer(handle);
        int     i_frame         = rcfd_get_rec_global_frame(handle);

        int     run_counter     = rcfd_get_run_counter  (handle);

        int     cell_count      = rcfd_get_cell_count   (handle, i_layer);

        int     int_cell_count  = rcfd_get_int_cell_count(handle, i_layer);

        double  *cell_volume    = rcfd_get_cell_volume      (handle, i_layer); // [i_cell]
        double  **cell_center   = rcfd_get_cell_center      (handle, i_layer);
        double  **solid_data    = rcfd_get_cell_data        (handle, i_layer, solid);
        double  **gas_data      = rcfd_get_cell_data        (handle, i_layer, gas);
        double  **cell_vof_iframe=rcfd_get_cell_vof         (handle, i_layer, i_frame);
#endif

        if(current_layer > 0){

            rcfd_map_layer(handle, current_layer, i_layer);
        }

        /* 1. event. reset fields, mean conc. & balances */
        {
            if(((run_counter + 1) % _reset_data_fields_interval) == 0){

                /* data fields */
                for(i_cell = 0; i_cell < cell_count; ++i_cell){

                    for(i_dim = 0; i_dim < 3; ++i_dim){

                        x[i_dim] = cell_center[i_cell][i_dim];
                    }

                    if(x[1] > 0.0){

                        solid_data[i_cell][c_drift_0] = 1.0;
                    }
                    else{

                        solid_data[i_cell][c_drift_0] = 0.0;
                    }

                    if(x[1] < -0.074){

                        gas_data[i_cell][c_gas_A] = 1.0;
                        gas_data[i_cell][c_gas_B] = 0.0;
                    }
                    else{

                        gas_data[i_cell][c_gas_A] = 0.0;
                        gas_data[i_cell][c_gas_B] = 1.0;
                    }
                }

                /* mean solid concentration */
                {
                    volume = 0.0;

                    conc_volume = 0.0;

                    i_phase = solid;

                    i_data = c_drift_0;

                    for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                        conc_volume += solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase] * cell_volume[i_cell];

                        volume += cell_vof_iframe[i_cell][i_phase] * cell_volume[i_cell];
                    }

                    conc_volume = PRF_GRSUM1(conc_volume);

                    volume = PRF_GRSUM1(volume);

                    if(volume > 0.0){

                        _mean_solid_marker_conc = conc_volume / volume;
                    }
                    else{

                        _mean_solid_marker_conc = 0.0;
                    }
                }

                /* balances */
                {
                    int phase_count, phase_data_count;

                    phase_count = rcfd_get_phase_count(handle);

                    for(i_phase = 0; i_phase < phase_count; ++i_phase){

                        phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

                        for(i_data = 0; i_data < phase_data_count; ++i_data){

                            rcfd_set_balance_mass_integral(handle, i_phase, i_data, 0.0);
                        }
                    }

                    for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                        for(i_phase = 0; i_phase < phase_count; ++i_phase){

                            double  density     = rcfd_get_phase_density(handle, i_phase);
                            double  **cell_data = rcfd_get_cell_data(handle, i_layer, i_phase);

                            phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

                            for(i_data = 0; i_data < phase_data_count; ++i_data){

                                double mass_integral = rcfd_get_balance_mass_integral(handle, i_phase, i_data);

                                mass_integral += cell_data[i_cell][i_data] * density * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];

                                rcfd_set_balance_mass_integral(handle, i_phase, i_data, mass_integral);
                            }
                        }
                    }

                    for(i_phase = 0; i_phase < phase_count; ++i_phase){

                        phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

                        for(i_data = 0; i_data < phase_data_count; ++i_data){

                            double mass_integral, mass_integral_global;

                            mass_integral = rcfd_get_balance_mass_integral(handle, i_phase, i_data);

                            rcfd_set_balance_mass_integral_target(handle, i_phase, i_data, mass_integral);

                            rcfd_set_balance_mass_integral_global(handle, i_phase, i_data, PRF_GRSUM1(mass_integral));

                            mass_integral_global = rcfd_get_balance_mass_integral_global(handle, i_phase, i_data);

                            rcfd_set_balance_mass_integral_target_global(handle, i_phase, i_data, mass_integral_global);
                        }
                    }
                }
            }
        }

        /* 2. eval mass_c_gas_A and mixing_index */
        {
            mass_c_gas_A = 0.0;

            i_phase = gas;

            i_data = c_gas_A;

            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                mass_c_gas_A +=  gas_data[i_cell][i_data] * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];
            }

            mass_c_gas_A = PRF_GRSUM1(mass_c_gas_A);                                                                                                                                                                                    /* sum of mass of gas B */

            mixing_nom = 0.0;

            mixing_denom = 0.0;

            i_phase = solid;

            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                mixing_nom += fabs( solid_data[i_cell][c_drift_0] - _mean_solid_marker_conc) * cell_volume[i_cell] * cell_vof_iframe[i_cell][i_phase];

                mixing_denom += cell_volume[i_cell]  * cell_vof_iframe[i_cell][i_phase];
            }

            mixing_nom = PRF_GRSUM1(mixing_nom);                                                                                                                                                                                                  /* sum of species mixing */

            mixing_denom = PRF_GRSUM1(mixing_denom);

            if(mixing_denom > 0.0){

                mixing_index = 1.0 - 2.0 * mixing_nom / mixing_denom;

                /* mixing index should be within the value of 0 and 1 */
            }
            else{

                mixing_index = 0.0;
            }
        }

        /* 3. node-0 writes values to ref file */
        if(myid == 0){

            FILE    *f_out = NULL;

            if(ref_species_initiated == 0){

                f_out = fopen("./monitor_rCFD.out","w");
            }
            else{
                f_out = fopen("./monitor_rCFD.out","a");
            }

            if(f_out == NULL){

                Message0("\nERROR: Could not open ref monitor file\n");

                return;
            }

            fprintf(f_out, "%e %e %e\n", rcfd_get_time(handle), mass_c_gas_A, mixing_index);

            fclose(f_out);
        }

#ifndef RCFD_STANDALONE
        /* 4. nodes write species conc to UDMI */
        {

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_UDMI = 1;     /* start index */

                i_phase = gas;

                i_data = c_gas_A;

                C_UDMI(i_fluent_cell, t, i_UDMI) = gas_data[i_cell][i_data];

                i_UDMI = 2;

                i_phase = solid;

                i_data = c_drift_0;

                C_UDMI(i_fluent_cell, t, i_UDMI) = solid_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase];

            }end_c_loop_int(i_fluent_cell, t)}}
        }
#endif

        ref_species_initiated = 1;

        Message0("\n\n...CFD_ref_monitors\n");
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
        REGISTER_RCFD_UDF( user_set_balance_dict );
        REGISTER_RCFD_UDF( user_set_dump_dict );
        REGISTER_RCFD_UDF( user_pre_proc );
        REGISTER_RCFD_UDF( user_init_data );
        REGISTER_RCFD_UDF( user_access_data_before_shift );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
