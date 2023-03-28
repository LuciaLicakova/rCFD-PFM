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
            slag,
            copper,
            gas,
        };

        /* names of data - phase_slag */
        enum{
            c_slag_A,   // reacts with copper
            c_slag_B,
        };

        /* names of data - phase_copper */
        enum{
            c_copper_A,     // reacts with slag
            c_copper_B,     // reacts with gas
            c_copper_C,
        };

        /* names of data - phase_gas */
        enum{
            c_gas_A,        // reacts with copper
            c_gas_B,
        };

        /* names of cell user vars */
        enum{
            c_react_copper_slag,
            c_area_copper_gas,
            c_react_copper_gas,
        };

        #define _k_react_copper_slag    1.0e-3  // reaction rate for copper-slag reaction
        #define _k_react_copper_gas     1.0e-1  // reaction rate for copper-gas reaction

        #define _d_bubble       1e-2
#endif

    /* user set Dicts */
    /*************************************************************************************/

#if 1

    void user_set_Solver_Dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_phases", 3);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_layers", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "max_number_of_cells_per_time_step", 30);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.02);

        // in case of ip files, always write vof fields
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 100);

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "vof_cutoff_limit", 0.02);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 0);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 10);
    }

    void user_set_Phase_Dict(void *handle)
    {
#if RP_NODE

        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, slag, -1, "number_of_data", 2);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, slag, -1, "density", 2500.0);


        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, copper, -1, "number_of_data", 3);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, copper, -1, "density", 7800.0);


        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, gas, -1, "number_of_data", 2);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, gas, -1, "density", 1.0);
#endif
    }

    void user_set_Tracer_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Tracer_Dict", -1, -1, -1, "format", "guide_by_value_format");

        rcfd_set_dict_property_i(handle, "Tracer_Dict", -1, -1, -1, "avoid_information_lock_cells_on", 1);
#endif
    }

    void user_set_Rec_Dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "adapt_vof_stitching_on", 0);

        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "number_of_adapt_vof_loops", 10);

        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "off_diagonal_band_format");

        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "off_diagonal_band_width", 20);
    }

    void user_set_Cell_Dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_cell_dict(handle, i_layer);

        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_user_vars", 3);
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
        int i_phase, i_data;

        int phase_count, phase_data_count;

        phase_count = rcfd_get_phase_count(handle);

        for(i_phase = 0; i_phase < phase_count; ++i_phase){

            phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

            for(i_data = 0; i_data < phase_data_count; ++i_data){

                rcfd_set_dict_property_s(handle, "Data_Dict", -1, i_phase, i_data, "type", "concentration_data");
            }
        }
#endif
    }

    void user_set_Balance_Dict(void *handle)
    {
#if RP_NODE
        int i_data, phase_data_count;

        phase_data_count = rcfd_get_phase_data_count(handle, gas);

        for(i_data = 0; i_data < phase_data_count; ++i_data){

            /* no balance correction for gas phase,
               because gas through-flow is undefined */

            rcfd_set_dict_property_i(handle, "Balance_Dict", -1, gas, i_data, "max_correction_loops", -1);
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

#if 1
        int i_phase, i_fluent_cell, i_cell, i_thread, i_UDMI, i_layer;

        Domain  *d=Get_Domain(1);

        Thread  *t;

        int phase_count = rcfd_get_phase_count(handle);
#endif

        i_layer = 0;

        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

            i_UDMI = 0;     /* start index */

            for(i_phase = 0; i_phase < phase_count; ++i_phase){

                double* crossing_time = rcfd_get_cell_crossing_time(handle, i_layer, i_phase);
                double* ave_velocity = rcfd_get_cell_ave_velocity(handle, i_layer, i_phase);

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

        int i_cell, i_frame, i_phase;

        int cell_count = rcfd_get_cell_count(handle, i_layer);
        int frame_count = rcfd_get_frame_count(handle);
        int phase_count = rcfd_get_phase_count(handle);

        double vof_cutoff_limit = rcfd_get_vof_cutoff_limit(handle);

        double **slag_data      = rcfd_get_cell_data(handle, i_layer, slag);
        double **copper_data    = rcfd_get_cell_data(handle, i_layer, copper);
        double **gas_data       = rcfd_get_cell_data(handle, i_layer, gas);

        // initialize data fields
        for(i_cell = 0; i_cell < cell_count; ++i_cell){

            // slag

            slag_data[i_cell][c_slag_A] = 0.0;

            slag_data[i_cell][c_slag_B] = (1.0 - slag_data[i_cell][c_slag_A]);

            // copper

            copper_data[i_cell][c_copper_A] = 0.01;

            copper_data[i_cell][c_copper_B] = 0.0001;

            copper_data[i_cell][c_copper_C] = (1.0 - copper_data[i_cell][c_copper_A] - copper_data[i_cell][c_copper_B]);

            // gas

            gas_data[i_cell][c_gas_A] = 0.0;

            gas_data[i_cell][c_gas_B] = (1.0 - gas_data[i_cell][c_gas_A]);
        }

        // cut off small _C.vof's
        for(i_frame = 0; i_frame < frame_count; ++i_frame){

            double** cell_vof_iframe = rcfd_get_cell_vof(handle, i_layer, i_frame);

            for(i_cell = 0; i_cell < cell_count; ++i_cell){

                for(i_phase = 0; i_phase < phase_count; ++i_phase){

                    if(cell_vof_iframe[i_cell][i_phase] < vof_cutoff_limit){

                        cell_vof_iframe[i_cell][i_phase] = 0.0;
                    }
                }
            }
        }

        Message0("\n\n...user_init_Data, cut off _C.vof \n");
#endif
    }

#endif

    /* user accesses Data */
    /*************************************************************************************/

#if 1

    void user_access_data_before_phase_loop(void *handle)
    {
#if RP_NODE

#if 1   // local vars

        int     i_phase, i_cell, i_frame, i_data, i_face;

        int     c0, c1, i_frame_c0, i_frame_c1;

        double  area_copper_slag, area_copper_gas;

        double  dm_react_copper_slag, mass_copper_A_c0, available_mass_for_slag_A_c1;

        double  dm_react_copper_gas, mass_copper_B, available_mass_for_gas_A;

        double  vof_copper_c0, vof_copper_c1,  vof_copper, vof_slag_c0, vof_slag_c1, vof_gas;

        int     i_layer = rcfd_get_current_layer(handle);

        int     phase_count     = rcfd_get_phase_count      (handle);
        int     cell_count      = rcfd_get_cell_count       (handle, i_layer);
        int     int_cell_count  = rcfd_get_int_cell_count   (handle, i_layer);
        int     int_face_count  = rcfd_get_int_face_count   (handle, i_layer);

        double  slag_density    = rcfd_get_phase_density    (handle, slag);
        double  copper_density  = rcfd_get_phase_density    (handle, copper);
        double  gas_density     = rcfd_get_phase_density    (handle, gas);

        short   *island_id      = rcfd_get_cell_island_id   (handle, i_layer); // [i_cell]

        int     *face_c0        = rcfd_get_face_c0          (handle, i_layer); // [i_face]
        int     *face_c1        = rcfd_get_face_c1          (handle, i_layer); // [i_face]
        int     *global_frame   = rcfd_get_rec_global_frame (handle);

        double  *cell_volume    = rcfd_get_cell_volume      (handle, i_layer); // [i_cell]

        double  **cell_user_data= rcfd_get_cell_user_data   (handle, i_layer);
        double  **slag_data     = rcfd_get_cell_data        (handle, i_layer, slag);
        double  **copper_data   = rcfd_get_cell_data        (handle, i_layer, copper);
        double  **gas_data      = rcfd_get_cell_data        (handle, i_layer, gas); // [i_cell][i_data]

        double  **cell_vof_iframe_c0 = NULL;
        double  **cell_vof_iframe_c1 = NULL;
#endif

        // initialize Balance.mass_source, cell user vars
        {
            for(i_phase = 0; i_phase < phase_count; ++i_phase){

                rcfd_set_balance_mass_source_all(handle, i_phase, 0.0);
            }

            for(i_cell = 0; i_cell < cell_count; ++i_cell){

                cell_user_data[i_cell][c_react_copper_slag] = 0.0;

                cell_user_data[i_cell][c_react_copper_gas] = 0.0;
            }
        }

        // reset gas species
        {
            // reset gas_A,B conc. for submerged cells (because gas phase velocity field is neglected)
            {
                for(i_cell = 0; i_cell < cell_count; ++i_cell){

                    gas_data[i_cell][c_gas_A] = 0.0;

                    gas_data[i_cell][c_gas_B] = 1.0;
                }
            }
        }

        // account for heterogeneous inter-phase reactions
        {
            // copper -> slag
            for(i_face = 0; i_face < int_face_count; ++i_face){

                // define neighboring c0,1, i_frame_c0/1, vol_copper/slag_c0/1
                {
                    c0 = face_c0[i_face];

                    c1 = face_c1[i_face];

                    i_frame_c0 = global_frame[island_id[c0]];

                    i_frame_c1 = global_frame[island_id[c1]];

                    cell_vof_iframe_c0 = rcfd_get_cell_vof(handle, i_layer, i_frame_c0);

                    cell_vof_iframe_c1 = rcfd_get_cell_vof(handle, i_layer, i_frame_c1);

                    vof_copper_c0 = cell_vof_iframe_c0[c0][copper];

                    vof_copper_c1 = cell_vof_iframe_c1[c1][copper];

                    vof_slag_c0 = cell_vof_iframe_c0[c0][slag];

                    vof_slag_c1 = cell_vof_iframe_c1[c1][slag];
                }

                // eventually, swap c0, c1
                if((vof_copper_c1 > 0.5) && (vof_slag_c0 > 0.5)){

                    i_cell = c0; c0 = c1; c1 = i_cell;

                    vof_copper_c0 = vof_copper_c1;

                    vof_slag_c1 = vof_slag_c0;
                }

                // consider interface reaction
                if((vof_copper_c0 > 0.5) && (vof_slag_c1 > 0.5)){

                    // define reaction rate
                    {
                        area_copper_slag = pow((cell_volume[c0] + cell_volume[c1]), 2./3.);

                        mass_copper_A_c0  = copper_data[c0][c_copper_A] * vof_copper_c0 * cell_volume[c0] * copper_density;

                        dm_react_copper_slag = _k_react_copper_slag * area_copper_slag * (mass_copper_A_c0 / cell_volume[c0]) *

                            rcfd_get_global_timestep(handle);  // (m/s).(m2).(kg/m3).(s) = (kg)
                    }

                    // limit reaction rate
                    {
                        // don't take more than exists
                        if(dm_react_copper_slag > mass_copper_A_c0){

                            dm_react_copper_slag = mass_copper_A_c0;
                        }

                        available_mass_for_slag_A_c1 = (1.0 - slag_data[c1][c_slag_A]) * vof_slag_c1 * cell_volume[c1] * slag_density;

                        // don't take more than fits into slag
                        if(dm_react_copper_slag > available_mass_for_slag_A_c1){

                            dm_react_copper_slag = available_mass_for_slag_A_c1;
                        }
                    }

                    // set user vars
                    {
                        cell_user_data[c0][c_react_copper_slag] -= dm_react_copper_slag;

                        cell_user_data[c1][c_react_copper_slag] += dm_react_copper_slag;
                    }

                    // adapt concentrations
                    {
                        copper_data[c0][c_copper_A] =

                            (copper_data[c0][c_copper_A] * vof_copper_c0 * cell_volume[c0] * copper_density - dm_react_copper_slag) /

                            (vof_copper_c0 * cell_volume[c0] * copper_density);   // (kg)/(kg)

                        slag_data[c1][c_slag_A] =

                            (slag_data[c1][c_slag_A] * vof_slag_c1 * cell_volume[c1] * slag_density + dm_react_copper_slag) /

                            (vof_slag_c1 * cell_volume[c1] * slag_density);

                        // adapt inactive species in order to stay mass-neutral
                        {
                            copper_data[c0][c_copper_C] =

                                (copper_data[c0][c_copper_C] * vof_copper_c0 * cell_volume[c0] * copper_density + dm_react_copper_slag) /

                                (vof_copper_c0 * cell_volume[c0] * copper_density);

                            slag_data[c1][c_slag_B] =

                                (slag_data[c1][c_slag_B] * vof_slag_c1 * cell_volume[c1] * slag_density - dm_react_copper_slag) /

                                (vof_slag_c1 * cell_volume[c1] * slag_density);
                        }
                    }

                    // update balance sources
                    {
                        rcfd_modify_balance_mass_source_one (handle, copper, c_copper_A, -dm_react_copper_slag);

                        rcfd_modify_balance_mass_source_one (handle, slag, c_slag_A, dm_react_copper_slag);

                        // inactive species
                        rcfd_modify_balance_mass_source_one (handle, copper, c_copper_C, dm_react_copper_slag);

                        rcfd_modify_balance_mass_source_one (handle, slag, c_slag_B, -dm_react_copper_slag);
                    }
                }
            }

            // copper -> gas
            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                // define gas-solid interface area
                {
                    double** cell_vof_iframe;

                    i_frame = global_frame[island_id[i_cell]];

                    cell_vof_iframe = rcfd_get_cell_vof(handle, i_layer, i_frame);

                    vof_copper = cell_vof_iframe[i_cell][copper];

                    vof_gas = cell_vof_iframe[i_cell][gas];

                    area_copper_gas = 6.0 / _d_bubble * vof_copper * vof_gas * cell_volume[i_cell];

                    cell_user_data[i_cell][c_area_copper_gas] = area_copper_gas;
                }

                // define reaction rate
                {
                    mass_copper_B  = copper_data[i_cell][c_copper_B] * vof_copper * cell_volume[i_cell] * copper_density;

                    dm_react_copper_gas = _k_react_copper_gas * area_copper_gas * (mass_copper_B / cell_volume[i_cell]) *

                        rcfd_get_global_timestep(handle);  // (m/s).(m2).(kg/m3).(s) = (kg)
                }

                // limit reaction rate, write into user var
                {
                    // don't take more than exists
                    if(dm_react_copper_gas > mass_copper_B){

                        dm_react_copper_gas = mass_copper_B;
                    }

                    available_mass_for_gas_A = (1.0 - gas_data[i_cell][c_gas_A]) * vof_gas * cell_volume[i_cell] * gas_density;

                    // don't take more than fits into slag
                    if(dm_react_copper_gas > available_mass_for_gas_A){

                        dm_react_copper_gas = available_mass_for_gas_A;
                    }

                    cell_user_data[i_cell][c_react_copper_gas] = dm_react_copper_gas;
                }

                // adapt concentrations
                {
                    if(dm_react_copper_gas > 0.0){

                        if(vof_copper > 0.0){

                            copper_data[i_cell][c_copper_B] =

                                (copper_data[i_cell][c_copper_B] * vof_copper * cell_volume[i_cell] * copper_density - dm_react_copper_gas) /

                                (vof_copper * cell_volume[i_cell] * copper_density);  // (kg)/(kg)

                            // inactive species
                            copper_data[i_cell][c_copper_C] =

                                (copper_data[i_cell][c_copper_C] * vof_copper * cell_volume[i_cell] * copper_density + dm_react_copper_gas) /

                                (vof_copper * cell_volume[i_cell] * copper_density);
                            }

                        if(vof_gas > 0.0){

                            gas_data[i_cell][c_gas_A] =

                                (gas_data[i_cell][c_gas_A] * vof_gas * cell_volume[i_cell] * gas_density + dm_react_copper_gas) /

                                (vof_gas * cell_volume[i_cell] * gas_density);

                            // inactive species
                            gas_data[i_cell][c_gas_B] =

                                (gas_data[i_cell][c_gas_B] * vof_gas * cell_volume[i_cell] * gas_density - dm_react_copper_gas) /

                                (vof_gas * cell_volume[i_cell] * gas_density);
                        }
                    }
                }

                // update balance sources
                {
                    rcfd_modify_balance_mass_source_one(handle, copper, c_copper_B, -dm_react_copper_gas);

                    // Balance[gas][c_gas_A].mass_source += dm_react_copper_gas;    // no gas through-flow defined

                    // inactive species
                    rcfd_modify_balance_mass_source_one(handle, copper, c_copper_C, dm_react_copper_gas);

                    //Balance[gas][c_gas_B].mass_source -= dm_react_copper_gas;     // no gas through-flow defined
                }

            }
        }

        // node-0 writes mass integrals of species to file
        if(myid == 0){

            FILE *f_out = NULL;

            if(rcfd_get_run_counter(handle) == 0){

                f_out = fopen("./post/mass_int_of_specs.out", "w");
            }
            else{

                f_out = fopen("./post/mass_int_of_specs.out", "a");
            }

            if(f_out){

                fprintf(f_out, "%e ", rcfd_get_time(handle));

                for(i_phase = 0; i_phase < phase_count; ++i_phase){

                    int phase_data_count = rcfd_get_phase_data_count(handle, i_phase);

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        fprintf(f_out, "%e ", rcfd_get_balance_mass_integral_global(handle, i_phase, i_data));
                    }
                }

                fprintf(f_out, "\n");

                fclose(f_out);
            }

        }

#if 0
        if(rcfd->Solver_Dict->verbose){

            Message0("\n\nuser_access_data_before_phase_loop");
        }
#endif

#endif
    }

    void user_post(void *handle)
    {
#if RP_NODE

#if 1   /* local vars */
        int i_layer, i_phase, i_cell, i_fluent_cell, i_thread, i_data, i_UDMI, i_frame, i_user;

        Domain  *d = Get_Domain(1);

        Thread  *t;
#endif

        i_layer = 0;

        /* nodes write species conc to UDMI */
        {
#if 1
            int     phase_count         = rcfd_get_phase_count      (handle);
            int     cell_user_data_count= rcfd_get_cell_user_data_count(handle, i_layer);
            int     *global_frame       = rcfd_get_rec_global_frame (handle);
            short   *island_id          = rcfd_get_cell_island_id   (handle, i_layer);
            double  **cell_user_data    = rcfd_get_cell_user_data   (handle, i_layer);
            double  **cell_vof_iframe   = NULL;
#endif

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_frame = global_frame[island_id[i_cell]];

                cell_vof_iframe = rcfd_get_cell_vof(handle, i_layer, i_frame);

                i_UDMI = 0;     /* start index */

                for(i_phase = 0; i_phase < phase_count; ++i_phase){

                    int     phase_data_count = rcfd_get_phase_data_count(handle, i_phase);
                    double  **cell_data      = rcfd_get_cell_data       (handle, i_layer, i_phase);

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        C_UDMI(i_fluent_cell, t, i_UDMI + i_data) = cell_data[i_cell][i_data] * cell_vof_iframe[i_cell][i_phase];

                    }

                    i_UDMI += i_data;
                }

                C_UDMI(i_fluent_cell, t, i_UDMI) = cell_vof_iframe[i_cell][slag];

                i_UDMI ++;

                C_UDMI(i_fluent_cell, t, i_UDMI) = cell_vof_iframe[i_cell][copper];

                i_UDMI ++;

                C_UDMI(i_fluent_cell, t, i_UDMI) = cell_vof_iframe[i_cell][gas];

                i_UDMI ++;

                for(i_user = 0; i_user < cell_user_data_count; i_user++){

                    C_UDMI(i_fluent_cell, t, i_UDMI) = cell_user_data[i_cell][i_user];

                    i_UDMI ++;
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }

        Message0("\n\n...user_post\n");
#endif
    }


#endif

    /* register user functions */
    /*************************************************************************************/

    void user_register_functions(void *handle)
    {
        REGISTER_RCFD_UDF( user_set_Solver_Dict );
        REGISTER_RCFD_UDF( user_set_Phase_Dict );
        REGISTER_RCFD_UDF( user_set_Tracer_Dict );
        REGISTER_RCFD_UDF( user_set_Rec_Dict );
        REGISTER_RCFD_UDF( user_set_Cell_Dict );
        REGISTER_RCFD_UDF( user_set_Face_Dict );
        REGISTER_RCFD_UDF( user_set_Data_Dict );
        REGISTER_RCFD_UDF( user_set_Balance_Dict );
        REGISTER_RCFD_UDF( user_pre_proc );
        REGISTER_RCFD_UDF( user_init_Data );
        REGISTER_RCFD_UDF( user_access_data_before_phase_loop );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
