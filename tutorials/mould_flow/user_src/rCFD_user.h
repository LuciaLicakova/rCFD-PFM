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


    /* user names, definitions, global vars & auxiliary functions */
    /*************************************************************************************/

#if 1
        // names of phases
        enum{
            steel,
            _number_of_phase_names
        };

        // names of data
        enum{
            c_new_steel,
            _number_of_data_names
        };

        #define _low_diff               1.0e-2
        #define _high_diff              1.0e-1

        #define _z_dir                  2

        #define     _x_side             0.5
        #define     _y_top              -0.15
        #define     _y_bottom           -1.8

        #define     _number_of_regions  4

        #define     _SEN_radius         0.06

        #define     _monitor_file_name  "rCFD_monitor.out"

        #define     _though_flow        63.24391    // (kg/s)

#if RP_NODE

        static  int _monitor_file_initialized = 0;

        int get_region_id(double* x){

            int i_region = -1;

            if((x[0] > _x_side) && (x[1] <= _y_top)){

                i_region = 0;

            }
            if((x[0] < -(_x_side)) && (x[1] <= _y_top)){

                i_region = 1;

            }

            if((x[0] > _SEN_radius) && (x[1] > _y_top)){

                i_region = 2;

            }

            if((x[0] < -(_SEN_radius)) && (x[1] > _y_top)){

                i_region = 3;

            }

            return i_region;
        }

        int valid_region(int i_region){

            if(i_region >= 0){

                return 1;
            }
            else{

                return 0;
            }
        }

#endif

#endif

    /* user dictionaries */
    /*************************************************************************************/

#if 1

    void user_set_Solver_Dict(void *handle)
    {
        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.01);  // 0.01 or 0.015

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 15);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 100);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "local_diff_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_max_loops", 10);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "control_conc_sum_on", 0);  // since old steel is not explicitly tracked


#if 0   // batch mode

        //Solver_Dict.verbose =                              no_verbose;

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 100);
#endif

    }

    void user_set_Phase_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, steel, -1, "number_of_data", 1);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, steel, -1, "density", 7000.0);
#endif
    }

    void user_set_Tracer_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Tracer_Dict", -1, -1, -1, "format", "guide_by_value_format");

        rcfd_set_dict_property_i(handle, "Tracer_Dict", -1, -1, -1, "conservative_cross_partition_shifts_on", 0);
#endif
    }

    void user_set_Rec_Dict(void *handle)
    {
        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "off_diagonal_band_format");

        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "off_diagonal_band_width", 20);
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
        rcfd_set_dict_property_i(handle, "Data_Dict", -1, steel, c_new_steel, "type", "concentration_data");

        rcfd_set_dict_property_i(handle, "Data_Dict", -1, steel, c_new_steel, "drifting_data", 0);
#endif
    }

#endif

    /* user initialization */
    /*************************************************************************************/

#if 1

    void user_init_Data(void *handle, const short i_layer)
    {
#if RP_NODE

#if 1   // local vars

        int     i_cell;

        double  radius;

        int     int_cell_count  = rcfd_get_int_cell_count(handle, i_layer);
        double  **cell_center   = rcfd_get_cell_center(handle, i_layer);
        double  **steel_data    = rcfd_get_cell_data(handle, i_layer, steel);
#endif

        // initialize data fields
        for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

            radius = sqrt(cell_center[i_cell][0] * cell_center[i_cell][0] + cell_center[i_cell][2] * cell_center[i_cell][2]);

            if((radius < _SEN_radius) && (cell_center[i_cell][1] > _y_top)){

                steel_data[i_cell][c_new_steel] =    1.0;
            }
            else{

                steel_data[i_cell][c_new_steel] =    0.0;
            }

        }

        Message0("\n\n...user_init_Data\n");
#endif
    }

#endif

    /* user data access */
    /*************************************************************************************/

#if 1

    void user_access_data_after_swap(void *handle, const short i_phase)
    {
#if RP_NODE

#if 1   // local vars

    int     i_layer, i_cell;

    double  radius, local_mass, local_inflow_volume, global_inflow_volume, local_inflow_volume_share;

#endif

        i_layer = rcfd_get_current_layer(handle);

        // account for BC
        {
            int     int_cell_count  = rcfd_get_int_cell_count(handle, i_layer);
            double  global_timestep = rcfd_get_global_timestep(handle);
            double  steel_density   = rcfd_get_phase_density(handle, steel);
            double  *cell_volume    = rcfd_get_cell_volume      (handle, i_layer); // [i_cell]
            double  **cell_center   = rcfd_get_cell_center(handle, i_layer);
            double  **steel_data    = rcfd_get_cell_data(handle, i_layer, steel);

            //inflow
            {
                local_inflow_volume = 0.0;

                // set concentrations, local_inflow_volume
                for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                    radius = sqrt(cell_center[i_cell][0] * cell_center[i_cell][0] + cell_center[i_cell][2] * cell_center[i_cell][2]);

                    if((radius < _SEN_radius) && (cell_center[i_cell][1] > _y_top)){

                        steel_data[i_cell][c_new_steel] =   1.0;

                    }

                    local_inflow_volume += cell_volume[i_cell];
                }

                global_inflow_volume = PRF_GRSUM1(local_inflow_volume);

                if(global_inflow_volume > 0.0){

                    local_inflow_volume_share = local_inflow_volume / global_inflow_volume;

                    rcfd_set_balance_mass_source_one(handle, steel, c_new_steel, _though_flow * local_inflow_volume_share * global_timestep * 1.0);
                }
            }

            // outflow
            {
                for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                    if(cell_center[i_cell][1] < _y_bottom){

                        local_mass = cell_volume[i_cell] * steel_density;

                        rcfd_modify_balance_mass_source_one(handle, steel, c_new_steel, -steel_data[i_cell][c_new_steel] * local_mass);

                        steel_data[i_cell][c_low_diff] = 0.0;
                    }
                }
            }

        }

#if 0
        if(Solver_Dict.verbose){

            Message0("\n\nuser_access_data_after_swap");
        }
#endif
#endif
    }

    void user_post(void *handle)
    {
#if RP_NODE

#if 1   /* local vars */

        int     i_layer, i_phase, i_region, i_cell, i_thread, i_UDMI, i_fluent_cell, i_data, i_dim;

        double  mass[_number_of_regions], local_mass, x[3];

        double  mean_conc[_number_of_regions][_number_of_data_names], mean_conc_fluc[_number_of_regions][_number_of_data_names];

        Domain  *d = Get_Domain(1);

        Thread  *t;

        FILE    *f_out = NULL;

        int int_cell_count, phase_data_count;

        double  steel_density;
        double  *cell_volume;
        double  **cell_center;
        double  **steel_data;
#endif

        i_layer = 0;

        i_phase = steel;

        int_cell_count  = rcfd_get_int_cell_count   (handle, i_layer);
        phase_data_count= rcfd_get_phase_data_count (handle, i_phase);

        steel_density   = rcfd_get_phase_density    (handle, i_phase);
        cell_volume     = rcfd_get_cell_volume      (handle, i_layer);
        cell_center     = rcfd_get_cell_center      (handle, i_layer);
        steel_data      = rcfd_get_cell_data        (handle, i_layer, i_phase);

        // 1. initialize local vars
        {
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                mass[i_region] = 0.0;

                for(i_data = 0; i_data < phase_data_count; ++i_data){

                    mean_conc[i_region][i_data] = 0.0;

                    mean_conc_fluc[i_region][i_data] = 0.0;
                }
            }
        }

        // 2. calculate mass, mean_conc per region
        {
            // accumulate mass, mean_conc
            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                for(i_dim = 0; i_dim < 3; ++i_dim){

                    x[i_dim] = cell_center[i_cell][i_dim];
                }

                i_region = get_region_id(x);

                if(valid_region(i_region)){

                    local_mass = cell_volume[i_cell] * steel_density;

                    mass[i_region] += local_mass;

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        mean_conc[i_region][i_data] += steel_data[i_cell][i_data] * local_mass;
                    }
                }

            }

            // global sum
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                mass[i_region] = PRF_GRSUM1(mass[i_region]);

                for(i_data = 0; i_data < phase_data_count; ++i_data){

                    mean_conc[i_region][i_data] = PRF_GRSUM1(mean_conc[i_region][i_data]);
                }
            }

            // mean conc
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                if(mass[i_region] >= 0.0){

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        mean_conc[i_region][i_data] /= mass[i_region];
                    }
                }
            }

        }

        // 3. calculate mean_conc_fluc per region
        {
            // accumulate mean_conc_fluc
            for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

                for(i_dim = 0; i_dim < 3; ++i_dim){

                    x[i_dim] = cell_center[i_cell][i_dim];
                }

                i_region = get_region_id(x);

                if(valid_region(i_region)){

                    local_mass = cell_volume[i_cell] * steel_density;

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        mean_conc_fluc[i_region][i_data] += fabs(steel_data[i_cell][i_data] - mean_conc[i_region][i_data]) * local_mass;
                    }
                }

            }

            // global sum
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                for(i_data = 0; i_data < phase_data_count; ++i_data){

                    mean_conc_fluc[i_region][i_data] = PRF_GRSUM1(mean_conc_fluc[i_region][i_data]);
                }
            }

            // mean conc_fluc
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                if(mass[i_region] >= 0.0){

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        mean_conc_fluc[i_region][i_data] /= mass[i_region];
                    }
                }
            }

        }

        // 4. node-0 writes monitor
        {
            if(myid == 0){

                if(_monitor_file_initialized == 0){

                    f_out = fopen(_monitor_file_name, "w");

                    _monitor_file_initialized = 1;
                }
                else{

                    f_out = fopen(_monitor_file_name, "a");
                }

                if(!f_out){

                    Message("\nERROR user_post: Could not open %s", _monitor_file_name);

                    return;
                }

                fprintf(f_out, "%e ", rcfd_get_time(handle));

                for(i_region = 0; i_region < _number_of_regions; i_region++){

                    for(i_data = 0; i_data < phase_data_count; ++i_data){

                        fprintf(f_out, "%e %e ", mean_conc[i_region][i_data], mean_conc_fluc[i_region][i_data]);
                    }
                }

                fprintf(f_out, "\n");

                fclose(f_out);
            }
        }

        // 5. nodes write species conc to UDMI
        {

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_UDMI = 0;     /* start index */

                i_phase = steel;

                for(i_data = 0; i_data < phase_data_count; ++i_data){

                    C_UDMI(i_fluent_cell, t, (i_UDMI + i_data)) = steel_data[i_cell][i_data];
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }

#if 0
        if(Solver_Dict.verbose){

            Message0("\n\nuser_post");
        }
#endif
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
        REGISTER_RCFD_UDF( user_init_Data );
        REGISTER_RCFD_UDF( user_access_data_after_swap );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
