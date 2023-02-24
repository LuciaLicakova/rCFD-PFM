#ifndef RCFD_USER
#define RCFD_USER

#include "rCFD_types.h"
#include "rCFD_globals.h"
#include "rCFD_defaults.h"
#include "rCFD_macros.h"
#include "rCFD_layer.h"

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
            c_low_diff,
            c_high_diff,
            c_low_drift,
            c_high_drift,
            _number_of_data_names
        };

        #define _low_diff               1.0e-2
        #define _high_diff              1.0e-1

        #define _low_drift_velocity     1.0e-3
        #define _high_drift_velocity    1.0e-1

        #define _z_dir                  2

        #define     _x_side             0.5
        #define     _y_top              -0.15
        #define     _y_bottom           -1.8

        #define     _number_of_regions  4

        #define     _SEN_radius         0.06

        #define     _monitor_file_name  "CFD_ref_monitor.out"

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

    void user_set_Solver_Dict(void)
    {
        Solver_Dict.global_time_step =                     0.01;    // 0.01 or 0.015

        Solver_Dict.time_steps_per_monitoring_interval =   15;

        Solver_Dict.number_of_frames =                     100;     // monitor: 100, run: 100

        Solver_Dict.local_diff_on =                        1;

        Solver_Dict.face_swap_max_loops =                  10;

        Solver_Dict.data_drifting_on =                     1;

        Solver_Dict.control_conc_sum_on =                  0;       // since old steel is not explicitly tracked


#if 0   // batch mode

        Solver_Dict.verbose =                              no_verbose;

        Solver_Dict.number_of_runs =                       100;
#endif

    }

    void user_set_Phase_Dict(void)
    {
#if RP_NODE

        Phase_Dict[steel].number_of_data = 4;

        Phase_Dict[steel].density = 7000.0;
#endif
    }

    void user_set_Tracer_Dict(void)
    {
#if RP_NODE
        Tracer_Dict.format = guide_by_value_format;

        Tracer_Dict.conservative_cross_partition_shifts_on = 1;
#endif
    }

    void user_set_Rec_Dict(void)
    {
        Rec_Dict.format = off_diagonal_band_format;

        Rec_Dict.off_diagonal_band_width = 20;
    }

    void user_set_Data_Dict(void)
    {
#if RP_NODE
        int i_phase, i_data;

        i_phase = steel;

        loop_data{

            Data_Dict[i_phase][i_data].type = concentration_data;

            if(i_data == c_low_diff){

                Data_Dict[i_phase][i_data].drifting_data = 0;

                Data_Dict[i_phase][i_data].face_swap_diffusion = _low_diff;
            }
            else if(i_data == c_high_diff){

                Data_Dict[i_phase][i_data].drifting_data = 0;

                Data_Dict[i_phase][i_data].face_swap_diffusion = _high_diff;
            }
            else if(i_data == c_low_drift){

                Data_Dict[i_phase][i_data].drifting_data = 1;

                Data_Dict[i_phase][i_data].drift_velocity[_z_dir] = _low_drift_velocity;

                Data_Dict[i_phase][i_data].face_swap_diffusion = _low_diff;
            }
            else if(i_data == c_high_drift){

                Data_Dict[i_phase][i_data].drifting_data = 1;

                Data_Dict[i_phase][i_data].drift_velocity[_z_dir] = _high_drift_velocity;

                Data_Dict[i_phase][i_data].face_swap_diffusion = _low_diff;
            }
            else{

                // void
            }
        }

#endif
    }

#endif

    /* user initialization */
    /*************************************************************************************/

#if 1

    void user_pre_proc(void)
    {
#if RP_NODE

#if 1
        int i_phase, i_fluent_cell, i_cell, i_thread, i_UDMI, i_layer;

        Domain  *d=Get_Domain(1);

        Thread  *t;
#endif

        i_layer = 0;

        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

            i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(t)];

            i_cell = Fluent_Topo.global_cell_id[i_thread][i_fluent_cell];

            i_UDMI = 0;     /* start index */

            loop_phases{

                C_UDMI(i_fluent_cell, t, i_UDMI) = _C.crossing_time[i_phase][i_cell];

                C_UDMI(i_fluent_cell, t, (i_UDMI+1)) = _C.average_velocity[i_phase][i_cell];

                i_UDMI += 2;
            }

        }end_c_loop_int(i_fluent_cell, t)}}
#endif
    }

    void user_init_Data(const short i_layer)
    {
#if RP_NODE

#if 1   // local vars

        int     i_cell;

        double  radius;
#endif

        // initialize data fields
        loop_int_cells{

            radius = sqrt(_C.x[i_cell][0] * _C.x[i_cell][0] + _C.x[i_cell][2] * _C.x[i_cell][2]);

            if((radius < _SEN_radius) && (_C.x[i_cell][1] > _y_top)){

                _C.data[steel][i_cell][c_low_diff] =    1.0;
                _C.data[steel][i_cell][c_high_diff] =   1.0;
                _C.data[steel][i_cell][c_low_drift] =   1.0;
                _C.data[steel][i_cell][c_high_drift] =  1.0;

            }
            else{

                _C.data[steel][i_cell][c_low_diff] =    0.0;
                _C.data[steel][i_cell][c_high_diff] =   0.0;
                _C.data[steel][i_cell][c_low_drift] =   0.0;
                _C.data[steel][i_cell][c_high_drift] =  0.0;
            }

        }

        Message0("\n\n...user_init_Data\n");
#endif
    }

#endif

    /* user data access */
    /*************************************************************************************/

#if 1

    void user_access_data_after_swap(const short i_phase)
    {
#if RP_NODE

#if 1	// local vars

    int		i_layer, i_cell;

    double	radius, local_mass, local_inflow_volume, global_inflow_volume, local_inflow_volume_share;

#endif

        i_layer = Solver.current_layer;

        // account for BC
        {
            //inflow
            {
                local_inflow_volume = 0.0;

                // set concentrations, local_inflow_volume
                loop_int_cells{

                    radius = sqrt(_C.x[i_cell][0] * _C.x[i_cell][0] + _C.x[i_cell][2] * _C.x[i_cell][2]);

                    if((radius < _SEN_radius) && (_C.x[i_cell][1] > _y_top)){

                        _C.data[steel][i_cell][c_low_diff] = 	1.0;
                        _C.data[steel][i_cell][c_high_diff] = 	1.0;
                        _C.data[steel][i_cell][c_low_drift] = 	1.0;
                        _C.data[steel][i_cell][c_high_drift] = 	1.0;

                    }

                    local_inflow_volume += _C.volume[i_cell];
                }

                global_inflow_volume = PRF_GRSUM1(local_inflow_volume);

                if(global_inflow_volume > 0.0){

                    local_inflow_volume_share = local_inflow_volume / global_inflow_volume;

                    Balance[steel][c_low_diff].mass_source = 	_though_flow * local_inflow_volume_share * Solver_Dict.global_time_step * 1.0;
                    Balance[steel][c_high_diff].mass_source = 	_though_flow * local_inflow_volume_share * Solver_Dict.global_time_step * 1.0;
                    Balance[steel][c_low_drift].mass_source = 	_though_flow * local_inflow_volume_share * Solver_Dict.global_time_step * 1.0;
                    Balance[steel][c_high_drift].mass_source = 	_though_flow * local_inflow_volume_share * Solver_Dict.global_time_step * 1.0;
                }
            }

            // outflow
            {

                loop_int_cells{

                    if(_C.x[i_cell][1] < _y_bottom){

                        local_mass = _C.volume[i_cell] * Phase_Dict[steel].density;

                        Balance[steel][c_low_diff].mass_source -=   _C.data[steel][i_cell][c_low_diff] * local_mass;
                        Balance[steel][c_high_diff].mass_source -=  _C.data[steel][i_cell][c_high_diff] * local_mass;
                        Balance[steel][c_low_drift].mass_source -=  _C.data[steel][i_cell][c_low_drift] * local_mass;
                        Balance[steel][c_high_drift].mass_source -= _C.data[steel][i_cell][c_high_drift] * local_mass;

                        _C.data[steel][i_cell][c_low_diff] = 	0.0;
                        _C.data[steel][i_cell][c_high_diff] = 	0.0;
                        _C.data[steel][i_cell][c_low_drift] = 	0.0;
                        _C.data[steel][i_cell][c_high_drift] = 	0.0;

                    }
                }
            }
        }


        // explore changing diffusivity
        if(0==1){

            if((Solver.global_run_counter % 2) == 0){

                Data_Dict[steel][c_low_diff].face_swap_diffusion = 1.;
            }
            else{

                Data_Dict[steel][c_low_diff].face_swap_diffusion = -1.;
            }

        }

        if(Solver_Dict.verbose){

            Message0("\n\nuser_access_data_after_swap");
        }

#endif
    }

    void user_post()
    {
#if RP_NODE

#if 1   /* local vars */

        int 	i_layer, i_phase, i_region, i_cell, i_thread, i_UDMI, i_fluent_cell, i_data, i_dim;

        double	mass[_number_of_regions], local_mass, x[3];

        double	mean_conc[_number_of_regions][_number_of_data_names], mean_conc_fluc[_number_of_regions][_number_of_data_names];

        Domain  *d = Get_Domain(1);

        Thread  *t;

        FILE	*f_out = NULL;
#endif

        i_layer = 0;

        i_phase = steel;

        // 1. initialize local vars
        {
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                mass[i_region] = 0.0;

                loop_data{

                    mean_conc[i_region][i_data] = 0.0;

                    mean_conc_fluc[i_region][i_data] = 0.0;
                }
            }
        }

        // 2. calculate mass, mean_conc per region
        {
            // accumulate mass, mean_conc
            loop_int_cells{

                loop_dim{

                    x[i_dim] = _C.x[i_cell][i_dim];
                }

                i_region = get_region_id(x);

                if(valid_region(i_region)){

                    local_mass = _C.volume[i_cell] * Phase_Dict[steel].density;

                    mass[i_region] += local_mass;

                    loop_data{

                        mean_conc[i_region][i_data] += _C.data[steel][i_cell][i_data] * local_mass;
                    }
                }

            }

            // global sum
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                mass[i_region] = PRF_GRSUM1(mass[i_region]);

                loop_data{

                    mean_conc[i_region][i_data] = PRF_GRSUM1(mean_conc[i_region][i_data]);
                }
            }

            // mean conc
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                if(mass[i_region] >= 0.0){

                    loop_data{

                        mean_conc[i_region][i_data] /= mass[i_region];
                    }
                }
            }

        }

        // 3. calculate mean_conc_fluc per region
        {
            // accumulate mean_conc_fluc
            loop_int_cells{

                loop_dim{

                    x[i_dim] = _C.x[i_cell][i_dim];
                }

                i_region = get_region_id(x);

                if(valid_region(i_region)){

                    local_mass = _C.volume[i_cell] * Phase_Dict[steel].density;

                    loop_data{


                        mean_conc_fluc[i_region][i_data] += fabs(_C.data[steel][i_cell][i_data] - mean_conc[i_region][i_data]) * local_mass;
                    }
                }

            }

            // global sum
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                loop_data{

                    mean_conc_fluc[i_region][i_data] = PRF_GRSUM1(mean_conc_fluc[i_region][i_data]);
                }
            }

            // mean conc_fluc
            for(i_region = 0; i_region < _number_of_regions; i_region++){

                if(mass[i_region] >= 0.0){

                    loop_data{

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

                fprintf(f_out, "%e ", Solver.global_time);

                for(i_region = 0; i_region < _number_of_regions; i_region++){

                    loop_data{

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

                i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo.global_cell_id[i_thread][i_fluent_cell];

                i_UDMI = 0;     /* start index */

                i_phase = steel;

                loop_data{

                    C_UDMI(i_fluent_cell, t, (i_UDMI + i_data)) = _C.data[_i_data];
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }

        if(Solver_Dict.verbose){

            Message0("\n\nuser_post");
        }

#endif
    }


#endif

    /* register user functions */
    /*************************************************************************************/

    void user_register_functions()
    {
        REGISTER_RCFD_UDF( user_set_Solver_Dict );
        REGISTER_RCFD_UDF( user_set_Phase_Dict );
        REGISTER_RCFD_UDF( user_set_Tracer_Dict );
        REGISTER_RCFD_UDF( user_set_Rec_Dict );
        REGISTER_RCFD_UDF( user_set_Data_Dict );
        REGISTER_RCFD_UDF( user_pre_proc );
        REGISTER_RCFD_UDF( user_init_Data );
        REGISTER_RCFD_UDF( user_access_data_after_swap );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
