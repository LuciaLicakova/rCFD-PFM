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
    void user_set_File_Dict(void)
    {
        File_Dict.Jump_filename = "./data/rec/jump";
    }

    void user_set_Solver_Dict(void)
    {
        Solver_Dict.verbose =                              high_verbose;

        Solver_Dict.number_of_phases =                     2;

        Solver_Dict.number_of_layers =                     1;

        Solver_Dict.max_number_of_cells_per_time_step =    5;

        Solver_Dict.global_time_step =                     2.0 * 5.0e-3;

        Solver_Dict.time_steps_per_monitoring_interval =   2;

        Solver_Dict.number_of_frames =                     (300 / 2);

        Solver_Dict.number_of_runs =                       1;

        Solver_Dict.max_fill_loops =                       5;

        Solver_Dict.data_drifting_on =                     1;

        Solver_Dict.number_of_drift_loops =                1;

        Solver_Dict.face_swap_diffusion_on =               0;
    }

    void user_set_Phase_Dict(void)
    {
#if RP_NODE
        int i_phase;

        loop_phases{

            if(i_phase == ph_gas){

                Phase_Dict[i_phase].number_of_data = 0;

                Phase_Dict[i_phase].time_step = Solver_Dict.global_time_step;

                Phase_Dict[i_phase].density = 1.0;

                Phase_Dict[i_phase].vof_max = 1.0;
            }

            if(i_phase == ph_solid){

                Phase_Dict[i_phase].number_of_data = 2;

                Phase_Dict[i_phase].time_step = Solver_Dict.global_time_step;

                Phase_Dict[i_phase].density = 1450.0;
                
                Phase_Dict[i_phase].d32_diam = _diam_23;

                Phase_Dict[i_phase].vof_max = 0.65;

                Phase_Dict[i_phase].hindered_drift_on = 1;
                
                Phase_Dict[i_phase].drift_control_conc_sum_on = 1;

                Phase_Dict[i_phase].local_drift_on = 1;
            }
        }
#endif
    }

    void user_set_Rec_Dict(void)
    {
        Rec_Dict.format = quarter_jumps_format;
    }

    void user_set_Data_Dict(void)
    {
#if RP_NODE
        int i_phase, i_data;

        i_phase = ph_solid;
        
        i_data = c_r1;
        {
            Data_Dict[i_phase][i_data].type = concentration_data;
            
            Data_Dict[i_phase][i_data].d1_diam = _diam_1;           

            Data_Dict[i_phase][i_data].drifting_data = 1;

            Data_Dict[i_phase][i_data].drift_velocity[1] = - _k_diam * (Data_Dict[i_phase][i_data].d1_diam - Phase_Dict[i_phase].d32_diam);
        }

        i_data = c_r2;
        {
            Data_Dict[i_phase][i_data].type = concentration_data;

            Data_Dict[i_phase][i_data].d1_diam = _diam_2;                       

            Data_Dict[i_phase][i_data].drifting_data = 1;

            Data_Dict[i_phase][i_data].drift_velocity[1] = - _k_diam * (Data_Dict[i_phase][i_data].d1_diam - Phase_Dict[i_phase].d32_diam);
        }
#endif
    }

#endif

    /* user init */
    /*************************************************************************************/

#if 1

    void user_init_Data(const short i_layer)
    {
#if RP_NODE

        int     i_phase, i_cell, i_data;

        loop_cells{

            i_phase = ph_solid;
            
            i_data = c_r1;

            _C.data[_i_data] = _m_diam_1;
            
            i_data = c_r2;

            _C.data[_i_data] = _m_diam_2;
        }

        Message0("\n\n...user_init_Data\n");
#endif
    }

#endif

    /* user accesses Data */
    /*************************************************************************************/

#if 1

    void user_post()
    {
#if RP_NODE

#if 1   /* local vars */
        int     i_layer, i_phase, i_cell, i_data, i_frame, i_bin;
        
        double  vol_small, vol_large, vf_all_ref;

        double  mass_of_large_part = 0.0, y_mean_of_large_part = 0.0, mass_of_large_part_ref = 0.0, y_mean_of_large_part_ref = 0.0;

        double  mass_of_small_part = 0.0, y_mean_of_small_part = 0.0, mass_of_small_part_ref = 0.0, y_mean_of_small_part_ref = 0.0;

        double  mass_of_part = 0.0, y_mean_of_part = 0.0, mass_of_part_ref = 0.0, y_mean_of_part_ref = 0.0;

        double  *number_count_large_ref = NULL, *number_count_small_ref = NULL, *vf_large_ref = NULL, *vf_small_ref = NULL;
        
        double  bin_width, bin_y_coord;
        
        double  *bin_CFD_large = NULL, *bin_CFD_small = NULL, *bin_rCFD_vof = NULL, *bin_rCFD_large = NULL, *bin_rCFD_small = NULL;

        Domain  *d=Get_Domain(1);

        Thread  *t = NULL, *t_mix = NULL, *t_gas = NULL;
#endif

        i_layer = 0;

        if(Solver.current_layer > 0){

            layer_map_from_to(Solver.current_layer, i_layer);
        }

        // 1. eval. rCFD volume fractions
        {           
            number_count_small_ref = (double*)malloc(_Cell_Dict.number_of_int_cells * sizeof(double));
            number_count_large_ref = (double*)malloc(_Cell_Dict.number_of_int_cells * sizeof(double));
            
            vf_small_ref = (double*)malloc(_Cell_Dict.number_of_int_cells * sizeof(double));
            vf_large_ref = (double*)malloc(_Cell_Dict.number_of_int_cells * sizeof(double));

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
            loop_int_cells{
                
                i_frame = Rec.global_frame[_C.island_id[i_cell]];
                
                i_phase = ph_solid;

                vol_large = number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 * M_PI / 6.0;

                vol_small = number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2 * M_PI / 6.0;
                
                if((vol_small + vol_large) < (_C.volume[i_cell] * Phase_Dict[i_phase].vof_max)){
                    
                    vf_all_ref = (vol_small + vol_large) / _C.volume[i_cell];
                }
                else{
                    
                    vf_all_ref = Phase_Dict[i_phase].vof_max;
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
            loop_int_cells{

                C_UDMI(i_cell, t_mix, c_vf_small_ref) = vf_small_ref[i_cell];

                C_UDMI(i_cell, t_mix, c_vf_large_ref) = vf_large_ref[i_cell];
            }

            // write rCFD volume fractions to UDMI
            loop_int_cells{

                i_phase = ph_solid;
                
                i_frame = Rec.global_frame[_C.island_id[i_cell]];
                
                C_UDMI(i_cell, t_mix, c_vof) = _C.vof[_i_vof];
                
                i_data = c_r2;

                C_UDMI(i_cell, t_mix, c_vf_small) = _C.data[_i_data] * _C.vof[_i_vof];
                
                i_data = c_r1;

                C_UDMI(i_cell, t_mix, c_vf_large) = _C.data[_i_data] * _C.vof[_i_vof];
            }
            
        }

        /* 2. eval y_mean_large/small (rCFD data) */
        {
            /* rCFD data */
            {
                i_phase = ph_solid;

                loop_int_cells{

                    i_frame = Rec.global_frame[_C.island_id[i_cell]];

                    i_data = c_r1;

                    mass_of_large_part += _C.data[_i_data] * _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density;

                    y_mean_of_large_part += _C.x[i_cell][1] * _C.data[_i_data] * _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density;

                    i_data = c_r2;

                    mass_of_small_part += _C.data[_i_data] * _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density;

                    y_mean_of_small_part += _C.x[i_cell][1] * _C.data[_i_data] * _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density;

                    mass_of_part += _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density;

                    y_mean_of_part += _C.x[i_cell][1] * _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density;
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
                loop_int_cells{

                    mass_of_large_part_ref += number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 * M_PI / 6.0 * Phase_Dict[i_phase].density;

                    y_mean_of_large_part_ref += _C.x[i_cell][1] * number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 * M_PI / 6.0 * Phase_Dict[i_phase].density;


                    mass_of_small_part_ref += number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2 * M_PI / 6.0 * Phase_Dict[i_phase].density;

                    y_mean_of_small_part_ref += _C.x[i_cell][1] * number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2 * M_PI / 6.0 * Phase_Dict[i_phase].density;


                    mass_of_part_ref += M_PI / 6.0 * Phase_Dict[i_phase].density *

                        (number_count_large_ref[i_cell] * _diam_1 * _diam_1 * _diam_1 + number_count_small_ref[i_cell] * _diam_2 * _diam_2 * _diam_2);

                    y_mean_of_part_ref += _C.x[i_cell][1] *  M_PI / 6.0 * Phase_Dict[i_phase].density *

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

            fprintf(f_out, "%e %e %e %e %e %e %e %e %e %e %e\n", Solver.global_time,

                y_mean_of_part, y_mean_of_large_part, y_mean_of_small_part,

                y_mean_of_part_ref, y_mean_of_large_part_ref, y_mean_of_small_part_ref,

                mass_of_part_ref, mass_of_large_part_ref, mass_of_small_part_ref, mass_of_part);

            fclose(f_out);
        }

        /* 4. average in between 4s and 5s (based on UDMI values) */
        {
            if((Solver.global_time > 4.0) && (Solver.global_time < 5.0)){

                loop_int_cells{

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
                loop_int_cells{
                    
                    if((_C.x[i_cell][0] > 0.09) && (_C.x[i_cell][0] < 0.11)){
                    
                        i_bin = (int) floor((_C.x[i_cell][1] - _y_min) / (_y_max - _y_min) * (double) _number_of_bins);
                        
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

    void user_register_functions()
    {
        REGISTER_RCFD_UDF( user_set_File_Dict );
        REGISTER_RCFD_UDF( user_set_Solver_Dict );
        REGISTER_RCFD_UDF( user_set_Phase_Dict );
        REGISTER_RCFD_UDF( user_set_Rec_Dict );
        REGISTER_RCFD_UDF( user_set_Data_Dict );
        REGISTER_RCFD_UDF( user_init_Data );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
