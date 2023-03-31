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

    #define     _diam_23    (2.0 * 0.001142)
    
    #define     _k_diam     0.5
    
    #define     _number_of_particle_fractions   5
    
    #define     _diam_1     (3./2. * _diam_23)
    #define     _diam_2     (5./4. * _diam_23)
    #define     _diam_3     _diam_23
    #define     _diam_4     (7./8. * _diam_23)
    #define     _diam_5     (3./4. * _diam_23)
    
    #define     _mf_diam_1  0.1
    #define     _mf_diam_2  0.15
    #define     _mf_diam_3  0.445
    #define     _mf_diam_4  0.205
    #define     _mf_diam_5  0.1

    #define     loop_diam   for(i_diam = 0; i_diam < _number_of_particle_fractions; i_diam ++)
    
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
        c_r1,   // r1 = 0.002284 (y-neg drift)
        c_r2,   // r2 = 0.001713
        c_r3,   // r3 = 0.001142 (y-pos drift)
        c_r4,   // r4 = 0.0008565 
        c_r5,   // r5 = 0.000571 (y-pos drift)
        
        number_of_phase1_data_names
    };

    enum{
        c_vf_diam_1,
        c_vf_diam_2,
        c_vf_diam_3,
        c_vf_diam_4,
        c_vf_diam_5,

        c_vf_diam_1_ref,
        c_vf_diam_2_ref,
        c_vf_diam_3_ref,
        c_vf_diam_4_ref,
        c_vf_diam_5_ref,

        c_vof_ref,
        
        c_vf_diam_1_av,
        c_vf_diam_2_av,
        c_vf_diam_3_av,
        c_vf_diam_4_av,
        c_vf_diam_5_av,

        c_vf_diam_1_ref_av,
        c_vf_diam_2_ref_av,
        c_vf_diam_3_ref_av,
        c_vf_diam_4_ref_av,
        c_vf_diam_5_ref_av,

        number_of_UDMI_names
    };

    #define     _number_of_bins     25
    
    #define     _y_min      0.00
    #define     _y_max      0.25
    
    #define     _y_bottom   0.06

    
#if RP_NODE
    
    static  double  part_diam[5];   // set by rCFD_user_init_Data

    static  int     average_counter = 0;

#endif

    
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
        
        Solver_Dict.vof_cutoff_limit =                     1.0e-6;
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

                Phase_Dict[i_phase].number_of_data = 5;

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
        
        i_data = c_r3;
        {
            Data_Dict[i_phase][i_data].type = concentration_data;

            Data_Dict[i_phase][i_data].d1_diam = _diam_3;                       

            Data_Dict[i_phase][i_data].drifting_data = 0;   // d23_bulk diameter
        }
        
        i_data = c_r4;
        {
            Data_Dict[i_phase][i_data].type = concentration_data;

            Data_Dict[i_phase][i_data].d1_diam = _diam_4;                       

            Data_Dict[i_phase][i_data].drifting_data = 1;

            Data_Dict[i_phase][i_data].drift_velocity[1] =  - _k_diam * (Data_Dict[i_phase][i_data].d1_diam - Phase_Dict[i_phase].d32_diam);
        }
        
        i_data = c_r5;
        {
            Data_Dict[i_phase][i_data].type = concentration_data;

            Data_Dict[i_phase][i_data].d1_diam = _diam_5;                       

            Data_Dict[i_phase][i_data].drifting_data = 1;

            Data_Dict[i_phase][i_data].drift_velocity[1] =  - _k_diam * (Data_Dict[i_phase][i_data].d1_diam - Phase_Dict[i_phase].d32_diam);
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

        int     i_cell, i_phase, i_data;

        i_phase = ph_solid;
        
        loop_cells{

            i_data = c_r1;

            _C.data[_i_data] = _mf_diam_1;
            
            i_data = c_r2;

            _C.data[_i_data] = _mf_diam_2;

            i_data = c_r3;

            _C.data[_i_data] = _mf_diam_3;

            i_data = c_r4;

            _C.data[_i_data] = _mf_diam_4;

            i_data = c_r5;

            _C.data[_i_data] = _mf_diam_5;
        }
        
        part_diam[0] = _diam_1;
        part_diam[1] = _diam_2;
        part_diam[2] = _diam_3;
        part_diam[3] = _diam_4;
        part_diam[4] = _diam_5;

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
        int     i_layer, i_phase, i_cell, i_data, i_frame, i_diam;
        
        int     number_count_ref_all; 
        
        int     **number_count_ref = NULL;
        
        double  vol_part_ref_all, vf_all_ref, vol_part;
        
        double  vol_bottom, vol_top, vol_bottom_ref, vol_top_ref;
        
        double  *vol_bottom_diam = NULL, *vol_top_diam = NULL, *vol_bottom_diam_ref = NULL, *vol_top_diam_ref = NULL;
        
        double  *mf_bottom_diam = NULL, *mf_top_diam = NULL, *mf_bottom_diam_ref = NULL, *mf_top_diam_ref = NULL;

        Domain  *d = Get_Domain(1);

        Thread  *t = NULL, *t_gas = NULL, *t_solid = NULL, *t_mix = NULL;
#endif

        i_layer = 0;

        if(Solver.current_layer > 0){

            layer_map_from_to(Solver.current_layer, i_layer);
        }
        
        i_phase = ph_solid;
        
        // get number_count_ref[i_diam]
        {
            number_count_ref = (int**)malloc(_number_of_particle_fractions * sizeof(int*));
            
            loop_diam{
                
                number_count_ref[i_diam] = (int*)malloc(_Cell_Dict.number_of_int_cells * sizeof(int));
                
                loop_int_cells{
                    
                    number_count_ref[i_diam][i_cell] = 0;
                }
            }

            // get particle counts from ip files, set t_mix, t_gas
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){

                t_mix = t;

                t_gas = THREAD_SUB_THREAD(t, 0);

                t_solid = THREAD_SUB_THREAD(t, 1);

                begin_c_loop_int(i_cell, t){

                    number_count_ref[0][i_cell] = C_U(i_cell, t_gas);   // ... from ip file

                    number_count_ref[1][i_cell] = C_V(i_cell, t_gas);

                    number_count_ref[2][i_cell] = C_W(i_cell, t_gas);

                    number_count_ref[3][i_cell] = C_U(i_cell, t_solid);

                    number_count_ref[4][i_cell] = C_V(i_cell, t_solid);
                    
                }end_c_loop_int(i_cell, t)
            }}          
        }
        
        // set UDMI(vf_diam_ref)
        {
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                number_count_ref_all = 0;
                
                vol_part_ref_all = 0.0;
                
                loop_diam{
                    
                    number_count_ref_all += number_count_ref[i_diam][i_cell];
                    
                    vol_part_ref_all += (double)number_count_ref[i_diam][i_cell] * 
                    
                        part_diam[i_diam] * part_diam[i_diam] * part_diam[i_diam] * M_PI / 6.0;
                }
                
                if(vol_part_ref_all < (_C.volume[i_cell] * Phase_Dict[i_phase].vof_max)){
                    
                    vf_all_ref = vol_part_ref_all / _C.volume[i_cell];
                }
                else{
                    
                    vf_all_ref = Phase_Dict[i_phase].vof_max;
                }           
                
                C_UDMI(i_cell, t, c_vof_ref) = vf_all_ref;
                
                if(number_count_ref_all > 0){
                    
                    loop_diam{
                        
                        vol_part = (double)number_count_ref[i_diam][i_cell] * 
                        
                            part_diam[i_diam] * part_diam[i_diam] * part_diam[i_diam] * M_PI / 6.0;
                        
                        C_UDMI(i_cell, t, (c_vf_diam_1_ref + i_diam)) = vol_part / vol_part_ref_all * vf_all_ref;
                    }
                }
                else{
                    
                    loop_diam{
                        
                        C_UDMI(i_cell, t, (c_vf_diam_1_ref + i_diam)) = 0.0;
                    }
                }

            }end_c_loop_int(i_cell, t)}}                        
        }
        
        // set UDMI(vf_diam)
        {
            i_frame = Rec.global_frame[_C.island_id[i_cell]];
            
            i_phase = ph_solid;
            
            loop_int_cells{
                
                loop_data{
                    
                    C_UDMI(i_cell, t_mix, (c_vf_diam_1 + i_data)) = _C.data[_i_data] * _C.vof[_i_vof];
                }
            }
        }
        
        // set UDMI(vf_diam_av), UDMI(vf_diam_ref_av)
        {
            if((Solver.global_time > 4.0) && (Solver.global_time < 5.0)){

                loop_int_cells{

                    loop_diam{
                        
                        C_UDMI(i_cell, t_mix, (c_vf_diam_1_av + i_diam)) = 
                        
                            (double)average_counter * C_UDMI(i_cell, t_mix, (c_vf_diam_1_av + i_diam)) + 
                            
                            C_UDMI(i_cell, t_mix, (c_vf_diam_1 + i_diam));
                        
                        C_UDMI(i_cell, t_mix, (c_vf_diam_1_av + i_diam)) /= (double)(average_counter + 1);
                        
                        
                        C_UDMI(i_cell, t_mix, (c_vf_diam_1_ref_av + i_diam)) = 
                        
                            (double)average_counter * C_UDMI(i_cell, t_mix, (c_vf_diam_1_ref_av + i_diam)) + 
                            
                            C_UDMI(i_cell, t_mix, (c_vf_diam_1_ref + i_diam));
                        
                        C_UDMI(i_cell, t_mix, (c_vf_diam_1_ref_av + i_diam)) /= (double)(average_counter + 1);
                    }
                }

                average_counter++;
            }
            else{
                
                loop_int_cells{

                    loop_diam{
                        
                        C_UDMI(i_cell, t_mix, (c_vf_diam_1_av + i_diam)) = 0.0;
                        
                        C_UDMI(i_cell, t_mix, (c_vf_diam_1_ref_av + i_diam)) = 0.0;
                    }
                }
            }
            
        }
        
        // write vertical profiles
        {
            // TODO
        }
        
        // write bottom/top psd
        {
            // bottom / top masses (rCFD, ref)
            {
                // initializations
                {
                    vol_bottom      = 0.0;              
                    vol_top         = 0.0;
                    
                    vol_bottom_ref  = 0.0;              
                    vol_top_ref     = 0.0;
                    
                    vol_bottom_diam =       (double*)malloc( _number_of_particle_fractions * sizeof(double));
                    vol_bottom_diam_ref =   (double*)malloc( _number_of_particle_fractions * sizeof(double));
                    vol_top_diam =          (double*)malloc( _number_of_particle_fractions * sizeof(double));
                    vol_top_diam_ref =      (double*)malloc( _number_of_particle_fractions * sizeof(double));
                    
                    loop_diam{
                        
                        vol_bottom_diam[i_diam] =       0.0;
                        vol_bottom_diam_ref[i_diam] =   0.0;
                        vol_top_diam[i_diam] =          0.0;
                        vol_top_diam_ref[i_diam] =      0.0;
                    }
                }
                
                loop_int_cells{
                    
                    if(_C.x[i_cell][1] < _y_bottom){
                        
                        // rCFD
                        vol_bottom += _C.vof[_i_vof] * _C.volume[i_cell];
                        
                        loop_diam{
                            
                            vol_bottom_diam[i_diam] += C_UDMI(i_cell, t_mix, (c_vf_diam_1 + i_diam)) * _C.volume[i_cell];
                        }
                        
                        // ref
                        vol_bottom_ref += C_UDMI(i_cell, t_mix, c_vof_ref) * _C.volume[i_cell];
                        
                        loop_diam{
                            
                            vol_bottom_diam_ref[i_diam] += C_UDMI(i_cell, t_mix, (c_vf_diam_1_ref + i_diam)) * _C.volume[i_cell];
                        }
                    }
                    else{
                        
                        // rCFD
                        vol_top += _C.vof[_i_vof] * _C.volume[i_cell];
                        
                        loop_diam{
                            
                            vol_top_diam[i_diam] += C_UDMI(i_cell, t_mix, (c_vf_diam_1 + i_diam)) * _C.volume[i_cell];
                        }
                        
                        // ref
                        vol_top_ref += C_UDMI(i_cell, t_mix, c_vof_ref) * _C.volume[i_cell];
                        
                        loop_diam{
                            
                            vol_top_diam_ref[i_diam] += C_UDMI(i_cell, t_mix, (c_vf_diam_1_ref + i_diam)) * _C.volume[i_cell];
                        }
                    }
                }
            
                // global reduction
                {
                    vol_bottom =        PRF_GRSUM1(vol_bottom);
                    vol_bottom_ref =    PRF_GRSUM1(vol_bottom_ref);
                    vol_top =           PRF_GRSUM1(vol_top);
                    vol_top_ref =       PRF_GRSUM1(vol_top_ref);
                    
                    loop_diam{
                        
                        vol_bottom_diam[i_diam] =       PRF_GRSUM1(vol_bottom_diam[i_diam]);
                        vol_bottom_diam_ref[i_diam] =   PRF_GRSUM1(vol_bottom_diam_ref[i_diam]);
                        vol_top_diam[i_diam] =          PRF_GRSUM1(vol_top_diam[i_diam]);
                        vol_top_diam_ref[i_diam] =      PRF_GRSUM1(vol_top_diam_ref[i_diam]);
                    }   
                }
                
                // mf_diam top/bottom
                {
                    // init mf's
                    {
                        mf_bottom_diam =        (double*)malloc( _number_of_particle_fractions * sizeof(double));
                        mf_top_diam =           (double*)malloc( _number_of_particle_fractions * sizeof(double));
                        mf_bottom_diam_ref =    (double*)malloc( _number_of_particle_fractions * sizeof(double));
                        mf_top_diam_ref =       (double*)malloc( _number_of_particle_fractions * sizeof(double));
                        
                        loop_diam{
                            
                            mf_bottom_diam[i_diam] =        0.0;
                            mf_top_diam[i_diam] =           0.0;
                            mf_bottom_diam_ref[i_diam] =    0.0;
                            mf_top_diam_ref[i_diam] =       0.0;
                        }
                    }
                    
                    if(vol_bottom > 0.0){
                        
                        loop_diam{
                            
                            mf_bottom_diam[i_diam] = vol_bottom_diam[i_diam] / vol_bottom;
                        }
                    }
                    
                    if(vol_top > 0.0){
                        
                        loop_diam{
                            
                            mf_top_diam[i_diam] = vol_top_diam[i_diam] / vol_top;
                        }
                    }
                    
                    if(vol_bottom_ref > 0.0){
                        
                        loop_diam{
                            
                            mf_bottom_diam_ref[i_diam] = vol_bottom_diam_ref[i_diam] / vol_bottom_ref;
                        }
                    }
                    
                    if(vol_top_ref > 0.0){
                        
                        loop_diam{
                            
                            mf_top_diam_ref[i_diam] = vol_top_diam_ref[i_diam] / vol_top_ref;
                        }
                    }
                }
            }
            
            // write monitor file
            if(myid == 0){

                FILE    *f_out = NULL;

                if(rCFD_monitors_initiated == 0){

                    f_out = fopen("./rCFD_monitor_poly.out", "w");

                    rCFD_monitors_initiated = 1;
                }
                else{
                    f_out = fopen("./rCFD_monitor_poly.out", "a");
                }

                if(f_out == NULL){

                    Message0("\nERROR: Could not open monitor file\n");

                    return;
                }

                fprintf(f_out, "%e ", Solver.global_time);
                
                loop_data{
                    
                    fprintf(f_out, "%e ", mf_bottom_diam[i_data]);
                }
                
                loop_data{
                    
                    fprintf(f_out, "%e ", mf_top_diam[i_data]);
                }
                
                loop_data{
                    
                    fprintf(f_out, "%e ", mf_bottom_diam_ref[i_data]);
                }
                
                loop_data{
                    
                    fprintf(f_out, "%e ", mf_top_diam_ref[i_data]);
                }
                
                fprintf(f_out, "\n");

                fclose(f_out);
            }
        
        }
        
        // free local vars
        {
            loop_diam{
                
                free(number_count_ref[i_diam]);
            }
            
            free(number_count_ref);
    
            free(vol_bottom_diam);
            free(vol_bottom_diam_ref);
            free(vol_top_diam);
            free(vol_top_diam_ref);
    
            free(mf_bottom_diam);
            free(mf_bottom_diam_ref);
            free(mf_top_diam);
            free(mf_top_diam_ref);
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
