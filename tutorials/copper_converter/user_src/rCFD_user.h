#ifndef RCFD_USER
#define RCFD_USER

#include "rCFD_types.h"
#include "rCFD_globals.h"
#include "rCFD_defaults.h"
#include "rCFD_macros.h"
#include "rCFD_layer.h"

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
    
    void rCFD_user_set_Solver_Dict(void)
    {
        Solver_Dict.number_of_phases =                     3;
        
        Solver_Dict.number_of_layers =                     1;

        Solver_Dict.max_number_of_cells_per_time_step =    30;

        Solver_Dict.global_time_step =                     0.02;
        
        Solver_Dict.time_steps_per_monitoring_interval =   1;   // in case of ip files, always write vof fields
        
        Solver_Dict.number_of_frames =                     100;

        Solver_Dict.vof_cutoff_limit =                     0.02;
        
        Solver_Dict.face_swap_diffusion_on =               0;   // default 1
        
        Solver_Dict.balance_correction_on =                1;   // default 1
        
        Solver_Dict.number_of_runs =                       10;  // default 1
    }   
    
    void rCFD_user_set_Phase_Dict(void)
    {
#if RP_NODE

        Phase_Dict[slag].number_of_data = 2;
            
        Phase_Dict[slag].density = 2500.0;
        
                
        Phase_Dict[copper].number_of_data = 3;
            
        Phase_Dict[copper].density = 7800.0;
        
                
        Phase_Dict[gas].number_of_data = 2;
            
        Phase_Dict[gas].density = 1.0;
        
#endif    
    }

    void rCFD_user_set_Tracer_Dict(void)
    {
#if RP_NODE     
        Tracer_Dict.format = guide_by_value_format;
        
        Tracer_Dict.avoid_information_lock_cells_on = 1;        
#endif
    }

    void rCFD_user_set_Rec_Dict(void)
    {
        Rec_Dict.adapt_vof_stitching_on = 0;
        
        Rec_Dict.number_of_adapt_vof_loops = 10;

        Rec_Dict.format = off_diagonal_band_format;

        Rec_Dict.off_diagonal_band_width = 20;  
    }

    void rCFD_user_set_Cell_Dict(const short i_layer)
    {
#if RP_NODE
        _Cell_Dict.number_of_user_vars = 10;
#endif
    }
    
    void rCFD_user_set_Data_Dict(void)
    {
#if RP_NODE
        int i_phase, i_data;
        
        loop_phases{
            
            loop_data{
                
                Data_Dict[i_phase][i_data].type = concentration_data;
            }
        }
#endif
    }
    
    void rCFD_user_set_Balance_Dict(void)
    {
#if RP_NODE
        int i_data, i_phase;
        
        i_phase = gas;
        
        loop_data{
            
            Balance_Dict[_i_balance].max_correction_loops = -1; // no balance correction for gas phase, because gas through-flow is undefined
        }
#endif      
    }
    
#endif

    /* user init */
    /*************************************************************************************/
    
#if 1
   
    void rCFD_user_pre_proc(void)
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
       
    void rCFD_user_init_Data(const short i_layer)
    {
#if RP_NODE

        int i_cell, i_frame, i_phase;
        
        // initialize data fields
        loop_cells{
            
            // slag
            
            _C.data[slag][i_cell][c_slag_A] = 0.0;
                
            _C.data[slag][i_cell][c_slag_B] = (1.0 - _C.data[slag][i_cell][c_slag_A]);

            // copper
            
            _C.data[copper][i_cell][c_copper_A] = 0.01;
                
            _C.data[copper][i_cell][c_copper_B] = 0.0001;
            
            _C.data[copper][i_cell][c_copper_C] = (1.0 - _C.data[copper][i_cell][c_copper_A] - _C.data[copper][i_cell][c_copper_B]);                
            
            // gas
                    
            _C.data[gas][i_cell][c_gas_A] = 0.0;

            _C.data[gas][i_cell][c_gas_B] = (1.0 - _C.data[gas][i_cell][c_gas_A]);
        }
        
        // cut off small _C.vof's
        loop_frames{
            
            loop_cells{
                
                loop_phases{
                    
                    if(_C.vof[_i_vof] < Solver_Dict.vof_cutoff_limit){
                        
                        _C.vof[_i_vof] = 0.0;
                    }
                    
                }
#if 0               
                // get rid of numerical artifacts (entrained slugs of slag)
                if(_C.x[i_cell][2] < 0.0){
                    
                    i_phase = slag;
                    
                    _C.vof[_i_vof] = 0.0;
                }
#endif              
            }
        }
        
        Message0("\n\n...rCFD_user_init_Data, cut off _C.vof \n");               
#endif
    }

#endif
    
    /* user accesses Data */
    /*************************************************************************************/

#if 1

    void rCFD_user_access_data_before_phase_loop(const short i_layer)
    {
#if RP_NODE

#if 1   // local vars

        int     i_phase, i_cell, i_frame, i_data, i_face;
        
        int     c0, c1, i_frame_c0, i_frame_c1;
        
        double  area_copper_slag, area_copper_gas;

        double  dm_react_copper_slag, mass_copper_A_c0, available_mass_for_slag_A_c1;
        
        double  dm_react_copper_gas, mass_copper_B, available_mass_for_gas_A;
        
        double  vof_copper_c0, vof_copper_c1,  vof_copper, vof_slag_c0, vof_slag_c1, vof_gas;
    
#endif

        // TODO: host sends data to corona cells of neighboring partitions
        {
            /* 
            
                TODO: We will develop this functionality in spring 23...
            
                MPI_communication_all_data(i_layer, map_host_to_corona_cells_format);
            
            */
        }
        
        // initialize Balance.mass_source, cell user vars
        {   
            loop_phases{
                
                loop_data{
                    
                    Balance[_i_balance].mass_source = 0.0;
                }
            }
            
            loop_cells{
                
                _C.user[i_cell][c_react_copper_slag] = 0.0;

                _C.user[i_cell][c_react_copper_gas] = 0.0;              
            }       
        }
        
        // reset gas species
        {
            // reset gas_A,B conc. for submerged cells
            {
                loop_cells{
                    
                    if(1 == 1){ // always reset, because gas phase velocity field is missing in the freeboard
                        
                        _C.data[gas][i_cell][c_gas_A] = 0.0;
                        
                        _C.data[gas][i_cell][c_gas_B] = 1.0;
                    }
                }
            }
        }
        
        // account for heterogeneous inter-phase reactions
        {
            // copper -> slag
            loop_int_faces{
            
                // define neighboring c0,1, i_frame_c0/1, vol_copper/slag_c0/1
                {
                    c0 = _F.c0[i_face];

                    c1 = _F.c1[i_face];
                    
                    i_frame_c0 = Rec.global_frame[_C.island_id[c0]];
                    
                    i_frame_c1 = Rec.global_frame[_C.island_id[c1]];
                    
                    vof_copper_c0 = _C.vof[i_frame_c0][c0][copper];
                    
                    vof_copper_c1 = _C.vof[i_frame_c1][c1][copper];
                    
                    vof_slag_c0 = _C.vof[i_frame_c0][c0][slag];
                    
                    vof_slag_c1 = _C.vof[i_frame_c1][c1][slag];
                }

                // eventually, swap c0, c1
                if((vof_copper_c1 > 0.5) && (vof_slag_c0 > 0.5)){
                    
                    i_cell = c0; c0 = c1; c1 = i_cell;
                    
                    i_frame = i_frame_c0; i_frame_c0 = i_frame_c1; i_frame_c1 = i_frame;
                    
                    vof_copper_c0 = _C.vof[i_frame_c0][c0][copper];
                    
                    vof_slag_c1 = _C.vof[i_frame_c1][c1][slag];
                }
                
                // consider interface reaction
                if((vof_copper_c0 > 0.5) && (vof_slag_c1 > 0.5)){
                    
                    // define reaction rate
                    {
                        area_copper_slag = pow((_C.volume[c0] + _C.volume[c1]), 2./3.);
                        
                        mass_copper_A_c0  = _C.data[copper][c0][c_copper_A] * vof_copper_c0 * _C.volume[c0] * Phase_Dict[copper].density;
                        
                        dm_react_copper_slag = _k_react_copper_slag * area_copper_slag * (mass_copper_A_c0 / _C.volume[c0]) *

                            Solver_Dict.global_time_step;  // (m/s).(m2).(kg/m3).(s) = (kg)
                    }
                    
                    // limit reaction rate
                    {
                        // don't take more than exists
                        if(dm_react_copper_slag > mass_copper_A_c0){
                            
                            dm_react_copper_slag = mass_copper_A_c0;
                        }
                        
                        available_mass_for_slag_A_c1 = (1.0 - _C.data[slag][c1][c_slag_A]) * vof_slag_c1 * _C.volume[c1] * 
                        
                            Phase_Dict[slag].density;
                        
                        // don't take more than fits into slag
                        if(dm_react_copper_slag > available_mass_for_slag_A_c1){
                            
                            dm_react_copper_slag = available_mass_for_slag_A_c1;
                        }
                    }
                    
                    // set user vars
                    {
                        _C.user[c0][c_react_copper_slag] -= dm_react_copper_slag;
                        
                        _C.user[c1][c_react_copper_slag] += dm_react_copper_slag;
                    }
                    
                    // adapt concentrations
                    {                   
                        _C.data[copper][c0][c_copper_A] = 
                        
                            (_C.data[copper][c0][c_copper_A] * vof_copper_c0 * _C.volume[c0] * Phase_Dict[copper].density - dm_react_copper_slag) /
                        
                            (vof_copper_c0 * _C.volume[c0] * Phase_Dict[copper].density);   // (kg)/(kg)                            
                            
                        _C.data[slag][c1][c_slag_A] = 
                        
                            (_C.data[slag][c1][c_slag_A] * vof_slag_c1 * _C.volume[c1] * Phase_Dict[slag].density + dm_react_copper_slag) /
                        
                            (vof_slag_c1 * _C.volume[c1] * Phase_Dict[slag].density);
                            
                        
                        // adapt inactive species in order to stay mass-neutral
                        {
                            _C.data[copper][c0][c_copper_C] = 
                            
                                (_C.data[copper][c0][c_copper_C] * vof_copper_c0 * _C.volume[c0] * Phase_Dict[copper].density + dm_react_copper_slag) /
                            
                                (vof_copper_c0 * _C.volume[c0] * Phase_Dict[copper].density);

                            _C.data[slag][c1][c_slag_B] = 
                            
                                (_C.data[slag][c1][c_slag_B] * vof_slag_c1 * _C.volume[c1] * Phase_Dict[slag].density - dm_react_copper_slag) /
                            
                                (vof_slag_c1 * _C.volume[c1] * Phase_Dict[slag].density);
                        }   
                    }

                    // update balance sources
                    {
                        Balance[copper][c_copper_A].mass_source -= dm_react_copper_slag;
                        
                        Balance[slag][c_slag_A].mass_source += dm_react_copper_slag;
                        
                        // inactive species
                        Balance[copper][c_copper_C].mass_source += dm_react_copper_slag;
                        
                        Balance[slag][c_slag_B].mass_source -= dm_react_copper_slag;                        
                    }
                }
            }
            
            // copper -> gas
            loop_int_cells{
                
                // define gas-solid interface area
                {
                    i_frame = Rec.global_frame[_C.island_id[i_cell]];
                    
                    vof_copper = _C.vof[i_frame][i_cell][copper];
                    
                    vof_gas = _C.vof[i_frame][i_cell][gas];
                    
                    area_copper_gas = 6.0 / _d_bubble * vof_copper * vof_gas * _C.volume [i_cell];
                    
                    _C.user[i_cell][c_area_copper_gas] = area_copper_gas;
                }
                
                // define reaction rate
                {
                    mass_copper_B  = _C.data[copper][i_cell][c_copper_B] * vof_copper * _C.volume[i_cell] * Phase_Dict[copper].density;
                    
                    dm_react_copper_gas = _k_react_copper_gas * area_copper_gas * (mass_copper_B / _C.volume[i_cell]) *

                        Solver_Dict.global_time_step;  // (m/s).(m2).(kg/m3).(s) = (kg)
                }

                // limit reaction rate, write into user var
                {
                    // don't take more than exists
                    if(dm_react_copper_gas > mass_copper_B){
                        
                        dm_react_copper_gas = mass_copper_B;
                    }
                    
                    available_mass_for_gas_A = (1.0 - _C.data[gas][i_cell][c_gas_A]) * vof_gas * _C.volume[i_cell] * 
                    
                        Phase_Dict[gas].density;
                    
                    // don't take more than fits into slag
                    if(dm_react_copper_gas > available_mass_for_gas_A){
                        
                        dm_react_copper_gas = available_mass_for_gas_A;
                    }
                    
                    _C.user[i_cell][c_react_copper_gas] = dm_react_copper_gas;
                }

                // adapt concentrations
                {                   
                    if(dm_react_copper_gas > 0.0){
                        
                        if(vof_copper > 0.0){
                            
                            _C.data[copper][i_cell][c_copper_B] = 
                    
                                (_C.data[copper][i_cell][c_copper_B] * vof_copper * _C.volume[i_cell] * Phase_Dict[copper].density - dm_react_copper_gas) /
                            
                                (vof_copper * _C.volume[i_cell] * Phase_Dict[copper].density);  // (kg)/(kg)

                            // inactive species
                            _C.data[copper][i_cell][c_copper_C] = 
                    
                                (_C.data[copper][i_cell][c_copper_C] * vof_copper * _C.volume[i_cell] * Phase_Dict[copper].density + dm_react_copper_gas) /
                            
                                (vof_copper * _C.volume[i_cell] * Phase_Dict[copper].density);
                            }
                        
                        if(vof_gas > 0.0){
                            
                            _C.data[gas][i_cell][c_gas_A] = 
                            
                                (_C.data[gas][i_cell][c_gas_A] * vof_gas * _C.volume[i_cell] * Phase_Dict[gas].density + dm_react_copper_gas) /
                            
                                (vof_gas * _C.volume[i_cell] * Phase_Dict[gas].density);

                            // inactive species
                            _C.data[gas][i_cell][c_gas_B] = 
                    
                                (_C.data[gas][i_cell][c_gas_B] * vof_gas * _C.volume[i_cell] * Phase_Dict[gas].density - dm_react_copper_gas) /
                            
                                (vof_gas * _C.volume[i_cell] * Phase_Dict[gas].density);
                        }
                    }
                }

                // update balance sources
                {
                    Balance[copper][c_copper_B].mass_source -= dm_react_copper_gas;
                    
                    // Balance[gas][c_gas_A].mass_source += dm_react_copper_gas;    // no gas through-flow defined
                        
                    // inactive species
                    Balance[copper][c_copper_C].mass_source += dm_react_copper_gas;
                    
                    //Balance[gas][c_gas_B].mass_source -= dm_react_copper_gas;     // no gas through-flow defined                  
                }
                
            }
        }
        
        // node-0 writes mass integrals of species to file
        if(myid == 0){
            
            FILE *f_out = NULL;
            
            if(Solver.global_run_counter == 0){
                
                f_out = fopen("./post/mass_int_of_specs.out", "w");
            }
            else{
                
                f_out = fopen("./post/mass_int_of_specs.out", "a");
            }
            
            if(f_out){
                
                fprintf(f_out, "%e ", Solver.global_time);
                
                loop_phases{
                    
                    loop_data{
                        
                        fprintf(f_out, "%e ", Balance[_i_balance].mass_integral_global);
                    }
                }
                
                fprintf(f_out, "\n");
                
                fclose(f_out);
            }
            
        }
        
        if(Solver_Dict.verbose){
            
            Message0("\n\nrCFD_user_access_data_before_phase_loop");
        }
        
#endif
    }

    void rCFD_user_post()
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

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){
                
                i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo.global_cell_id[i_thread][i_fluent_cell];               
                             
                i_frame = Rec.global_frame[_C.island_id[i_cell]];
                     
                i_UDMI = 0;     /* start index */
                     
                loop_phases{
                     
                    loop_data{
                        
                        C_UDMI(i_fluent_cell, t, i_UDMI + i_data) = _C.data[_i_data] * _C.vof[_i_vof];
                    }

                    i_UDMI += i_data;
                }
                
                C_UDMI(i_fluent_cell, t, i_UDMI) = _C.vof[i_frame][i_cell][slag];
                
                i_UDMI ++;
                
                C_UDMI(i_fluent_cell, t, i_UDMI) = _C.vof[i_frame][i_cell][copper];
                
                i_UDMI ++;
                
                C_UDMI(i_fluent_cell, t, i_UDMI) = _C.vof[i_frame][i_cell][gas];
                
                i_UDMI ++;
                
                for(i_user = 0; i_user < _Cell_Dict.number_of_user_vars; i_user++){
                    
                    C_UDMI(i_fluent_cell, t, i_UDMI) = _C.user[i_cell][i_user];
                    
                    i_UDMI ++;
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }
        
        Message0("\n\n...rCFD_user_post\n");
#endif
    }
    

#endif

    /* register user functions */
    /*************************************************************************************/

    void rCFD_user_register_functions()
    {
        REGISTER_RCFD_UDF( rCFD_user_set_Solver_Dict );
        REGISTER_RCFD_UDF( rCFD_user_set_Phase_Dict );
        REGISTER_RCFD_UDF( rCFD_user_set_Tracer_Dict );
        REGISTER_RCFD_UDF( rCFD_user_set_Rec_Dict );
        REGISTER_RCFD_UDF( rCFD_user_set_Cell_Dict );       
        REGISTER_RCFD_UDF( rCFD_user_set_Data_Dict );
        REGISTER_RCFD_UDF( rCFD_user_set_Balance_Dict );
        REGISTER_RCFD_UDF( rCFD_user_pre_proc );
        REGISTER_RCFD_UDF( rCFD_user_init_Data );       
        REGISTER_RCFD_UDF( rCFD_user_access_data_before_phase_loop );
        REGISTER_RCFD_UDF( rCFD_user_post );
    }

#endif
