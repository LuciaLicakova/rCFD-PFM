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
    
    #define     _number_of_particle_fractions   6
    
    #define     _diam_0     (2. * _diam_23)
    #define     _diam_1     (3./2. * _diam_23)
    #define     _diam_2     (5./4. * _diam_23)
    #define     _diam_3     _diam_23
    #define     _diam_4     (7./8. * _diam_23)
    #define     _diam_5     (3./4. * _diam_23)
    
    #define     _mf_diam_0  0.0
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
        c_r0,
        c_r1,
        c_r2,
        c_r3,
        c_r4,
        c_r5,
        
        number_of_phase1_data_names
    };

    enum{
        c_vf_diam_0,
        c_vf_diam_1,
        c_vf_diam_2,
        c_vf_diam_3,
        c_vf_diam_4,
        c_vf_diam_5,
        
        c_vof,

        c_vf_diam_0_ref,
        c_vf_diam_1_ref,
        c_vf_diam_2_ref,
        c_vf_diam_3_ref,
        c_vf_diam_4_ref,
        c_vf_diam_5_ref,

        c_vof_ref,
        
        c_vf_diam_0_av,
        c_vf_diam_1_av,
        c_vf_diam_2_av,
        c_vf_diam_3_av,
        c_vf_diam_4_av,
        c_vf_diam_5_av,

        c_vf_diam_0_ref_av,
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
    
    static  double  part_diam[6];       // set by rCFD_user_init_Data

    static  double  part_mf_diam[6];    // set by rCFD_user_init_Data
    
    int _agglomeration_zone(double *x)
    {
        if((x[0] > 0.09) && (x[0] < 0.11) && (x[1] > 0.06)){
            
            return 1;
        }
        else{
            
            return 0;
        }
    }

    int _inflow_zone(double *x)
    {
        if((x[0] < 0.025) && (x[1] < 0.06)){
            
            return 1;
        }
        else{
            
            return 0;
        }
    }

    int _outflow_zone(double *x)
    {
        if((x[0] > 0.175) && (x[1] < 0.06)){
            
            return 1;
        }
        else{
            
            return 0;
        }
    }
    
    #define     _global_agg_rate    0.0         //5.0e-1    // (kg/s)
    
    #define     _cross_fract_coef   0.1
    
    #define     _global_throughflow_rate    0.0 //2.5e-1    // (kg/s)
        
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

        i_phase = ph_gas;

        Phase_Dict[i_phase].number_of_data = 0;

        Phase_Dict[i_phase].density = 1.0;

        Phase_Dict[i_phase].vof_max = 1.0;
 
        i_phase = ph_solid;

        Phase_Dict[i_phase].number_of_data = 6;

        Phase_Dict[i_phase].density = 1450.0;
        
        Phase_Dict[i_phase].d32_diam = _diam_23;

        Phase_Dict[i_phase].vof_max = 0.65;

        Phase_Dict[i_phase].hindered_drift_on = 1;
        
        Phase_Dict[i_phase].drift_control_conc_sum_on = 1;

        Phase_Dict[i_phase].local_drift_on = 1;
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
        
        Data_Dict[i_phase][c_r0].d1_diam = _diam_0;                       
        
        Data_Dict[i_phase][c_r1].d1_diam = _diam_1;                       

        Data_Dict[i_phase][c_r2].d1_diam = _diam_2;                       
        
        Data_Dict[i_phase][c_r3].d1_diam = _diam_3;                       

        Data_Dict[i_phase][c_r4].d1_diam = _diam_4;                       
        
        Data_Dict[i_phase][c_r5].d1_diam = _diam_5;                       
        
        loop_data{
            
            Data_Dict[i_phase][i_data].type = concentration_data;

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

            i_data = c_r0;

            _C.data[_i_data] = _mf_diam_0;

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
        
        part_diam[0] = _diam_0;
        part_diam[1] = _diam_1;
        part_diam[2] = _diam_2;
        part_diam[3] = _diam_3;
        part_diam[4] = _diam_4;
        part_diam[5] = _diam_5;
        
        part_mf_diam[0] = _mf_diam_0;
        part_mf_diam[1] = _mf_diam_1;
        part_mf_diam[2] = _mf_diam_2;
        part_mf_diam[3] = _mf_diam_3;
        part_mf_diam[4] = _mf_diam_4;
        part_mf_diam[5] = _mf_diam_5;

        Message0("\n\n...user_init_Data\n");
#endif
    }

#endif

    /* user accesses Data */
    /*************************************************************************************/

#if 1

    void user_access_data_before_phase_loop(void)
    {
#if RP_NODE
        
#if 1   // local vars
        
        int     i_layer, i_cell, i_phase, i_data, i_frame;
        
        double  local_part_vol, local_fract_part_vol, local_fract_part_area;
        
        double  per_node_part_area, global_aggl_area, cross_fract_exchange;
        
        double  local_mass, local_fract_inflow, sum_of_conc, per_node_inlet_part_mass, global_inlet_part_mass;
        
        double  per_node_outlet_part_mass, global_outlet_part_mass;
        
        double  *per_node_outlet_part_fract_mass = NULL, *global_outlet_part_fract_mass = NULL, *average_part_fraction = NULL;
        
#endif      
        
        i_layer = 0;
        
        i_phase = ph_solid;
        
        // calc. global_aggl_area of particles in agglomeration zone
        {
            per_node_part_area = 0.0;
            
            loop_int_cells{
                
                if(_agglomeration_zone(_C.x[i_cell])){
                
                    i_frame = Rec.global_frame[_C.island_id[i_cell]];
                    
                    local_part_vol = _C.vof[_i_vof] * _C.volume[i_cell];
                    
                    loop_data{
                        
                        local_fract_part_vol = _C.data[_i_data] * local_part_vol;
                        
                        local_fract_part_area = 3.0/2.0 * local_fract_part_vol / Data_Dict[i_phase][i_data].d1_diam;
                        
                        per_node_part_area += local_fract_part_area;
                    }
                }
            }
            
            global_aggl_area = PRF_GRSUM1(per_node_part_area);
        }
        
        // adapt fractional concentrations based on total agglomeration rate
        {
            loop_int_cells{
                
                if(_agglomeration_zone(_C.x[i_cell])){
                
                    i_frame = Rec.global_frame[_C.island_id[i_cell]];
                    
                    if(_C.vof[_i_vof] > Solver_Dict.vof_cutoff_limit){
                        
                        local_part_vol = _C.vof[_i_vof] * _C.volume[i_cell];
                        
                        loop_data{
                        
                            local_fract_part_vol = _C.data[_i_data] * local_part_vol;
                            
                            local_fract_part_area = 3.0/2.0 * local_fract_part_vol / Data_Dict[i_phase][i_data].d1_diam;
                            
                            if( i_data > 0){    // i_data_0 is largest fraction ...
                                
                                cross_fract_exchange = _cross_fract_coef * local_fract_part_area / global_aggl_area *
                                
                                    _global_agg_rate * Solver_Dict.global_time_step / Phase_Dict[i_phase].density;  // (m3)
                                    
                                if(cross_fract_exchange < _C.data[_i_data] * local_part_vol){
                                    
                                    _C.data[_i_data] = (_C.data[_i_data] * local_part_vol - cross_fract_exchange) / local_part_vol;
                                }
                                else{
                                    
                                    cross_fract_exchange = _C.data[_i_data] * local_part_vol;
                                    
                                    _C.data[_i_data] = 0.0;
                                }
                                
                                _C.data[i_phase][i_cell][(i_data - 1)] = (_C.data[i_phase][i_cell][(i_data - 1)] * local_part_vol + cross_fract_exchange) / local_part_vol;
                                
                                Balance[i_phase][i_data].mass_source -= cross_fract_exchange * Phase_Dict[i_phase].density;     // (kg)
                                
                                Balance[i_phase][(i_data - 1)].mass_source += cross_fract_exchange * Phase_Dict[i_phase].density;
                            }
                        }
                    }
                }
            }           
        }
        
        // calc global_part_mass[i_data] (i.e. mass of particles of fraction i_data within inlet zone)
        {
            
            per_node_inlet_part_mass = 0.0;
            
            loop_int_cells{
                
                if(_inflow_zone(_C.x[i_cell])){
                
                    i_frame = Rec.global_frame[_C.island_id[i_cell]];
                
                    per_node_inlet_part_mass += _C.vof[_i_vof] * _C.volume[i_cell] * Phase_Dict[ph_solid].density;
                }
            }
            
            global_inlet_part_mass = PRF_GRSUM1(per_node_inlet_part_mass);
            
            Message0("\nglobal_inlet_part_mass %e ", global_inlet_part_mass);
        }
        
        // adjust _C.data and Balance according to inflow
        {
            loop_int_cells{
                
                if(_inflow_zone(_C.x[i_cell])){         
                
                    i_frame = Rec.global_frame[_C.island_id[i_cell]];

                    if(_C.vof[_i_vof] > Solver_Dict.vof_cutoff_limit){
                        
                        local_mass = _C.vof[_i_vof] * _C.volume[i_cell] * Phase_Dict[ph_solid].density;
                        
                        loop_data{

                            if(global_inlet_part_mass > 0.0){
                                
                                local_fract_inflow = local_mass / global_inlet_part_mass *
                                
                                    _global_throughflow_rate * part_mf_diam[i_data] * Solver_Dict.global_time_step;
                            
                                _C.data[_i_data] = (_C.data[_i_data] * local_mass + local_fract_inflow) / local_mass;
                            
                                Balance[_i_balance].mass_source += local_fract_inflow;
                            }
                        }
                    }
                }
            }

            Message0("\nBalance[i_data].mass_source");
            
            loop_data{
                
                Message0(" %e", Balance[_i_balance].mass_source);
            }
            
            Message0("\n");
            
        }

        // adjust _C.data such that their sum is one
        {
            loop_int_cells{
                
                if(_inflow_zone(_C.x[i_cell])){ 
                
                    sum_of_conc = 0.0;
                    
                    loop_data{
                            
                        sum_of_conc += _C.data[_i_data];
                    }
                    
                    if( sum_of_conc <= 0.0) sum_of_conc = 1.0;  // don't change anything
                    
                    loop_data{
                            
                        _C.data[_i_data] /= sum_of_conc;
                    }
                }
            }
            
        }
        
        // account for outflow of particles 
        {
            // initializations
            {
                per_node_outlet_part_fract_mass =   (double*)malloc(_number_of_particle_fractions * sizeof(double));
                
                global_outlet_part_fract_mass =     (double*)malloc(_number_of_particle_fractions * sizeof(double));
                
                average_part_fraction =             (double*)malloc(_number_of_particle_fractions * sizeof(double));
                
                loop_data{
                    
                    per_node_outlet_part_fract_mass[i_data] =   0.0;
                    
                    global_outlet_part_fract_mass[i_data] =     0.0;
                    
                    average_part_fraction[i_data] =             0.0;
                }
                
                per_node_outlet_part_mass = 0.0;
            }
            
            // calc global_outlet_part_fract_mass[i_data]
            {
                loop_int_cells{
                    
                    if(_outflow_zone(_C.x[i_cell])){
                    
                        i_frame = Rec.global_frame[_C.island_id[i_cell]];
                    
                        per_node_outlet_part_mass += _C.vof[_i_vof] * _C.volume[i_cell] * Phase_Dict[ph_solid].density;
                        
                        loop_data{
                            
                            per_node_outlet_part_fract_mass[i_data] += _C.data[_i_data] * _C.vof[_i_vof] * _C.volume[i_cell] * Phase_Dict[ph_solid].density;
                        }
                    }
                }
                
                global_outlet_part_mass = PRF_GRSUM1(per_node_outlet_part_mass);
                
                loop_data{
                    
                    global_outlet_part_fract_mass[i_data] = PRF_GRSUM1(per_node_outlet_part_fract_mass[i_data]);
                }
            }
            
            // adapt Balances
            if(global_outlet_part_mass > 0.0){
                
                loop_data{
                    
                    average_part_fraction[i_data] = global_outlet_part_fract_mass[i_data] / global_outlet_part_mass;
                
                    Balance[_i_balance].mass_source -= average_part_fraction[i_data] * per_node_outlet_part_mass / global_outlet_part_mass * 
                    
                        _global_throughflow_rate * Solver_Dict.global_time_step;    // (kg)
                }
            }

            // free local vars
            {
                free(per_node_outlet_part_fract_mass);
                    
                free(global_outlet_part_fract_mass);
                    
                free(average_part_fraction);
            }
        }

#endif
    }
    

    void user_post()
    {
#if RP_NODE

#if 1   /* local vars */
        int     i_layer, i_phase, i_cell, i_data, i_frame, i_diam;
               
        double  vol_bottom, vol_top;
        
        double  *vol_bottom_diam = NULL, *vol_top_diam = NULL;
        
        double  *mf_bottom_diam = NULL, *mf_top_diam = NULL;

        Domain  *d = Get_Domain(1);

        Thread  *t = NULL, *t_mix = NULL;
#endif

        i_layer = 0;

        if(Solver.current_layer > 0){

            layer_map_from_to(Solver.current_layer, i_layer);
        }
        
        i_phase = ph_solid;
                
        // get Fluent t_mix
        {
           thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){

                t_mix = t;
            }}
        }   
        
        // set UDMI(vf_diam)
        {
            i_phase = ph_solid;
            
            loop_int_cells{
                
                i_frame = Rec.global_frame[_C.island_id[i_cell]];                
                
                loop_data{
                    
                    C_UDMI(i_cell, t_mix, (c_vf_diam_0 + i_data)) = _C.data[_i_data] * _C.vof[_i_vof];
                }
                
                C_UDMI(i_cell, t_mix, (c_vf_diam_0 + 6)) = _C.vof[_i_vof];
            }
        }
        
        // write bottom/top psd
        {
            // bottom / top masses (rCFD, ref)
            {
                // initializations
                {
                    vol_bottom      = 0.0;              
                    vol_top         = 0.0;
                    
                    vol_bottom_diam =       (double*)malloc( _number_of_particle_fractions * sizeof(double));
                    vol_top_diam =          (double*)malloc( _number_of_particle_fractions * sizeof(double));
                    
                    loop_diam{
                        
                        vol_bottom_diam[i_diam] =       0.0;
                        vol_top_diam[i_diam] =          0.0;
                    }
                }
                
                loop_int_cells{

                    i_frame = Rec.global_frame[_C.island_id[i_cell]];                
                
                    if(_C.x[i_cell][1] < _y_bottom){
                        
                        // rCFD
                        vol_bottom += _C.vof[_i_vof] * _C.volume[i_cell];
                        
                        loop_diam{
                            
                            vol_bottom_diam[i_diam] += C_UDMI(i_cell, t_mix, (c_vf_diam_0 + i_diam)) * _C.volume[i_cell];
                        }
                    }
                    else{
                        
                        // rCFD
                        vol_top += _C.vof[_i_vof] * _C.volume[i_cell];
                        
                        loop_diam{
                            
                            vol_top_diam[i_diam] += C_UDMI(i_cell, t_mix, (c_vf_diam_0 + i_diam)) * _C.volume[i_cell];
                        }
                    }
                }
            
                // global reduction
                {
                    vol_bottom =        PRF_GRSUM1(vol_bottom);
                    vol_top =           PRF_GRSUM1(vol_top);
                     
                    loop_diam{
                        
                        vol_bottom_diam[i_diam] =       PRF_GRSUM1(vol_bottom_diam[i_diam]);
                        vol_top_diam[i_diam] =          PRF_GRSUM1(vol_top_diam[i_diam]);
                    }   
                }
                
                // mf_diam top/bottom
                {
                    // init mf's
                    {
                        mf_bottom_diam =        (double*)malloc( _number_of_particle_fractions * sizeof(double));
                        mf_top_diam =           (double*)malloc( _number_of_particle_fractions * sizeof(double));
                        
                        loop_diam{
                            
                            mf_bottom_diam[i_diam] =        0.0;
                            mf_top_diam[i_diam] =           0.0;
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
                
                fprintf(f_out, "\n");

                fclose(f_out);
            }
        
        }
        
        // free local vars
        {
    
            free(vol_bottom_diam);
            free(vol_top_diam);
    
            free(mf_bottom_diam);
            free(mf_top_diam);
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
        REGISTER_RCFD_UDF( user_access_data_before_phase_loop );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
