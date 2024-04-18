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


#include "udf.h"


/* (C)  2016 
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    /* copied constants and enums from rh_plant.h */
    /*************************************************************************************/

/* rh_init */
#define V_FLUC_MAX      0.05        /* internal control for LES initialization */
#define LIQ_VC_LEVEL    4.6
#define LIQ_RHO         7800
#define LIQ_MASS        232123.     /* corresponds to LIQ_VC_LEVEL */

/* write_probes */
#define NUM_PROBES      10      /* number of point monitors */

#define HIST_UPDATE     10      /* update intervall fpr histograms */
#define N_BINS          20      /* number of bins in histogram */
#define MAX_BIN_CONC        1.e-4       /* max/min conc in histogram */
#define MIN_BIN_CONC        1.e-5


/* reset_gas_vel */
#define VOF_GAS_VEL_RESET   0.75        /* vof(gas) for gas vel reset */

/* bubbles */
#define PART_V_MAX      10.     /* bubble vel. limit */

/* reactions */
#define REACT_START_TIME    80.2        /* start time for reactions */
#define REACT_VOF_MIN       1.e-3

#define REACT_D_DROPLET     1.e-2       /* param. react area */
#define REACT_D_BUBBLE      1.e-2

#define REACT_H_KAPPA       1.e-2
#define REACT_H_EQ      10.e-6

#define REACT_H_TMP     1.e-3
#define PRES_BUBBLE_VC          1.e4

#define SPEC_H_0        100.e-6

/* limit conc */
#define VOF_MIN_RESET_CONC  0.01        /* below conc is set to zero */

enum            /* USER FIELDS */
{
        u_cal_x,        // 0
        u_cal_y,
        u_cal_z,
        u_cal_dx,
        u_cal_dy,
        u_cal_dz,

        u_c2c0_x,       // 6
        u_c2c0_y,
        u_c2c0_z,
        u_c2c0_dx,
        u_c2c0_dy,
        u_c2c0_dz,

        u_c2c1_x,       // 12
        u_c2c1_y,
        u_c2c1_z,
        u_c2c1_dx,
        u_c2c1_dy,
        u_c2c1_dz,

        alpha_b,        // 18       
        alpha_b_new,
        react_H_area,
        react_H,
        react_H_dS,
        alpha_old,
        alpha_dt,
        flux_imbalance,
        fabs_flux_imbalance,
        flux_tot_area,
        alpha_H,
        liq_source,
        UDMI_NUM
};

enum            /* PARTICLE SCALARS */
{
  p_init,
  p_flowrate,
  p_p0,
  USER_NUM
};

enum            /* Species */
{
 SPEC_H,
 NUM_OF_MY_STEEL_SPECS
};

enum            /* Phases */
{
 PH_LIQ,
 PH_GAS,
 NUM_OF_MY_PHASES
};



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
            c_N,
            c_H,
            c_C,
            c_O,
            c_Al,
            c_Al2O3,
            _number_of_steel_spec
        };

        // names of offgases (only used for postproc.)
        enum{
            o_N2,
            o_H2,
            o_CO,
            _number_of_offgas_specs
        };

        // names of cell user vars
        enum{
            u_foam_area,
            _number_of_cell_user_vars
        };

        // initial concs
        #define     N_INIT          95e-6
        #define     H_INIT           8e-6
        #define     C_INIT          30e-6  // 200
        #define     O_INIT         250e-6  // 520
        #define     AL_INIT          0e-6
        #define     AL2O3_INIT       0e-6

        // const equ assumption
        #define     N_EQ_CONST    1.56e-6          // (1/sqrt(Pa)), email RR 13.12.23, evaluated for 5mbar
        #define     H_EQ_CONST    6.70e-8
        #define     C_EQ             5e-6          // guessed
        #define     C_O_EQ         (10e-6*100e-6)  // guessed - have to ask Roman
        
        // molar weights
        #define     C_MOL          12e-3   // (kg/mol)
        #define     N_MOL          14e-3
        #define     O_MOL          16e-3
        #define     CO_MOL         28e-3
        #define     H_MOL           1e-3
        #define     AL_MOL         27e-3
        #define     AL2O3_MOL      (2*27+3*16)*1e-3
        
        // additional defs
        #define     SMALL_CONC_VALUE   1.0e-6
        #define     REACT_TRANS_COEFF  1.0e2
        #define     REACT_TRANS_COEFF_HOMO     1.0e-3
        #define     Z_VC_BOTTOM    4.0  // (m)
        
        // Al addition
        #define     ADD_AL_DURATION 5.     // (s)
        #define     ADD_AL_MASSRATE 1.     // (kg/s)
        #define     TARGET_C_CONC   28e-6

#if RP_NODE

        static int      _add_Al_flag = 0;
        
        static int      _foam_area_initialized = 0;

        static int      _monitor_conc_initialized = 0;

        static int      _monitor_conc_minmax_initialized = 0;
        
        static int      _monitor_conc_vc_mean_initialized = 0;
        
        static int      _monitor_offgas_initialized = 0;
        
        static int      _monitor_vacuum_pressure_initialized = 0;
        
        static int      _probe_values_loaded = 0;
        
        static int      _number_of_probe_values = 0;
        
        static double   _N_eq = N_INIT;    // will be overwritten accord. to p_VC
        
        static double   _H_eq = H_INIT;
        
        static double   _last_monitor_time = -9999;
        
        static double   _monitor_time_interval = 1.0;
        
        static double   _add_Al_start_time = -1.0;
    
        static double   _global_Al_add_volume = -1.0;
        
        static double   _mean_C_conc = C_INIT;
        
        static double   *_vacuum_pressure = NULL;
        
        short _inside_Al_add_region(double *x)
        {
            
            double radius = sqrt(x[0]*x[0] + x[1]*x[1]);
            
            if((x[2] > 4.0) && (x[2] < 4.2) && (radius < 0.2)) return 1;
            
            return 0;
        }
        
        double _init_global_Al_add_volume(int int_cell_count, double **cell_center, double *cell_volume)
        {
            int i_cell;
            
            double volume = 0;
            
            for(i_cell = 0; i_cell < int_cell_count; i_cell++){
                
                if(_inside_Al_add_region(cell_center[i_cell])){
                    
                    volume += cell_volume[i_cell];      // vof == 1
                }
            }
            
            volume = PRF_GRSUM1(volume);
            
            return volume;
        }

        void _init_foam_area(int int_cell_count, double **user, double **cell_center, double *cell_volume)
        {
            int     i_cell;
            
            double  length_scale, foam_area = 0.0;

            for(i_cell = 0; i_cell < int_cell_count; i_cell++){

                if(cell_center[i_cell][2] > 4.1){

                    length_scale = pow(cell_volume[i_cell], 1./3.);

                    foam_area = 10. * length_scale * length_scale;
                }
                else{
    
                    foam_area = 0.0;
                }

                user[i_cell][u_foam_area] = foam_area;
            }

            _foam_area_initialized = 1;
        }

        void _load_vacuum_pressure(void *handle){

            // node-0 loads csv file
            if(myid == 0){

                int     i_time;
                
                int     number_of_lines = 0;
                
                char    buffer[1024], *rest_of_buffer, *rest_of_line; 
                
                char    *line_token = NULL, *col_token = NULL;
                
                FILE    *f_probe = fopen("./data/probe/plant_degas.csv", "r");
                
                if(!f_probe){
                    
                    rcfd_report0(handle, 0, 2, "\n_load_vacuum_pressure: Could not open file");
                    
                    return;
                }

                while(fgets(buffer, 1024, f_probe)){
                    
                    line_token = strtok(buffer, "\n");
                    
                    while(line_token != NULL){
                        
                        number_of_lines++;
                        
                        line_token = strtok(NULL, "\n");
                    }
                }

                _vacuum_pressure =  (double*)malloc((number_of_lines - 1) * sizeof(double));

                for(i_time = 0; i_time < (number_of_lines - 1); i_time++){
                    
                    _vacuum_pressure[i_time] = 0.0;
                }

                i_time = 0;
                
                number_of_lines = 0;
                
                rewind(f_probe);
                
                while(fgets(buffer, 1024, f_probe)){
                    
                    line_token = strtok_r(buffer, "\n", &rest_of_buffer);
                    
                    while(line_token != NULL){
                        
                        if(number_of_lines > 0){
                            
                            col_token = strtok_r(line_token, ";", &rest_of_line);   // first column is not used
                            
                            col_token = strtok_r(NULL, ";", &rest_of_line);
                            
                            if(col_token != NULL) sscanf(col_token, "%lf", &_vacuum_pressure[i_time]);
                            else Message ("\n col_token == NULL");
                            
                            // convert (mbar) to (Pa)
                            _vacuum_pressure[i_time] *= 100.;
                            
                            i_time++;
                        }
                        
                        number_of_lines++;
                        
                        line_token = strtok_r(NULL, "\n", &rest_of_buffer);
                    }
                }

                fclose(f_probe);
                
                _number_of_probe_values = number_of_lines - 1;
            }

            // node-0 shares probe values with other nodes
            {
                
                if(myid == 0){
                    
                    int i_node;
                    
                    for(i_node = 1; i_node < (node_last + 1); i_node++){
                        
                        PRF_CSEND_INT(i_node, &_number_of_probe_values, 1, myid);
                        
                        PRF_CSEND_REAL(i_node, _vacuum_pressure, _number_of_probe_values, myid);
                    }
                }
                
                if(myid > 0){
                    
                    PRF_CRECV_INT(node_zero, &_number_of_probe_values, 1, node_zero);
                    
                    _vacuum_pressure =  (double*)malloc(_number_of_probe_values * sizeof(double));

                    PRF_CRECV_REAL(node_zero, _vacuum_pressure, _number_of_probe_values, node_zero);
                }
            }
            
            _probe_values_loaded = 1;
            
            rcfd_report0(handle, 0, 2, "\n_load_vacuum_pressure: %d time-stamps\n", _number_of_probe_values);   
        }
        
#endif

#endif

    /* user dictionaries */
    /*************************************************************************************/

#if 1

    void user_set_solver_dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "report_priority", 2);  // RP_INFO

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 10);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 50);
        
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 10);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "balance_correction_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "control_conc_sum_on", 0);
        
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "calibration_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "shifts_from_displacement_fields_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "single_phase_vof", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "single_phase_vof_id", 0);
        
    }

    void user_set_calibration_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Calibration_Dict", -1, -1, -1, "calibration_pruning_on", 1);

        rcfd_set_dict_property_i(handle, "Calibration_Dict", -1, -1, -1, "calibration_min_shifts_after_pruning", 2);

        rcfd_set_dict_property_r(handle, "Calibration_Dict", -1, -1, -1, "calibration_pruning_weight", 0.05);
#endif
    }
    
    void user_set_phase_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, steel, -1, "number_of_data", 6);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, steel, -1, "density", 7800.0);

        //  perform rCFD just for the steel-phase of Fluent's VOF simulations
        //  (i.e. no C2C patterns for the gas phase in the freeboard)
        
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, steel, -1, "number_of_user_vars",_number_of_offgas_specs); 
#endif
    }

    void user_set_tracer_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Tracer_Dict", -1, -1, -1, "format", "guide_by_value_format");

        rcfd_set_dict_property_i(handle, "Tracer_Dict", -1, -1, -1, "conservative_cross_partition_shifts_on", 0);
#endif
    }

    void user_set_rec_dict(void *handle)
    {
        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "quarter_jumps_format");
    }

    void user_set_data_dict(void *handle)
    {
#if RP_NODE
        int i_spec;
        
        for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec++){

            rcfd_set_dict_property_s(handle, "Data_Dict", -1, steel, i_spec, "type", "concentration_data");

            rcfd_set_dict_property_r(handle, "Data_Dict", -1, steel, i_spec, "face_swap_diffusion", 0.01);
        }
#endif
    }

    void user_set_cell_dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_cell_dict(handle, i_layer);

        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_rec_user_vars", 1);
   
        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_user_vars", 1);
#endif
    }

    void user_set_face_dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_face_dict(handle, i_layer);
#endif
    }

#endif

    /* user initialization */
    /*************************************************************************************/

#if 1

    void user_set_rec_vars(void *handle, const int i_layer)
    {
#if RP_NODE      

#if 1
        int     i_fluent_cell, i_thread, i_cell, i_rec_user, i_UDMI;
        
        int     area_cell_count;
        
        double  **rec_user = NULL;
        
        Thread  *t;
        
        Domain  *d = Get_Domain(1);
#endif      
        
        // access rcfd vars
        {
            rec_user = rcfd_get_cell_rec_user(handle, i_layer, 0);
            
            if(rec_user == NULL){
                
                Message("\nERROR user_set_rec_vars (%d): rec_user == NULL", myid);
            }
        }
        
        // assign rec_user var
        {
            area_cell_count = 0;
            
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_rec_user = 0;
                
                i_UDMI = 0; // alpha_b
                
                rec_user[i_cell][i_rec_user] = C_UDMI(i_fluent_cell, t, i_UDMI); 
                
                if(rec_user[i_cell][i_rec_user] > 0.0){
                    
                    area_cell_count++;
                }

            }end_c_loop_int(i_fluent_cell, t)}}
            
            area_cell_count = PRF_GISUM1(area_cell_count);
        }
        
        Message0("\nuser_set_rec_vars, area_cell_count %d\n", area_cell_count);
        
#endif
    }
    
    void user_init_data(void *handle, const short i_layer)
    {
#if RP_NODE

#if 1   // local vars

        int     i_cell, i_phase;

        int     int_cell_count;

        double  **steel_data = NULL;
#endif

        // access vars
        {
            int_cell_count = rcfd_get_int_cell_count(handle, i_layer);
            
            i_phase = steel;

            steel_data = rcfd_get_cell_data(handle, i_layer, i_phase);
            
            if(steel_data == NULL){
                
                rcfd_report0(handle, 0, 4, "\nuser_post: access data failed");
                
                return;
            }
            
        }

        // initialize data
        for(i_cell = 0; i_cell < int_cell_count; i_cell ++){

            steel_data[i_cell][c_N] = N_INIT;
            steel_data[i_cell][c_H] = H_INIT;
            steel_data[i_cell][c_C] = C_INIT;
            steel_data[i_cell][c_O] = O_INIT;
            steel_data[i_cell][c_Al] = AL_INIT;
            steel_data[i_cell][c_Al2O3] = AL2O3_INIT;
        }   

        rcfd_report0(handle, 0, 2, "\nuser_init_data");
        
        _load_vacuum_pressure(handle); // to be shifted to user_init (not user_init_data)
#endif
    }

#endif

    /* user data access */
    /*************************************************************************************/

#if 1

    void user_access_data_before_shift(void *handle, const short i_phase)
    {
#if RP_NODE
    
#if 1   /* local vars */

        int     i_layer, i_cell, i_spec, i_off, i_frame, i_time;

        int     int_cell_count;

        double  per_node_Al_add, add_Al_mass_per_vol, steel_density, global_time, global_timestep; 
        
        double  vof_cuttoff, dm_O2Al, C_mass_global, steel_mass; 
        
        double  cell_area, cell_mass, reaction_potential_hetero, reaction_potential_homo, dm_CO;

        double  *cell_volume = NULL, *available_mass = NULL, *dm = NULL, *acc_dm = NULL, *offgas = NULL;

        double  **cell_center = NULL, **steel_data = NULL, **vof = NULL, **rec_user = NULL, **user = NULL;
#endif

        // 1. access rCFD vars, aloc local vars, sanity check, init
        {
            i_layer = 0;

            int_cell_count = rcfd_get_int_cell_count(handle, i_layer);

            i_frame = rcfd_get_rec_global_frame(handle);

            steel_data = rcfd_get_cell_data(handle, i_layer, i_phase);

            vof = rcfd_get_cell_vof(handle, i_layer, i_frame);

            steel_density = rcfd_get_phase_density(handle, steel);

            global_time = rcfd_get_time(handle);
            
            global_timestep = rcfd_get_global_timestep(handle);
            
            vof_cuttoff = rcfd_get_vof_cutoff_limit(handle);
           
            rec_user = rcfd_get_cell_rec_user(handle, i_layer, i_frame);
            
            user = rcfd_get_cell_user(handle, i_layer);
            
            cell_center = rcfd_get_cell_center(handle, i_layer);
            
            cell_volume = rcfd_get_cell_volume(handle, i_layer);

            available_mass = (double*)malloc(_number_of_steel_spec * sizeof(double));
            
            dm = (double*)malloc(_number_of_steel_spec * sizeof(double));
            
            acc_dm = (double*)malloc(_number_of_steel_spec * sizeof(double));
            
            offgas = rcfd_get_phase_user(handle, i_phase);      // will be stored in phase.user for rcfd_post
            
            if(_global_Al_add_volume < 0.0) _global_Al_add_volume = _init_global_Al_add_volume(int_cell_count, cell_center, cell_volume);
            
if(!_foam_area_initialized) _init_foam_area(int_cell_count, user, cell_center, cell_volume);    // better move to user_data_init
            
            // sanity checks
            if( (rec_user == NULL) || (user == NULL) || (steel_data == NULL) || (vof == NULL) || 
                
                (cell_center == NULL) || (cell_volume == NULL) || (available_mass == NULL) ||
                
                (dm == NULL) || (acc_dm == NULL) || (offgas == NULL)){
                
                rcfd_report0(handle, 0, 4, "\nuser_access_data_before_shift: var NULL pointer exists");
                
                return;
            }
            if(i_phase != steel){
                
                rcfd_report0(handle, 0, 4, "\nuser_access_data_before_shift: i_phase != steel");
                
                return;
            }
            
            // init per node offgas, acc_dm
            {
                for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec++) acc_dm[i_spec] = 0.0;
                
                for(i_off = 0; i_off < _number_of_offgas_specs; i_off++) offgas[i_off] = 0.0;
            }
            
        }

        // 2. event. add aluminium
        {
            // set flag
            if(_mean_C_conc < TARGET_C_CONC){
            
                _add_Al_flag = 1;
                
                if(_add_Al_start_time < 0.0) _add_Al_start_time = global_time;
                
                if((global_time - _add_Al_start_time) > ADD_AL_DURATION) _add_Al_flag = 0;
            }
            
            // add Al
            {
                per_node_Al_add = 0.0;
                
                if(_add_Al_flag){

                    add_Al_mass_per_vol = ADD_AL_MASSRATE * global_timestep / _global_Al_add_volume;   // assume const _global_add_Al_volume (vof == 1)
                    
                    for(i_cell = 0; i_cell < int_cell_count; i_cell++){
                        
                        if(_inside_Al_add_region(cell_center[i_cell])){ 
                        
                            dm[c_Al] = cell_volume[i_cell] * add_Al_mass_per_vol;   // (kg)
                            
                            available_mass[c_Al] = steel_data[i_cell][c_Al] * cell_volume[i_cell] * vof[i_cell][steel] * steel_density;
                            
                            // event add limit to not overfill cells
                            
                            steel_data[i_cell][c_Al] = (available_mass[c_Al] + dm[c_Al]) / (cell_volume[i_cell] * vof[i_cell][steel] * steel_density);
                            
                            per_node_Al_add += dm[c_Al];      // per-node accumulation
                        }
                    }

                    acc_dm[c_Al] = per_node_Al_add;
                }
            }
        }

        // 3.a. calc. equilibrium conc (at the moment, _N_eq ... is calc. as global scalar -> not per-cell)
        {
            i_time = (int)floor(global_time);
            
            if((i_time >= 0) && (i_time < _number_of_probe_values)){
                
                _N_eq = N_EQ_CONST * sqrt(_vacuum_pressure[i_time]);
            
                _H_eq = H_EQ_CONST * sqrt(_vacuum_pressure[i_time]);
            }
        }
        
        // 3.b. calculate reaction rates, adjust conc and balances
        {
            
            // cal per cell reaction turnover
            {
                steel_mass = 0.0; 
                
                for(i_cell = 0; i_cell < int_cell_count; i_cell ++){
                    
                    cell_mass = 0.0;
                    
                    if(vof[i_cell][steel] > vof_cuttoff){
                    
                        // cell_area, reaction_potential, available_mass
                        {
                            cell_area = user[i_cell][u_foam_area] * vof[i_cell][steel];  // might also include alpha_b in future 
                            
                            cell_mass = cell_volume[i_cell] * vof[i_cell][steel] * steel_density;
                            
                            reaction_potential_hetero = REACT_TRANS_COEFF * cell_area * cell_mass * global_timestep; // (kg)
                            
                            reaction_potential_homo = REACT_TRANS_COEFF_HOMO * cell_mass * global_timestep;
                            
                            for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec++){
                                
                                if(steel_data[i_cell][i_spec] > SMALL_CONC_VALUE)
                                
                                    available_mass[i_spec] = steel_data[i_cell][i_spec] * cell_volume[i_cell] * vof[i_cell][steel] * steel_density;
                                else
                                
                                    available_mass[i_spec] = 0.0;
                                    
                                dm[i_spec] = 0.0;
                            }
                        }
                        
                        // calc individual reaction rates, per react limitations
                        {
                            
                            // de-N
                            if(steel_data[i_cell][c_N] > SMALL_CONC_VALUE){
                            
                                dm[c_N] = -(steel_data[i_cell][c_N] - _N_eq) * reaction_potential_hetero;   // (kg, neg)
                                
                                if(dm[c_N] > 0.0) dm[c_N] = 0.0;
                                
                                if((available_mass[c_N] + dm[c_N]) < 0.0 ) dm[c_N] = - available_mass[c_N];
                                
                                offgas[o_N2] -= dm[c_N];    // (kg, pos)
                            }
                            
                            // de-H
                            if(steel_data[i_cell][c_H] > SMALL_CONC_VALUE){
                            
                                dm[c_H] = -(steel_data[i_cell][c_H] - _H_eq) * reaction_potential_hetero; // (kg, neg)
                                
                                if(dm[c_H] > 0.0) dm[c_H] = 0.0;
                                
                                if((available_mass[c_H] + dm[c_H]) < 0.0 ) dm[c_H] = - available_mass[c_H];
                                
                                offgas[o_H2] -= dm[c_H];
                            }
                            
                            // O + C -> CO (OLD)
                            if((0==1) && (available_mass[c_C] > SMALL_CONC_VALUE) && (available_mass[c_O] > SMALL_CONC_VALUE)){
                                
                                dm_CO =  (steel_data[i_cell][c_C] * steel_data[i_cell][c_O] - C_O_EQ) * reaction_potential_hetero;
                                
                                if(dm_CO < 0.0) dm_CO = 0.0;
                                
                                dm[c_C] = -C_MOL / CO_MOL * dm_CO;    // neg
                                
                                dm[c_O] = -O_MOL / CO_MOL * dm_CO;    // neg
                                
                                if((available_mass[c_C] + dm[c_C]) < 0.0){
                                    
                                    dm[c_C] = -available_mass[c_C];     // neg
                                    
                                    dm_CO = -CO_MOL / C_MOL * dm[c_C];    // pos
                                    
                                    dm[c_O] = -O_MOL / CO_MOL * dm_CO;    // neg
                                }

                                if((available_mass[c_O] + dm[c_O]) < 0.0){
                                    
                                    dm[c_O] = -available_mass[c_O];     // neg
                                    
                                    dm_CO = -CO_MOL / O_MOL * dm[c_O];    //pos
                                    
                                    dm[c_C] = -C_MOL / CO_MOL * dm_CO;    // neg
                                }
                                
                                offgas[o_CO] += dm_CO;  // pos
                            }
                            
                            // C + O -> CO
                            if(steel_data[i_cell][c_C] > SMALL_CONC_VALUE){

                                dm[c_C] = -(steel_data[i_cell][c_C] - C_EQ) * reaction_potential_hetero; // (kg, neg)
                                
                                if(dm[c_C] > 0.0) dm[c_C] = 0.0;
                                
                                if((available_mass[c_C] + dm[c_C]) < 0.0 ) dm[c_C] = - available_mass[c_C];
                                
                                dm[c_O] = O_MOL/C_MOL * dm[c_C];  // (neg)
                                
                                offgas[o_CO] -= (dm[c_C] + dm[c_O]);    // (kg, pos)
                            }
                                
                            // Al -> AL2O3 (OLD)
                            if((0==1) && (steel_data[i_cell][c_Al] > SMALL_CONC_VALUE) && (steel_data[i_cell][c_O] > SMALL_CONC_VALUE)){
                                
                                dm[c_Al2O3] =  (steel_data[i_cell][c_Al] * steel_data[i_cell][c_Al] *
                                
                                    steel_data[i_cell][c_O] * steel_data[i_cell][c_O] * steel_data[i_cell][c_O]) * reaction_potential_homo;
                                
                                dm[c_Al] = -AL_MOL / AL2O3_MOL * dm[c_Al2O3];
                                
                                dm[c_O] = -O_MOL / AL2O3_MOL * dm[c_Al2O3];
                                
                                if((available_mass[c_Al] + dm[c_Al]) < 0.0){
                                    
                                    dm[c_Al] = -available_mass[c_Al];
                                    
                                    dm[c_Al2O3] = -AL2O3_MOL / AL_MOL * dm[c_Al];
                                    
                                    dm[c_O] = -O_MOL / AL2O3_MOL * dm[c_Al2O3];
                                }

                                if((available_mass[c_O] + dm[c_O]) < 0.0){
                                    
                                    dm[c_O] = -available_mass[c_O];
                                    
                                    dm[c_Al2O3] = -AL2O3_MOL / O_MOL * dm[c_O];
                                    
                                    dm[c_Al] = -AL_MOL / AL2O3_MOL * dm[c_Al2O3];
                                }
                            }

                            // Al -> AL2O3
                            if((steel_data[i_cell][c_Al] > SMALL_CONC_VALUE) && (steel_data[i_cell][c_O] > SMALL_CONC_VALUE)){
                                
                                dm_O2Al = -(steel_data[i_cell][c_O] - 0.0) * reaction_potential_homo;   // (kg, neg)
                                
                                if(dm_O2Al > 0.0) dm_O2Al = 0.0;
                                
                                if((available_mass[c_O] + dm[c_O] + dm_O2Al) < 0.0 ) dm_O2Al = - (available_mass[c_C] +  dm[c_O]);  // neg
                                
                                dm[c_Al] = (2.0 * AL_MOL) / (3.0 * O_MOL) * dm_O2Al;  // neg
                                
                                if((available_mass[c_Al] + dm[c_Al]) < 0.0){
                                    
                                    dm[c_Al] = -available_mass[c_Al];   // neg
                                    
                                    dm_O2Al = (3.0 * O_MOL) / (2.0 * AL_MOL) * dm[c_Al]; // neg
                                }
                                
                                dm[c_O] += dm_O2Al;
                                
                                dm[c_Al2O3] = -AL2O3_MOL / (3.0 * O_MOL) * dm[c_O];   // (kg, pos)
                            }
                            
                        }
                        
                        // change concs, update acc_dm
                        {
                            for (i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                                
                                steel_data[i_cell][i_spec] = (steel_data[i_cell][i_spec] * cell_mass + dm[i_spec]) / cell_mass;
                                
                                acc_dm[i_spec] += dm[i_spec];
                            }
                        }
                    
                    }
                
                    steel_mass += cell_mass;
                }
            }
            
            rcfd_set_balance_mass_source_each(handle, steel, acc_dm);
        }
        
        // 4. calc _mean_C_conc
        {
            C_mass_global = rcfd_get_balance_mass_integral_global(handle, steel, c_C);
            
            steel_mass = PRF_GRSUM1(steel_mass);
            
            if(steel_mass > 0.0) _mean_C_conc = C_mass_global / steel_mass;
            
            else _mean_C_conc = C_INIT;
        }

        // 5. free local vars
        {
            
            free(available_mass);
            
            free(acc_dm); free(dm);
        }

        rcfd_report0(handle, 0, 2, "\nuser_access_data_before_shift");

#endif
    }
    
    void user_post(void *handle)
    {
#if RP_NODE

#if 1   /* local vars */

        int     i_layer, i_cell, i_thread, i_UDMI, i_fluent_cell, i_spec, i_off, i_frame, i_time;
        
        int     int_cell_count;
        
        double  global_time, steel_density, steel_mass, vof_cutoff_limit;
        
        double  *mass = NULL, *mean_conc = NULL, *cell_volume = NULL, *offgas = NULL;
        
        double  *conc_min = NULL, *conc_max = NULL, *conc_vc_mean = NULL;

        double  **steel_data = NULL, **vof = NULL, **rec_user = NULL, **cell_center = NULL;

        Domain  *d = Get_Domain(1);

        Thread  *t;

        FILE    *f_out = NULL;
#endif

        global_time = rcfd_get_time(handle);
        
        if(global_time >= (_last_monitor_time + _monitor_time_interval)){
            
            _last_monitor_time = global_time;
            
            // 1. access rCFD vars, init local vars
            {
                i_layer = 0;

                i_frame = rcfd_get_rec_global_frame(handle);
                
                int_cell_count = rcfd_get_int_cell_count(handle, i_layer);
                
                steel_density = rcfd_get_phase_density(handle, steel);
                
                vof_cutoff_limit = rcfd_get_vof_cutoff_limit(handle);

                cell_volume = rcfd_get_cell_volume(handle, i_layer);
                
                cell_center = rcfd_get_cell_center(handle, i_layer);
                
                offgas = rcfd_get_phase_user(handle, steel);
                
                steel_data = rcfd_get_cell_data(handle, i_layer, steel);

                vof = rcfd_get_cell_vof(handle, i_layer, i_frame);
                
                rec_user = rcfd_get_cell_rec_user(handle, i_layer, i_frame);
                
                if((rec_user == NULL) || (steel_data == NULL) || (vof == NULL) || (offgas == NULL)){
                    
                    rcfd_report0(handle, 0, 4, "\nuser_post: var NULL pointer exists");
                    
                    return;            
                }
            }

            // 2. nodes write data to UDMI
            {

                thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                    i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                    i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                    i_UDMI = 0;     /* start index */

                    for(i_spec = 0; i_spec < _number_of_steel_spec; ++i_spec){

                        C_UDMI(i_fluent_cell, t, (i_UDMI + i_spec)) = steel_data[i_cell][i_spec] * vof[i_cell][steel];
                    }

                    C_UDMI(i_fluent_cell, t, _number_of_steel_spec) = vof[i_cell][steel];
                    
                    C_UDMI(i_fluent_cell, t, (i_UDMI + _number_of_steel_spec + 1)) = rec_user[i_cell][0];

                }end_c_loop_int(i_fluent_cell, t)}}
            }

            // 3. write offgas
            {
                for(i_off = 0; i_off < _number_of_offgas_specs; i_off++){
                    
                    offgas[i_off] = PRF_GRSUM1(offgas[i_off]);
                }

                if(myid == 0){

                    if(_monitor_offgas_initialized == 0){

                        f_out = fopen("./monitor_offgas.out","w");

                        _monitor_offgas_initialized = 1;
                    }
                    else{
                        
                        f_out = fopen("./monitor_offgas.out","a");
                    }

                    if(f_out == NULL){

                        rcfd_report0(handle, 0, 4, "\nuser_post: could not open file");

                        return;
                    }

                    fprintf(f_out, "%e ", global_time);
                    
                    for(i_off = 0; i_off < _number_of_offgas_specs; i_off++){
                        
                        fprintf(f_out, "%e ", offgas[i_off]);
                    }
                    
                    fprintf(f_out, "\n");

                    fclose(f_out);
                }
            }

            // 4. write mean conc
            {
                mass = (double*)malloc(_number_of_steel_spec * sizeof(double));
                
                mean_conc = (double*)malloc(_number_of_steel_spec * sizeof(double));
                
                for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                    
                    mass[i_spec] = 0.0;
                    
                    mean_conc[i_spec] = 0.0;
                }
                
                steel_mass = 0.0;
                
                for(i_cell = 0; i_cell < int_cell_count; i_cell ++){
                    
                    if(vof[i_cell][steel] > vof_cutoff_limit){
                    
                        steel_mass += cell_volume[i_cell] * vof[i_cell][steel] * steel_density;
                        
                        for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                            
                            mass[i_spec] += steel_data[i_cell][i_spec] * cell_volume[i_cell] * vof[i_cell][steel] * steel_density;
                        }
                    }
                }
                
                steel_mass = PRF_GRSUM1(steel_mass);
                
                for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                    
                    mass[i_spec] = PRF_GRSUM1(mass[i_spec]);
                }
                
                if(steel_mass > 0.0){
                    
                    for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                        
                        mean_conc[i_spec] = mass[i_spec] / steel_mass;
                    }
                }
                else{
                    
                    for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                        
                        mean_conc[i_spec] = 0.0;
                    }
                }
                
                // write mean_conc's
                if(myid == 0){

                    if(_monitor_conc_initialized == 0){

                        f_out = fopen("./monitor_conc.out","w");

                        _monitor_conc_initialized = 1;
                    }
                    else{
                        
                        f_out = fopen("./monitor_conc.out","a");
                    }

                    if(f_out == NULL){

                        rcfd_report0(handle, 0, 4, "\nuser_post: could not open file");

                        return;
                    }

                    fprintf(f_out, "%e ", global_time);
                    
                    for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                        
                        fprintf(f_out, "%e ", mean_conc[i_spec]);
                    }
                    
                    fprintf(f_out, "\n");

                    fclose(f_out);
                }
    
                free(mass); free(mean_conc);
            }

            // 5. write _vacuum_pressure
            {

                if(myid == 0){

                    if(_monitor_vacuum_pressure_initialized == 0){

                        f_out = fopen("./monitor_vacuum_pressure.out","w");

                        _monitor_vacuum_pressure_initialized = 1;
                    }
                    else{
                        
                        f_out = fopen("./monitor_vacuum_pressure.out","a");
                    }

                    if(f_out == NULL){

                        rcfd_report0(handle, 0, 4, "\nuser_post: could not open file");

                        return;
                    }

                    i_time = (int)floor(global_time);
                    
                    if((i_time >= 0) && (i_time < _number_of_probe_values)){                
                    
                        fprintf(f_out, "%e %e", global_time, _vacuum_pressure[i_time]);
                        
                        fprintf(f_out, "\n");
                    }

                    fclose(f_out);
                }
            }           

            // 6. write min/max and conc_vc_mean
            {
                mass = (double*)malloc(_number_of_steel_spec * sizeof(double));
                
                conc_min = (double*)malloc(_number_of_steel_spec * sizeof(double));
                conc_max = (double*)malloc(_number_of_steel_spec * sizeof(double));
                
                conc_vc_mean = (double*)malloc(_number_of_steel_spec * sizeof(double));
                
                for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                    
                    mass[i_spec] = 0.0;
                    
                    conc_min[i_spec] = 1e10;
                    conc_max[i_spec] = 0.0;
                    
                    conc_vc_mean[i_spec] = 0.0;
                }
                
                steel_mass = 0.0;
                
                for(i_cell = 0; i_cell < int_cell_count; i_cell ++){
                    
                    if(vof[i_cell][steel] > vof_cutoff_limit){
                        
                        if(cell_center[i_cell][2] >= Z_VC_BOTTOM){
                            
                            steel_mass += cell_volume[i_cell] * vof[i_cell][steel] * steel_density;
                    
                            for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                                
                                mass[i_spec] += steel_data[i_cell][i_spec] * cell_volume[i_cell] * vof[i_cell][steel] * steel_density;
                            
                                if(conc_min[i_spec] > steel_data[i_cell][i_spec]) conc_min[i_spec] = steel_data[i_cell][i_spec];
                                if(conc_max[i_spec] < steel_data[i_cell][i_spec]) conc_max[i_spec] = steel_data[i_cell][i_spec];
                            }                               
                        }
                    }
                }
                
                // write conc min/max
                if(myid == 0){

                    if(_monitor_conc_minmax_initialized == 0){

                        f_out = fopen("./monitor_conc_minmax.out","w");

                        _monitor_conc_minmax_initialized = 1;
                    }
                    else{
                        
                        f_out = fopen("./monitor_conc_minmax.out","a");
                    }

                    if(f_out == NULL){

                        rcfd_report0(handle, 0, 4, "\nuser_post: could not open file");

                        return;
                    }

                    fprintf(f_out, "%e ", global_time);
                    
                    for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                        
                        fprintf(f_out, "%e %e ", conc_min[i_spec], conc_max[i_spec]);
                    }
                    
                    fprintf(f_out, "\n");

                    fclose(f_out);
                }
                
                steel_mass = PRF_GRSUM1(steel_mass);
                
                for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                    
                    mass[i_spec] = PRF_GRSUM1(mass[i_spec]);
                }
                
                if(steel_mass > 0.0){
                    
                    for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                        
                        conc_vc_mean[i_spec] = mass[i_spec] / steel_mass;
                    }
                }
                else{
                    
                    for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                        
                        conc_vc_mean[i_spec] = 0.0;
                    }
                }
                
                // write conc_vc_mean
                if(myid == 0){

                    if(_monitor_conc_vc_mean_initialized == 0){

                        f_out = fopen("./monitor_conc_vc_mean.out","w");

                        _monitor_conc_vc_mean_initialized = 1;
                    }
                    else{
                        
                        f_out = fopen("./monitor_conc_vc_mean.out","a");
                    }

                    if(f_out == NULL){

                        rcfd_report0(handle, 0, 4, "\nuser_post: could not open file");

                        return;
                    }

                    fprintf(f_out, "%e ", global_time);
                    
                    for(i_spec = 0; i_spec < _number_of_steel_spec; i_spec ++){
                        
                        fprintf(f_out, "%e ", conc_vc_mean[i_spec]);
                    }
                    
                    fprintf(f_out, "\n");

                    fclose(f_out);
                }
    
                free(mass); free(conc_vc_mean); free(conc_min); free(conc_max);
            }

        }

        rcfd_report0(handle, 0, 2, "\nuser_post");
#endif
    }

#endif

    /* register user functions */
    /*************************************************************************************/

    void user_register_functions(void *handle)
    {
        REGISTER_RCFD_UDF( user_set_solver_dict );
        REGISTER_RCFD_UDF( user_set_calibration_dict );
        REGISTER_RCFD_UDF( user_set_phase_dict );
        REGISTER_RCFD_UDF( user_set_tracer_dict );
        REGISTER_RCFD_UDF( user_set_rec_dict );
        REGISTER_RCFD_UDF( user_set_cell_dict );
        REGISTER_RCFD_UDF( user_set_face_dict );
        REGISTER_RCFD_UDF( user_set_data_dict );
        
        REGISTER_RCFD_UDF( user_set_rec_vars );
        REGISTER_RCFD_UDF( user_init_data );
        
        REGISTER_RCFD_UDF( user_access_data_before_shift );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
