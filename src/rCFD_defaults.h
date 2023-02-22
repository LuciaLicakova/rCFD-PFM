#ifndef RCFD_DEFAULTS
#define RCFD_DEFAULTS

#include "udf.h"
#include <sys/stat.h>
#include "rCFD_macros.h"
#include "rCFD_globals.h"
#include "rCFD_types.h"

#include <time.h>
#include <stdio.h>
#include <stdlib.h>

/* (C)  2021-..
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    #define     Global_Version_Year     2023
    #define     Global_Version_Month    02

    enum{
        no_verbose,
        low_verbose,
        high_verbose
    };

    #define     Global_Verbose          low_verbose


    /* A. default Dicts */

    void default_Solver_Dict(void)
    {
        Solver_Dict.version_year =     Global_Version_Year;
        Solver_Dict.version_month =    Global_Version_Month;

        Solver_Dict.verbose =          Global_Verbose;

        Solver_Dict.profiling_on =         1;
        
        Solver_Dict.mode = run_mode;

        Solver_Dict.number_of_frames =     1;
        Solver_Dict.number_of_states =     1;
        Solver_Dict.number_of_phases =     1;
        Solver_Dict.number_of_islands =    1;
        Solver_Dict.number_of_layers =     1;
        Solver_Dict.number_of_runs =       1;

        Solver_Dict.recurrence_process_on =     1;
        Solver_Dict.data_convection_on =        1;
        Solver_Dict.face_swap_diffusion_on =    1;
        Solver_Dict.local_diff_on =             0;
        Solver_Dict.parallel_diffusion_on =     1;
        Solver_Dict.data_binarization_on =      0;
        Solver_Dict.data_drifting_on =          0;
        Solver_Dict.balance_correction_on =     1;
        Solver_Dict.on_the_fly_post_on =        1;

        Solver_Dict.analyse_CFD_count = 0;

        Solver_Dict.max_number_of_cells_per_time_step = 10;

        Solver_Dict.time_steps_per_monitoring_interval =   10;
        Solver_Dict.start_time_for_monitoring =            0.0;
        
        Solver_Dict.vof_cutoff_limit =  1.0e-4;

        Solver_Dict.min_number_of_cells_per_layer =     100;
        Solver_Dict.max_number_of_faces_per_cell =      100;
        Solver_Dict.max_number_of_children =            100;
        Solver_Dict.number_redist_loops_per_layer =     5;

        Solver_Dict.C2C_loading_reduction =    1;

        Solver_Dict.global_time_step = 1.0;

        Solver_Dict.max_fill_loops =   10;

        Solver_Dict.face_swap_max_per_loop =   (1./8.);
        Solver_Dict.face_swap_min =            (1./64.);
        Solver_Dict.face_swap_max_loops =      4;

        Solver_Dict.number_of_drift_loops =    1;

        Solver_Dict.balance_correction_update = 1;
        Solver_Dict.control_conc_sum_on = 1;

    }

    void default_File_Dict(void)
    {

        /* Node-0 generates folder structure */
        if(myid == 0){

            short directory_error_indicator = 0;

            directory_error_indicator += mkdir("./data",0777);
            directory_error_indicator += mkdir("./data/tmp",0777);
            directory_error_indicator += mkdir("./data/vof",0777);
            directory_error_indicator += mkdir("./data/local_diff",0777);
            directory_error_indicator += mkdir("./data/c2c",0777);
            directory_error_indicator += mkdir("./rec",0777);
            directory_error_indicator += mkdir("./post",0777);

            if(directory_error_indicator != 0){

                Message0("\n\nWARNING default_File_Dict: could not create all sub-directories (maybe because they already exist)\n");
            }
        }

        File_Dict.tracer_start_position_filename   =   "./data/tmp/tracer_start_pos.inj";

        File_Dict.C2C_filename =                       "./data/c2c/c2c";

        File_Dict.Prep_Transscript_filename =          "./rCFD_prep.trn";

        File_Dict.Run_Transscript_filename =           "./rCFD_run.trn";

        File_Dict.Norm_filename =                      "./data/tmp/norm";

        File_Dict.vof_filename =                       "./data/vof/vof";

        File_Dict.local_diff_filename =                "./data/local_diff/local_diff";
        
        File_Dict.Jump_filename =                      "./rec/jump";

        File_Dict.Matrix_filename =                    "./rec/matrix";

        File_Dict.Balance_filename =                   "./post/balance_monitor.out";

        File_Dict.Rec_Frames_filename =                "./post/rec_frames_monitor.out";
    }

    void default_Phase_Dict(void)
    {
#if RP_NODE
        int i_phase;

        loop_phases{

            Phase_Dict[i_phase].number_of_data = 1;

            Phase_Dict[i_phase].number_of_concentration_data = 1;

            Phase_Dict[i_phase].time_step = Solver_Dict.global_time_step;

            Phase_Dict[i_phase].shift_probability = 1.0;

            Phase_Dict[i_phase].density = 1.0;

            Phase_Dict[i_phase].heat_capacity = 1.0;

            Phase_Dict[i_phase].reference_temperature = 300.0;

            Phase_Dict[i_phase].vof_max = 1.0;

            Phase_Dict[i_phase].hindered_drift_on = 0;

            Phase_Dict[i_phase].local_drift_on = 0;

            Phase_Dict[i_phase].d32_diam = 1.0;

            Phase_Dict[i_phase].number_of_user_vars = 0;

            Phase_Dict[i_phase].user = NULL;
        }
#endif
    }

    void default_Tracer_Dict(void)
    {
#if RP_NODE

        Tracer_Dict.format = guide_by_force_format;

        Tracer_Dict.number_of_Tracers_per_cell = 1;

        Tracer_Dict.region_of_interest_exists = 0;

        Tracer_Dict.ROI_x_min = 0.0;
        Tracer_Dict.ROI_x_max = 0.0;
        Tracer_Dict.ROI_y_min = 0.0;
        Tracer_Dict.ROI_y_max = 0.0;
        Tracer_Dict.ROI_z_min = 0.0;
        Tracer_Dict.ROI_z_max = 0.0;

        Tracer_Dict.coarse_graining = 1;

        int i_phase;

        loop_phases{

            Tracer_Dict.random_walk[i_phase] = 0;

            Tracer_Dict.random_walk_velocity_ratio[i_phase] = 0.1;
        }

        Tracer_Dict.C2C_format = c0_n0_c1_n1_w0;
        
        Tracer_Dict.avoid_information_lock_cells_on = 0;

        Tracer_Dict.conservative_cross_partition_shifts_on = 0;

#endif
    }

    void default_Norm_Dict(void)
    {
#if RP_NODE
        Norm_Dict.format = standard;

        Norm_Dict.coarse_graining = 1;

        Norm_Dict.larger_than_mean_norm_only = 0;
#endif
    }

    void default_Rec_Dict(void)
    {

        Rec_Dict.format = quarter_jumps_format;

        Rec_Dict.monitor_rec_frames_on = 0;

        if(Solver_Dict.number_of_phases == 1){

            Rec_Dict.adapt_vof_stitching_on = 0;
        }
        else{

            Rec_Dict.adapt_vof_stitching_on = 1;
        }

        Rec_Dict.min_seq_length = (int)((double)Solver_Dict.number_of_frames/25.);

        if(Rec_Dict.min_seq_length < 1){

            Rec_Dict.min_seq_length = 1;
        }

        Rec_Dict.max_seq_length = (int)((double)Solver_Dict.number_of_frames/4.);

        if(Rec_Dict.max_seq_length < 1){

            Rec_Dict.max_seq_length = 1;
        }

        Rec_Dict.off_diagonal_band_width = (int)((double)Solver_Dict.number_of_frames/10.);

        if(Rec_Dict.off_diagonal_band_width < 1){

            Rec_Dict.off_diagonal_band_width = 1;
        }

        Rec_Dict.number_of_adapt_vof_loops = 1;
    }

    void default_Data_Dict(void)
    {
#if RP_NODE
        int i_phase, i_data, i_dim;

        loop_phases{

            loop_data{

                Data_Dict[i_phase][i_data].type = generic_data;

                Data_Dict[i_phase][i_data].face_swap_diffusion = 1./8.;

                Data_Dict[i_phase][i_data].binarization_art_diff = 1./8.;

                Data_Dict[i_phase][i_data].drifting_data = 0;

                if(Solver_Dict.data_drifting_on){
                    
                    Data_Dict[i_phase][i_data].drift_velocity = (double*)malloc(3 * sizeof(double));
                    
                    loop_dim{
                        
                        Data_Dict[i_phase][i_data].drift_velocity[i_dim] = 0.0;
                    }
                }
                else{
                    
                    Data_Dict[i_phase][i_data].drift_velocity = NULL;
                }

                Data_Dict[i_phase][i_data].d1_diam = 1.0;

                Data_Dict[i_phase][i_data].d2_diam = 1.0;

                Data_Dict[i_phase][i_data].d3_diam = 1.0; 

                Data_Dict[i_phase][i_data].number_of_user_vars = 0;

                Data_Dict[i_phase][i_data].user = NULL;
            }
        }
#endif
    }

    void default_Balance_Dict(void)
    {
#if RP_NODE
        int i_phase, i_data;

        loop_phases{

            loop_data{

                Balance_Dict[i_phase][i_data].type = global_balancing;

                Balance_Dict[i_phase][i_data].max_correction_loops = 10;

                Balance_Dict[i_phase][i_data].accuracy_level = 0.01;

                Balance_Dict[i_phase][i_data].write_balance_to_file = 1;

                Balance_Dict[i_phase][i_data].write_balance_to_file_interval = 1;
            }
        }
#endif
    }

    void default_Topo_Dict(void)
    {
        Topo_Dict.Cell_Dict = NULL;

        Topo_Dict.Face_Dict = NULL;
    }

    void default_Cell_Dict_L0(void)
    {

#if 1   // local vars

        int     i_layer, i_fluent_cell;        
            
        int     number_of_int_cells, number_of_ext_cells;

        Domain  *d = Get_Domain(1);
        
        Thread  *t = NULL;
#endif
    
        i_layer = 0;
        
        // set number_of_int/ext_cells
        {
            number_of_int_cells = 0;
            
            number_of_ext_cells = 0;
            
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_all(i_fluent_cell, t){

                if(C_PART(i_fluent_cell, t) == myid){
                    
                    number_of_int_cells ++;
                }
                else{
                    
                    number_of_ext_cells ++;
                }

            }end_c_loop_all(i_fluent_cell, t)}}
            
        }

        // set Cell_Dict Vars
        {
            _Cell_Dict.number_of_int_cells = number_of_int_cells;

            _Cell_Dict.number_of_ext_cells = number_of_ext_cells;

            _Cell_Dict.number_of_cells = number_of_int_cells + number_of_ext_cells;

            _Cell_Dict.number_of_user_vars = 0;
        }
    }

    void default_Face_Dict_L0(void)
    {
        
#if 1   // local vars

        int     i_layer, i_fluent_face;        
            
        int     number_of_int_faces, number_of_ext_faces;
        
        int     c0, c1;

        Domain  *d = Get_Domain(1);
        
        Thread  *t = NULL, *ct0 = NULL, *ct1 = NULL;
#endif

        i_layer = 0;
        
        // set number_of_int/ext_faces
        {

            number_of_int_faces = 0;
            
            number_of_ext_faces = 0;
            
            thread_loop_f(t,d){if(THREAD_TYPE(t)==THREAD_F_INTERIOR){begin_f_loop(i_fluent_face, t){
                    
                c0 = (int)F_C0(i_fluent_face, t);

                c1 = (int)F_C1(i_fluent_face, t);
                
                ct0 = F_C0_THREAD(i_fluent_face, t);
                
                ct1 = F_C1_THREAD(i_fluent_face, t);

                if((c0 >= 0)&&(c1 >= 0)){

                    if((C_PART(c0, ct0) == myid) && (C_PART(c1, ct1) == myid)){
                    
                        number_of_int_faces ++;
                    }
                    else if((C_PART(c0, ct0) == myid) || (C_PART(c1, ct1) == myid)){
                        
                        number_of_ext_faces ++;
                    }
                }

            }end_f_loop(i_fluent_face, t)}}
            
        }
       
        // set Face_Dict vars
        {
            _Face_Dict.number_of_int_faces = number_of_int_faces;

            _Face_Dict.number_of_ext_faces = number_of_ext_faces;

            _Face_Dict.number_of_faces = (number_of_int_faces + number_of_ext_faces);
        }
        
    }

    /* B. default vars settings */

    void default_Solver(void)
    {
        Solver.current_state = 0;

        Solver.upcoming_state = 0;
    
        Solver.current_layer = 0;

        Solver.global_run_counter = 0;

        Solver.timestep_width = (double*)malloc(Solver_Dict.number_of_layers * sizeof(double));

        int i_layer;

        loop_layers{

            Solver.timestep_width[i_layer] = Solver_Dict.global_time_step * pow(2.0, (double) i_layer);
        }

        Solver.global_time = 0.0;

        Solver.balance_file_opened = 0;

        Solver.rec_frames_monitor_file_opened = 0;
        
        Solver.stopwatch = (clock_t*)malloc(_number_of_code_stopwatches * sizeof(clock_t));
        
        Solver.accumulated_time = (double*)malloc(_number_of_code_stopwatches * sizeof(double));
        
        int i_stopwatch;
        
        for(i_stopwatch = 0; i_stopwatch < _number_of_code_stopwatches; i_stopwatch++){
            
            Solver.stopwatch[i_stopwatch] = clock();
            
            Solver.accumulated_time[i_stopwatch] = 0.0;
        }
        
    }

    void default_Topo(void)
    {
#if RP_NODE
        Topo.Cell = NULL;

        Topo.Face = NULL;
#endif
    }

    void default_Fluent_Topo(void)
    {
#if RP_NODE

#if 1   // local vars

        int     i_layer, i_thread, i_fluent_cell, i_cell_int, i_cell_ext;
        
        int     max_fluent_cell_threads_id, number_of_fluent_cell_threads, max_fluent_cell_id;      

        Domain  *d = Get_Domain(1);

        Thread  *fluent_cell_thread = NULL;
        
#endif

        i_layer = 0;
        
        // get max_fluent_cell_threads_id, set Fluent_Topo.global_cell_thread_id
        {
            max_fluent_cell_threads_id = -1;
            
            number_of_fluent_cell_threads = 0;
            
            thread_loop_c(fluent_cell_thread, d){if(FLUID_CELL_THREAD_P(fluent_cell_thread)){
                
                if(max_fluent_cell_threads_id < THREAD_ID(fluent_cell_thread)){
                    
                    max_fluent_cell_threads_id = THREAD_ID(fluent_cell_thread);
                }
                
                number_of_fluent_cell_threads ++;
                
            }}
            
            Fluent_Topo.global_cell_thread_id = (int*)malloc((max_fluent_cell_threads_id + 1) * sizeof(int));
            
            i_thread = 0;
            
            thread_loop_c(fluent_cell_thread, d){if(FLUID_CELL_THREAD_P(fluent_cell_thread)){
                
                Fluent_Topo.global_cell_thread_id[THREAD_ID(fluent_cell_thread)] = i_thread;
                
                i_thread ++;
                
            }}
        }           
        
        // get max of i_fluent_cell, set Fluent_Topo.global_cell_id
        {
            max_fluent_cell_id = -1;
            
            thread_loop_c(fluent_cell_thread, d){if(FLUID_CELL_THREAD_P(fluent_cell_thread)){
                
                begin_c_loop_all(i_fluent_cell, fluent_cell_thread){
                    
                    if(max_fluent_cell_id < i_fluent_cell){
                        
                        max_fluent_cell_id = i_fluent_cell;
                    }
                    
                }end_c_loop_all(i_fluent_cell, fluent_cell_thread)
                
            }}
            
            Fluent_Topo.global_cell_id = malloc_i_2d(number_of_fluent_cell_threads, (max_fluent_cell_id + 1));
            
            i_cell_int = 0;
            
            i_cell_ext = 0;
            
            thread_loop_c(fluent_cell_thread, d){if(FLUID_CELL_THREAD_P(fluent_cell_thread)){
                
                i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(fluent_cell_thread)];
                
                begin_c_loop_all(i_fluent_cell, fluent_cell_thread){
                    
                    if(C_PART(i_fluent_cell, fluent_cell_thread) == myid){                      
                        
                        Fluent_Topo.global_cell_id[i_thread][i_fluent_cell] = i_cell_int;
                        
                        i_cell_int ++;
                    }
                    else{

                        Fluent_Topo.global_cell_id[i_thread][i_fluent_cell] = _Cell_Dict.number_of_int_cells + i_cell_ext;
                    
                        i_cell_ext ++;
                    }

                }end_c_loop_all(i_fluent_cell, fluent_cell_thread)
                
            }}

        }
        
#endif
    }
    
    void default_Cell_L0(void)
    {
#if RP_NODE

#if 1   // local vars

        int     i_layer, i_phase, i_thread, i_cell, i_fluent_cell, i_frame, i_user, i_data, i_dim, i_tmp;

        double  x[3];

        Domain  *d=Get_Domain(1);
        
        Thread  *t;
#endif

        i_layer = 0;
        
        // set Fluent based cell values (x, vol, dx)
        {           
            thread_loop_c(t, d){if(FLUID_CELL_THREAD_P(t)){
                
                i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(t)];
                        
                begin_c_loop_all(i_fluent_cell, t){
                                
                    // set _C.x, _C.volume, _C.grid_spacing
                    {
                        i_cell = Fluent_Topo.global_cell_id[i_thread][i_fluent_cell];
                        
                        C_CENTROID(x, i_fluent_cell, t);

                        loop_dim{

                            _C.x[i_cell][i_dim] = x[i_dim];
                        }

                        _C.volume[i_cell] = C_VOLUME(i_fluent_cell, t);

                        _C.grid_spacing[i_cell] = pow(_C.volume[i_cell], (1.0/3.0));
                    }
                
                }end_c_loop_all(i_fluent_cell,t)
            }}
        }
        
        loop_phases{

            loop_cells{

                _C.average_velocity[i_phase][i_cell] =  0.0;
                _C.crossing_time[i_phase][i_cell] =     0.0;
            }
        }

        loop_cells{

            _C.hit_by_other_cell[i_cell] = 0;
            _C.island_id[i_cell] = 0;

            _C.weight_after_shift[i_cell] = 0.0;
            _C.weight_after_swap[i_cell] =  0.0;
        }

        if(_C.vof != NULL){
        /* TODO: check, if _C.vof is needed in prep. mode */

            FILE    *f_in = NULL;
            char    file_name[80];

            int     i_state, i_tmp;

            if(Solver_Dict.number_of_phases == 1){

                i_phase = 0;

                loop_frames{

                    loop_cells{

                        _C.vof[_i_vof] = 1.0;
                    }
                }
            }
            else{

                if(Solver_Dict.mode == preparation_mode){

                    loop_phases{

                        loop_frames{

                            loop_cells{

                                if(i_phase == 0){

                                    _C.vof[_i_vof] = 1.0;
                                }
                                else{

                                    _C.vof[_i_vof] = 0.0;
                                }
                            }
                        }
                    }
                }

                else{   /* load vof files in rCFD_run mode */

                    short   vof_file_exisits = 1;

                    i_state = 0;

                    loop_phases{

                        sprintf(file_name,"%s_%d_%d_%d", File_Dict.vof_filename, i_state, i_phase, myid);

                        f_in = fopen(file_name, "r");

                        if(f_in == NULL){

                            loop_frames{

                                loop_cells{

                                    if(i_phase == 0){

                                        _C.vof[_i_vof] = 1.0;
                                    }
                                    else{

                                        _C.vof[_i_vof] = 0.0;
                                    }
                                }
                            }

                            vof_file_exisits = 0;
                        }
                        else{

                            loop_frames{

                                fscanf(f_in,"%d\n", &i_tmp);

                                if(i_tmp != _Cell_Dict.number_of_cells){

                                    Message("\nERROR: default_Cell: _C.vof: i_tmp != _Cell_Dict.number_of_cells ...\n");

                                    return;
                                }

                                loop_cells{

                                    fscanf(f_in,"%le\n", &_C.vof[_i_vof]);

                                    if((_C.vof[_i_vof] < 0.0) || (_C.vof[_i_vof] > 1.0)){

                                        Message("\nERROR myid %d i_frame %d i_cell %d i_phase %d vof %e", myid, i_frame, i_cell, i_phase, _C.vof[_i_vof]);

                                        return;
                                    }
                                }
                            }

                            fclose(f_in);
                        }
                    }

                    vof_file_exisits = PRF_GILOW1(vof_file_exisits);

                    if( ! vof_file_exisits){

                        Message0("\nWARNING default_Cell_L0: at least one vof file doesn't exist\n");
                    }
                }
            }
        }

        loop_phases{

            loop_cells{

                loop_data{

                    _C.data[i_phase][i_cell][i_data] =      0.0;
                    _C.data_shift[i_phase][i_cell][i_data] = 0.0;
                    _C.data_swap[i_phase][i_cell][i_data] =     0.0;
                }
            }
        }
        
        if(Solver_Dict.local_diff_on){
            
            int     i_state; 
            
            char    local_diff_filename[80];
            
            FILE    *f_local_diff = NULL;
                        
            // read _C.local_diff
            loop_frames{
                
                loop_phases{
                    
                    // open & check file
                    {
                        i_state = 0;    // TODO: How do we incorporate changes in operating conditions ?
                        
                        sprintf(local_diff_filename,"%s_%d_%d_%d", File_Dict.local_diff_filename, i_state, i_phase, myid);
                        
                        f_local_diff = fopen(local_diff_filename, "r");
                        
                        if(!f_local_diff){
                            
                            Message("\nERROR default_Cell_L0 (myid %d): could not open %s", myid, local_diff_filename);
                            
                            return;
                        }                   
                    }
                                        
                    fscanf(f_local_diff, "%d \n", &i_tmp);
                    
                    if(i_tmp != _Cell_Dict.number_of_cells){
                        
                        Message("\nERROR default_Cell_L0 (myid %d): number of cells in %s does not match _Cell.Dict", myid, local_diff_filename);
                        
                        return;
                    }
                    
                    loop_cells{
                        
                        fscanf(f_local_diff, "%le \n", &_C.local_diff[i_frame][i_phase][i_cell]);
                        
                        if(_C.local_diff[i_frame][i_phase][i_cell] < 0.0){
                            
                            Message("\nERROR default_Cell_L0 (myid %d): _C.local_diff < 0.0", myid);
                            
                            return;
                        }   
                    }
                }
            }
            
            fclose( f_local_diff);
        }
            

        if(_C.drift_exchange != NULL){

            loop_cells{

                _C.drift_exchange[i_cell] = 0.0;
            }
        }

        loop_cells{
            
            _C.tmp[i_cell] = 0.0;
        }
        
        if(_C.user != NULL){

            loop_cells{

                for(i_user = 0; i_user < Topo_Dict.Cell_Dict[i_layer].number_of_user_vars; i_user++){

                    _C.user[i_cell][i_user] = 0.0;
                }
            }
        }

#endif
    
    }

    void default_Face_L0(void)
    {
#if RP_NODE

#if 1   // local vars

        int     i_layer, i_fluent_face, i_face_int, i_face_ext, i_dim, i_phase, i_data, i_face, i_thread, i_cell;        

        int     c0, c1;

        double  A[3];

        Domain  *d = Get_Domain(1);

        Thread  *t = NULL, *ct0 = NULL, *ct1 = NULL;

#endif

        i_layer = 0;
        
        // set _F.c0/c1 and _F.A
        {
            i_face_int = 0;

            i_face_ext = 0;

            thread_loop_f(t,d){if(THREAD_TYPE(t)==THREAD_F_INTERIOR){begin_f_loop(i_fluent_face, t){

                c0 = (int)F_C0(i_fluent_face, t);

                c1 = (int)F_C1(i_fluent_face, t);

                ct0 = F_C0_THREAD(i_fluent_face, t);

                ct1 = F_C1_THREAD(i_fluent_face, t);
                
                if((c0 >= 0) && (c1 >= 0)){

                    if((C_PART(c0, ct0) == myid) && (C_PART(c1, ct1) == myid)){
                        
                        i_face = i_face_int;
                        
                        i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(ct0)];
                        
                        i_cell = Fluent_Topo.global_cell_id[i_thread][c0];

                        _F.c0[i_face] = i_cell;
                        
                        i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(ct1)];
                        
                        i_cell = Fluent_Topo.global_cell_id[i_thread][c1];                      

                        _F.c1[i_face] = i_cell;

                        F_AREA(A, i_fluent_face, t);

                        loop_dim{

                            _F.area[i_face][i_dim] = A[i_dim];
                        }

                        i_face_int++;

                    }
                    
                    else if((C_PART(c0, ct0) == myid) || (C_PART(c1, ct1) == myid)){

                        i_face = _Face_Dict.number_of_int_faces + i_face_ext;
                        
                        i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(ct0)];
                        
                        i_cell = Fluent_Topo.global_cell_id[i_thread][c0];

                        _F.c0[i_face] = i_cell;

                        i_thread = Fluent_Topo.global_cell_thread_id[THREAD_ID(ct1)];
                        
                        i_cell = Fluent_Topo.global_cell_id[i_thread][c1];                      

                        _F.c1[i_face] = i_cell;

                        // eventually swap c0/c1 such that c1 is always corona cell
                        if(C_PART(c0, ct0) != myid){

                            i_cell = _F.c0[i_face];

                            _F.c0[i_face] = _F.c1[i_face];

                            _F.c1[i_face] = i_cell;
                        }

                        F_AREA(A, i_fluent_face, t);

                        loop_dim{

                            _F.area[i_face][i_dim] = A[i_dim];
                        }

                        i_face_ext++;
                    }
                }

            }end_f_loop(i_fluent_face, t)}}
            
        }

        // eventually, set _F.local_drift_adaption
        if(Solver_Dict.data_drifting_on){
            
            loop_faces{
            
                loop_phases{    // in order to reach max of i_data;
                    
                    loop_data{
                        
                        _F.local_drift_adaption[i_face][i_data] = 1.0;
                    }
                }
            }
        }

#endif
    }

    void default_Tracer(void)
    {
#if RP_NODE
        Tracer.allocated =     0;
        Tracer.initialized =   0;
        Tracer.ready2write =   0;
        Tracer.monitoring_started  = 0;

        Tracer.frame_counter =     0;

        int     i_phase;

        loop_phases{

            Tracer.monitor_counter[i_phase] =  0;
            Tracer.number_of_shifts[i_phase] = 0;

            Tracer.shifts[i_phase] = NULL;
        }
#endif
    }

    void default_Norms(void)
    {
#if RP_NODE
        Norms.frame_counter = 0;
#endif
    }

    void default_Rec(void)
    {
        int i_state, i_state2, i_island, i_frame;

        int number_of_jump_files = 0;

        loop_islands{

            Rec.global_frame[i_island] = 0;
        }

        Rec.frame_in_sequence = 0;

        Rec.sequence_length = Rec_Dict.min_seq_length;

        Rec.jumped_at_last_frame = 0;

        loop_states{

            loop_states2{

                loop_islands{

                    loop_frames{

                        Rec.jumps[i_state][i_state2][i_island][i_frame] = -1;
                    }

#if RP_HOST
                    char    filename[40];
                    FILE    *fi;

                    sprintf(filename,"%s_%d_%d_%d", File_Dict.Jump_filename, i_state, i_state2, i_island);

                    fi=fopen(filename,"r");

                    if(fi!=NULL){

                        loop_frames{

                            fscanf(fi,"%d \n", &Rec.jumps[i_state][i_state2][i_island][i_frame]);
                        }

                        fclose(fi);

                        number_of_jump_files++;
                    }
#endif
                    loop_frames{

                        host_to_node_int_1(Rec.jumps[i_state][i_state2][i_island][i_frame]);
                    }
                }
            }
        }

        host_to_node_int_1(number_of_jump_files);

        /* Message & Transcript */
        if(myid == 0){

            FILE    *f_trn = fopen(File_Dict.Run_Transscript_filename, "a");

            if(f_trn){

                fprintf(f_trn,"\n\ndefault_Rec");

                fprintf(f_trn,"\n\n   Read %d jump files from %s\n", number_of_jump_files, File_Dict.Jump_filename);

                fclose(f_trn);
            }

            Message("\n\n...default_Rec: Read %d jump files from %s", number_of_jump_files, File_Dict.Jump_filename);
        }

    }

#endif
