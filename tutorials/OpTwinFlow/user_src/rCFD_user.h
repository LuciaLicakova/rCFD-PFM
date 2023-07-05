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
            c_titanium,
            c_rest_of_steel,
            _number_of_data_names
        };

        #define     _postprocessing_interval    100 // every 10 seconds ...

        #define     _number_of_bins     20
        #define     _c_titanium_min     0.0
        #define     _c_titanium_max     5.0e-3

        #define     loop_bins           for(i_bin = 0; i_bin < _number_of_bins; i_bin ++)

#if RP_NODE

        static int  _histogram_files_initialized = 0;
#endif

#endif

    /* user dictionaries */
    /*************************************************************************************/

#if 1

    void user_set_Solver_Dict(void *handle)
    {
        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 10);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 50);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "balance_correction_on", 1);
    }

    void user_set_Phase_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, steel, -1, "number_of_data", 2);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, steel, -1, "density", 7800.0);

        //  perform rCFD just for the steel-phase of Fluent's VOF simulations
        //  (i.e. no C2C patterns for the gas phase in the freeboard)

        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, steel, -1, "single_phase_vof", 1);

        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, steel, -1, "single_phase_vof_id", 0);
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
        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "quarter_jumps_format");
    }

    void user_set_Cell_Dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_cell_dict(handle, i_layer);
        
        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_rec_user_vars", 1);
        
        int i_tmp = rcfd_get_cell_rec_user_count(handle, i_layer);
        
        Message0("\nuser_set_Cell_Dict: number_of_rec_user_vars %d\n", i_tmp);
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
        rcfd_set_dict_property_s(handle, "Data_Dict", -1, steel, c_titanium, "type", "concentration_data");

        rcfd_set_dict_property_r(handle, "Data_Dict", -1, steel, c_titanium, "face_swap_diffusion", 0.01);

        rcfd_set_dict_property_s(handle, "Data_Dict", -1, steel, c_rest_of_steel, "type", "concentration_data");

        rcfd_set_dict_property_r(handle, "Data_Dict", -1, steel, c_rest_of_steel, "face_swap_diffusion", 0.01);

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
            rec_user = rcfd_get_cell_rec_user_prep(handle, i_layer);
            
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
                
                i_UDMI = 0;
                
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
    
    void user_init_Data(void *handle, const short i_layer)
    {
#if RP_NODE

#if 1   // local vars

        int     i_cell;

        int     int_cell_count  = rcfd_get_int_cell_count(handle, i_layer);

        double  radius;

        double  **x = rcfd_get_cell_center(handle, i_layer);

        double  **steel_data = rcfd_get_cell_data(handle, i_layer, steel);
#endif

        // initialize titanium addition
        for(i_cell = 0; i_cell < int_cell_count; i_cell ++){

            radius = sqrt(x[i_cell][0] * x[i_cell][0] + x[i_cell][1] * x[i_cell][1]);

            if((radius < 0.2) && (x[i_cell][2] > 4.0) && (x[i_cell][2] < 4.3)){

                steel_data[i_cell][c_titanium] =      1.0;
                steel_data[i_cell][c_rest_of_steel] = 0.0;
            }
            else{

                steel_data[i_cell][c_titanium] =      0.0;
                steel_data[i_cell][c_rest_of_steel] = 1.0;
            }

        }

        Message0("\n\n...user_init_Data\n");
#endif
    }

#endif

    /* user data access */
    /*************************************************************************************/

#if 1

    void user_post(void *handle)
    {
#if RP_NODE

#if 1   /* local vars */

        int     i_layer, i_phase, i_cell, i_thread, i_UDMI, i_fluent_cell, i_data, i_frame, i_bin, i_rec_user;

        int     int_cell_count, phase_data_count, global_run_counter;

        double  steel_mass, steel_density, global_time, local_mass;

        double  *bin_c_titanium = NULL, *cell_volume = NULL;

        double  **steel_data = NULL, **vof = NULL, **rec_user = NULL;

        Domain  *d = Get_Domain(1);

        Thread  *t;
#endif

        // 1. access rCFD vars, init local vars
        {
            i_layer = 0;

            i_phase = steel;

            global_run_counter = rcfd_get_run_counter(handle);

            int_cell_count = rcfd_get_int_cell_count(handle, i_layer);

            i_frame = rcfd_get_rec_global_frame(handle);

            phase_data_count = rcfd_get_phase_data_count (handle, i_phase);

            cell_volume = rcfd_get_cell_volume(handle, i_layer);

            steel_data = rcfd_get_cell_data(handle, i_layer, i_phase);

            vof = rcfd_get_cell_vof(handle, i_layer, i_frame);

            steel_density = rcfd_get_phase_density(handle, steel);

            global_time = rcfd_get_time(handle);
            
            rec_user = rcfd_get_cell_rec_user(handle, i_layer, i_frame);
            
            if((rec_user == NULL) || (steel_data == NULL) || (vof == NULL)){
                
                Message("\nERROR: user_post (%d): (rec_user == NULL) || (steel_data == NULL) || (vof == NULL)\n", myid);
            }
        }

        // 2. nodes write data to UDMI
        {

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_UDMI = 0;     /* start index */

                for(i_data = 0; i_data < phase_data_count; ++i_data){

                    C_UDMI(i_fluent_cell, t, (i_UDMI + i_data)) = steel_data[i_cell][i_data] * vof[i_cell][i_phase];
                }

                C_UDMI(i_fluent_cell, t, (i_UDMI + phase_data_count)) = vof[i_cell][i_phase];
                
                i_rec_user = 0;
                
                C_UDMI(i_fluent_cell, t, (i_UDMI + phase_data_count + 1)) = rec_user[i_cell][i_rec_user];

            }end_c_loop_int(i_fluent_cell, t)}}
        }

        // 3. write histograms
        {

            if((global_run_counter % _postprocessing_interval) == 0){

                // 3.1. accumulate histogram bins
                {
                    // allocate & initialize bins
                    {
                        bin_c_titanium = (double*)malloc(_number_of_bins * sizeof(double));

                        loop_bins{

                            bin_c_titanium[i_bin] = 0.0;
                        }
                    }

                    // loop int cells and accumulate bins
                    {
                        steel_mass = 0.0;

                        for(i_cell = 0; i_cell < int_cell_count; i_cell ++){

                            i_bin = (int) floor((steel_data[i_cell][c_titanium] - _c_titanium_min) / (_c_titanium_max - _c_titanium_min) * (double) _number_of_bins);

                            if(i_bin < 0) i_bin = 0;
                            if(i_bin >= _number_of_bins) i_bin = (_number_of_bins - 1);

                            local_mass = cell_volume[i_cell] * vof[i_cell][steel] * steel_density;

                            bin_c_titanium[i_bin] += steel_data[i_cell][c_titanium] * local_mass;

                            steel_mass += local_mass;
                        }
                    }

                    // global reduction and mass-weighted averaging
                    {
                        steel_mass = PRF_GRSUM1(steel_mass);

                        loop_bins{

                            bin_c_titanium[i_bin] = PRF_GRSUM1(bin_c_titanium[i_bin]);
                        }

                        if(steel_mass > 0.0){

                            loop_bins{

                                bin_c_titanium[i_bin] /= steel_mass;
                            }
                        }
                    }

                }

                // 3.2. write to file
                if(myid == 0){

                    // c_titanium
                    {
                        FILE    *f_out = NULL;

                        // open file
                        {
                            if(_histogram_files_initialized == 0){

                                f_out = fopen("./hist_titanium.out", "w");

                                _histogram_files_initialized = 1;
                            }
                            else{

                                f_out = fopen("./hist_titanium.out", "a");
                            }

                            if(f_out == NULL){

                                Message0("\nERROR: Could not open ./hist_titanium.out");

                                return;
                            }
                        }

                        // write to file
                        {
                            fprintf(f_out, "%e ", global_time);

                            loop_bins{

                                fprintf(f_out, "%e ", bin_c_titanium[i_bin]);
                            }

                            fprintf(f_out, "\n");
                        }

                        fclose(f_out);
                    }
                }

            }
        }

        // 4. free local vars
        {

            free(bin_c_titanium);
        }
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
        REGISTER_RCFD_UDF( user_set_rec_vars );
        REGISTER_RCFD_UDF( user_init_Data );
        REGISTER_RCFD_UDF( user_post );
    }

#endif
