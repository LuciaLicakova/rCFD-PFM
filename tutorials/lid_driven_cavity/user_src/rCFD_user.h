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
            water,
            _number_of_phase_names
        };

        // names of data
        enum{
            c_cal_x,
            c_cal_y,
            c_cal_z,
            _number_of_data_names
        };
        
#if RP_NODE

    static double   _x_min[3], _x_max[3];
    
#endif
    
#endif

    /* user dictionaries */
    /*************************************************************************************/

#if 1

    void user_set_Solver_Dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "report_priority", 2);  // RP_INFO

		rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 1.0);  // 0.01 or 0.015

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 10); // 10 

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 8); // 50
        
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 0);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "control_conc_sum_on", 0);  // since cal fields do not sum up to one
    }

    void user_set_Phase_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Phase_Dict", -1, water, -1, "number_of_data", 3);

        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, water, -1, "density", 1000.0);
#endif
    }

    void user_set_Tracer_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Tracer_Dict", -1, -1, -1, "format", "guide_by_value_format");
#endif
    }

    void user_set_Rec_Dict(void *handle)
    {
        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "off_diagonal_band_format");

        rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "off_diagonal_band_width", 20);
    }

    void user_set_Data_Dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Data_Dict", -1, water, c_cal_x, "type", "concentration_data");
        rcfd_set_dict_property_s(handle, "Data_Dict", -1, water, c_cal_y, "type", "concentration_data");
        rcfd_set_dict_property_s(handle, "Data_Dict", -1, water, c_cal_z, "type", "concentration_data");
#endif
    }

    void user_set_Cell_Dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_cell_dict(handle, i_layer);
		
		rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_user_vars", 20);
#endif
    }

    void user_set_Face_Dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_face_dict(handle, i_layer);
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

        int     i_dim, i_cell;

        int     cell_count;

        double  **cell_center = NULL;

#endif

        // access data
        {
            cell_count  = rcfd_get_cell_count(handle, i_layer);
            
            cell_center = rcfd_get_cell_center(handle, i_layer);
        }
        
        // init global coord min/max
        {
            for(i_dim = 0; i_dim < 3; i_dim ++){

                _x_min[i_dim] = 1.0e10;
                _x_max[i_dim] = -1.0e10;
            }

            for(i_cell = 0; i_cell < cell_count; i_cell++){
        
                for(i_dim = 0; i_dim < 3; i_dim ++){
                    
                    if(_x_max[i_dim] < cell_center[i_cell][i_dim]) _x_max[i_dim] = cell_center[i_cell][i_dim];
                    if(_x_min[i_dim] > cell_center[i_cell][i_dim]) _x_min[i_dim] = cell_center[i_cell][i_dim];
                }
            }

            for(i_dim = 0; i_dim < 3; i_dim ++){

                _x_min[i_dim] = PRF_GRLOW1(_x_min[i_dim]);
                _x_max[i_dim] = PRF_GRHIGH1(_x_max[i_dim]);
            }
        }
        
        rcfd_report0(handle, 0, 2, "\nuser_init_data");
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

        int     i_layer, i_cell, i_thread, i_UDMI, i_fluent_cell, i_user;
        
        int     cell_user_count;

        double  **cell_user = NULL;

        Domain  *d = Get_Domain(1);

        Thread  *t;
#endif
        
        // assess data
        {
            i_layer = 0;
 
            cell_user_count = rcfd_get_cell_user_count(handle, i_layer);
            
            cell_user = rcfd_get_cell_user(handle, i_layer);
            
            if(cell_user == NULL){
                
                rcfd_report0(handle, 0, 2, "\nuser_post: (cell_user == NULL)");
                
                return;
            }
        }
        
        // nodes write user to UDMI
        {
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_UDMI = 0;     /* start index */

                for(i_user = 0; i_user < cell_user_count; i_user++){

                    C_UDMI(i_fluent_cell, t, (i_UDMI + i_user)) = cell_user[i_cell][i_user];
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }

        Message0("\nuser_post");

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
        REGISTER_RCFD_UDF( user_post );
    }

#endif
