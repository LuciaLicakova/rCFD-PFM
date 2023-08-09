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
        
#if 0 // taken from https://forgetcode.com/c/1781-inverse-matrix-of-3x3
#include<stdio.h>
 
int main(){
 
  int a[3][3],i,j;
  float determinant=0;
 
  printf("Enter the 9 elements of matrix: ");
  for(i=0;i<3;i++)
      for(j=0;j<3;j++)
           scanf("%d",&a[i][j]);
 
  printf("\nThe matrix is\n");
  for(i=0;i<3;i++){
      printf("\n");
      for(j=0;j<3;j++)
           printf("%d\t",a[i][j]);
  }
 
  for(i=0;i<3;i++)
      determinant = determinant + (a[0][i]*(a[1][(i+1)%3]*a[2][(i+2)%3] - a[1][(i+2)%3]*a[2][(i+1)%3]));
 
   printf("\nInverse of matrix is: \n\n");
   for(i=0;i<3;i++){
      for(j=0;j<3;j++)
           printf("%.2f\t",((a[(i+1)%3][(j+1)%3] * a[(i+2)%3][(j+2)%3]) - (a[(i+1)%3][(j+2)%3]*a[(i+2)%3][(j+1)%3]))/ determinant);
       printf("\n");
   }
 
   return 0;
}
#endif      

#if RP_NODE

    static double   _x_min[3], _x_max[3];
    
    void cal_reset(double** cal_data, double** x, int cell_count)
    {
        int     i_cell, i_dim;
        
        // reset cal patterns
        {       
            for(i_cell = 0; i_cell < cell_count; i_cell++){

                for(i_dim = 0; i_dim < 3; i_dim ++){
                    
                    cal_data[i_cell][i_dim] = (x[i_cell][i_dim] - _x_min[i_dim]) / (_x_max[i_dim] - _x_min[i_dim]);
                }
            }
        }
    }

#endif
    
#endif

    /* user dictionaries */
    /*************************************************************************************/

#if 1

    void user_set_Solver_Dict(void *handle)
    {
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

        double  **cell_center = NULL, **cal_data = NULL;

#endif

        // access data
        {
            cell_count  = rcfd_get_cell_count(handle, i_layer);
            
            cell_center = rcfd_get_cell_center(handle, i_layer);
            
            cal_data = rcfd_get_cell_data(handle, i_layer, water);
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
        
        // reset_cal data fields
        {
            cal_reset(cal_data, cell_center, cell_count);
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

        int     i_layer, i_cell, i_thread, i_UDMI, i_fluent_cell, i_dim, i_frame;
        
        int     cell_count;
        
        double  x[3], x_new[3];

        double  **cal_data = NULL, **cal_cfd = NULL, **cell_center = NULL;

        Domain  *d = Get_Domain(1);

        Thread  *t;
#endif
        
        // assess data
        {
            i_layer = 0;
            
            cell_count  = rcfd_get_cell_count(handle, i_layer);
            
            cal_data = rcfd_get_cell_data(handle, i_layer, water);
            
            i_frame = 0;
            
            cal_cfd = rcfd_get_cell_calibration(handle, i_layer, i_frame);
            
            cell_center = rcfd_get_cell_center(handle, i_layer);
            
            if((cal_data == NULL) || (cal_cfd == NULL) || (cell_center == NULL)){
                
                rcfd_report0(handle, 0, 2, "\nuser_post: (cal_data == NULL) || (cal_cfd == NULL) || (cell_center == NULL)");
                
                return;
            }
        }
        
        // nodes write cal_data to UDMI
        {
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_UDMI = 0;     /* start index */
                
                C_CENTROID(x, i_fluent_cell, t);

                for(i_dim = 0; i_dim < 3; i_dim++){
                    
                    x_new[i_dim] = cal_data[i_cell][i_dim] * (_x_max[i_dim] - _x_min[i_dim]) + _x_min[i_dim];

                    C_UDMI(i_fluent_cell, t, (i_UDMI + i_dim)) = x[i_dim] - x_new[i_dim];
                    
                    if(cal_cfd != NULL){
                        
                        C_UDMI(i_fluent_cell, t, (i_UDMI + 3 + i_dim)) = x[i_dim] - cal_cfd[i_cell][i_dim];
                    }
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }
        
        // reset calibration data
        {
            
            cal_reset(cal_data, cell_center, cell_count);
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
