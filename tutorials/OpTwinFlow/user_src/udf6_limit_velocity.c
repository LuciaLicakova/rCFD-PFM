#include "udf.h"

/* (C)  2015, 2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/  

#define _v_mag_max  3.0

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(limit_vel)
/*************************************************************************************/
{
  
  double    v_mag, limit_ratio;
  
  Domain    *d = Get_Domain(1);
  
  Thread    *t;
  
  cell_t    c;

  thread_loop_c(t,d){
  
        begin_c_loop_int(c,t){
                    
            v_mag = sqrt(C_U(c,t) * C_U(c,t) + C_V(c,t) * C_V(c,t) + C_W(c,t) * C_W(c,t));
            
            // crop excess velocities
            if(v_mag > _v_mag_max){
                
                limit_ratio = v_mag / _v_mag_max;
                
                C_U(c,t) /= limit_ratio;
                C_V(c,t) /= limit_ratio;
                C_W(c,t) /= limit_ratio;
            }
            
        }end_c_loop_int(c,t)
    }

    Message0("\n... event. limited vel. field...\n");
}


/*************************************************************************************/
DEFINE_ADJUST(adjust_gas_vel_every_iter,d)
/*************************************************************************************/
{
  
  double    v_mag, limit_ratio;
  
  Thread    *t;
  
  cell_t    c;

  thread_loop_c(t,d){
  
        begin_c_loop_int(c,t){
          
            v_mag = sqrt(C_U(c,t) * C_U(c,t) + C_V(c,t) * C_V(c,t) + C_W(c,t) * C_W(c,t));
            
            // crop excess velocities
            if(v_mag > _v_mag_max){
                
                limit_ratio = v_mag / _v_mag_max;
                
                C_U(c,t) /= limit_ratio;
                C_V(c,t) /= limit_ratio;
                C_W(c,t) /= limit_ratio;
            }
            
        }end_c_loop_int(c,t)
    }

}

/*************************************************************************************/
DEFINE_ON_DEMAND(adjust_gas_vel_now)
/*************************************************************************************/
{
  double    v_mag, limit_ratio;
  
  Domain    *d = Get_Domain(1);
  
  Thread    *t;
  
  cell_t    c;

  thread_loop_c(t,d){
  
   
        begin_c_loop_int(c,t){
          
            v_mag = sqrt(C_U(c,t) * C_U(c,t) + C_V(c,t) * C_V(c,t) + C_W(c,t) * C_W(c,t));
            
            // crop excess velocities
            if(v_mag > _v_mag_max){
                
                limit_ratio = v_mag / _v_mag_max;
                
                C_U(c,t) /= limit_ratio;
                C_V(c,t) /= limit_ratio;
                C_W(c,t) /= limit_ratio;
            }
            
        }end_c_loop_int(c,t)
    }

    Message0("\n... adjusted gas vel. field ...\n");
}
