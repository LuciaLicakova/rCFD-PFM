#include "udf.h"

/* (C)  2015, 2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/  

#define _pure_melt_level    (4.1 + 0.1)     // bottom of VC + pure liquid pool (assumption)

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(limit_gas_in_melt)
/*************************************************************************************/
{ 
    int     i_cell;
  
    double  x[3];
  
    Domain  *d = Get_Domain(1);
  
    Thread  *t = NULL, *t_gas = NULL, *t_metal = NULL;
  

    thread_loop_c(t,d){
        
        t_metal = THREAD_SUB_THREAD(t, 0);
        
        t_gas = THREAD_SUB_THREAD(t, 1);
  
        begin_c_loop_int(i_cell,t){
                    
            C_CENTROID(x, i_cell, t);
        
            if(x[2] < _pure_melt_level){
                
                C_VOF(i_cell, t_metal) = 1.0;
                
                C_VOF(i_cell, t_gas) = 0.0;
            }
            
        }end_c_loop_int(i_cell, t)
    }

    Message0("\n... event. limited gas in melt ...\n");
}


/*************************************************************************************/
DEFINE_ON_DEMAND(limit_gas_in_melt_now)
/*************************************************************************************/
{
    int     i_cell;
  
    double  x[3];
  
    Domain  *d = Get_Domain(1);
  
    Thread  *t = NULL, *t_gas = NULL, *t_metal = NULL;
  

    thread_loop_c(t,d){
        
        t_metal = THREAD_SUB_THREAD(t, 0);
        
        t_gas = THREAD_SUB_THREAD(t, 1);
  
        begin_c_loop_int(i_cell,t){
                    
            C_CENTROID(x, i_cell, t);
        
            if(x[2] < _pure_melt_level){
                
                C_VOF(i_cell, t_metal) = 1.0;
                
                C_VOF(i_cell, t_gas) = 0.0;
            }
            
        }end_c_loop_int(i_cell, t)
    }

    Message0("\n... event. limited gas in melt now ...\n");
}
