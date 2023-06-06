#include "udfs.h"

static int  _steel_mass_control_source_initialized = 0;

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(adjust_global_steel_mass)
/*************************************************************************************/
{
#if RP_NODE
    int     i_cell;
    
    double  steel_mass;
    
    Domain  *d = Get_Domain(1);
    
    Thread  *t = NULL, *t_steel = NULL;
  
    // calc. current mass of steel
    {
        steel_mass = 0.0;
        
        thread_loop_c(t,d){
            
            t_steel = THREAD_SUB_THREAD(t,0);
        
            begin_c_loop_int(i_cell, t){
                
                steel_mass += C_VOF(i_cell, t_steel) * C_R(i_cell, t_steel) * C_VOLUME(i_cell, t);
                
            }end_c_loop_int(i_cell, t)
        }

        steel_mass = PRF_GRSUM1(steel_mass);
    }
    
    // define sources for global mass control
    thread_loop_c(t,d){
        
        t_steel = THREAD_SUB_THREAD(t,0);
    
        begin_c_loop_int(i_cell, t){
            
            C_UDMI(i_cell, t, c_steel_source) = (MASS_METAL - steel_mass) * C_VOF(i_cell, t_steel) * C_R(i_cell, t_steel) / steel_mass;
            
        }end_c_loop_int(i_cell, t)
    }
   
    _steel_mass_control_source_initialized = 1;
    
    Message0("\n... adjusted global mass: %f ...\n", steel_mass);
    
#endif
}


/*************************************************************************************/
DEFINE_SOURCE(steel_mass_control_source, i_cell, t, dS, eqn)
/*************************************************************************************/
{
    if(_steel_mass_control_source_initialized){
        
        return  C_UDMI(i_cell, t, c_steel_source);
    }
    else{
        
        return 0.0;
    }
}
