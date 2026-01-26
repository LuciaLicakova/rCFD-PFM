#include "udf.h"

#include <stdio.h>

/* (C)  2025/26
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/  

#if RP_NODE
static int Startup_energy_monitor_initialized = 0;
static int Gas_monitor_initialized =            0;
static int BC_gas_initialized =                 0;
static int CFD_Oxy_initialized =                0;

#define BC_gas_id    12     // Fluent patch id

#define gas_phase_id 1      // Fluent phase ids
#define liq_phase_id 0

#define Sink_coef    2.0e0

#define Oxy_init              8e-6
#define Oxy_eq               10e-6
#define Vof_cutoff          1.0e-3
#define Bubble_diam         1.0e-2
#define React_trans_coeff   1.0e3       // (1/m2.s)

enum{
    BC_gas,
    Oxy_react_rate,
    Oxy_react_area,
    Oxy_bubble_vof,
    UDMI_count
};

enum{
    Oxy,
    USDI_count
};

#endif

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_write_energy)
/*************************************************************************************/
{
#if RP_NODE

#if 1

    int       i_cell;

    double    resolved_energy, unresolved_energy, vel_mag;
    double    vel[3];

    Domain    *d = Get_Domain(1);
    Thread    *t_mix = NULL, *t_liq = NULL;

    FILE      *f_out = NULL;
    char      filename[80] = "CFD_start_energy.out";

#endif

    // calc total kinetic energy (resolved and unresolved)
    {
        resolved_energy =   0.0;
        unresolved_energy = 0.0;

        thread_loop_c(t_mix,d){ 

            t_liq = THREAD_SUB_THREAD(t_mix, liq_phase_id);

            begin_c_loop_int(i_cell, t_mix){

                NV_D(vel, =, C_U(i_cell, t_liq), C_V(i_cell, t_liq), C_W(i_cell, t_liq));
                vel_mag = NV_MAG(vel);

                resolved_energy   += C_VOLUME(i_cell, t_mix) * C_R(i_cell, t_liq) * vel_mag * vel_mag  / 2.0;
                unresolved_energy += C_VOLUME(i_cell, t_mix) * C_R(i_cell, t_mix) * C_K(i_cell, t_mix) / 2.0;

            }end_c_loop_int(i_cell, t_mix)}

        resolved_energy =   PRF_GRSUM1(resolved_energy  );
        unresolved_energy = PRF_GRSUM1(unresolved_energy);
    }


    // node-0 writes mixing indices
    if(myid == 0){

        // open file
        {
            if(Startup_energy_monitor_initialized == 0){

                f_out = fopen(filename, "w");

                Startup_energy_monitor_initialized = 1;
            }
            else{

                f_out = fopen(filename, "a");
            }

            if(f_out == NULL){

                Message0("\nERROR: Could not open %s", filename);

                return;
            }
        }

        fprintf(f_out, "%e %e %e\n", CURRENT_TIME, resolved_energy, unresolved_energy);

        fclose(f_out);
    }

    Message0("\nCFD_write_energy\n"); 

#endif
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_write_gas_vol)
/*************************************************************************************/
{
#if RP_NODE

#if 1

    int       i_cell;

    double    vol_gas, vol_gas_global;

    Domain    *d = Get_Domain(1);

    Thread    *t = NULL, *tg = NULL;

    FILE      *f_out = NULL;
    char      filename[80] = "CFD_start_gas_volume.out";

#endif

    // calc gas vol
    {
        vol_gas = 0.0;
        
        thread_loop_c(t,d){ 
        
            tg = THREAD_SUB_THREAD(t, gas_phase_id);
            
            begin_c_loop_int(i_cell,t){
     
                vol_gas += C_VOLUME(i_cell, t) * C_VOF(i_cell, tg);
                
            }end_c_loop_int(i_cell,t)}
        
        vol_gas_global = PRF_GRSUM1(vol_gas);
    }

    // node-0 writes gas_vol_global
    if(myid == 0){
        
        // open file
        {
            if(Gas_monitor_initialized == 0){
                
                f_out = fopen(filename, "w");
                
                Gas_monitor_initialized = 1;
            }
            else{
                
                f_out = fopen(filename, "a");
            }
                
            if(f_out == NULL){

                Message0("\nERROR: failed to open %s", filename);

                return;
            }
        }
        
        fprintf(f_out, "%e %e\n", CURRENT_TIME, vol_gas_global);
        
        fclose(f_out);
    }
    
    Message0("\nCFD_write_gas_vol\n"); 
 
#endif  
}

/*************************************************************************************/
DEFINE_ON_DEMAND(CFD_define_BC_gas)
/*************************************************************************************/
{
#if RP_NODE

#if 1

  int       i_cell, i_face;
  
  int       c0;

  Domain    *d = Get_Domain(1);
  
  Thread    *tf = NULL, *tc = NULL;

#endif

    if(BC_gas_initialized == 0){
        
        thread_loop_c(tc, d){begin_c_loop(i_cell, tc){
            
            C_UDMI(i_cell, tc, BC_gas) = 0.0;
            
        }end_c_loop(i_cell, tc)}

        thread_loop_f(tf, d){

            if(THREAD_ID(tf) == BC_gas_id){

                begin_f_loop(i_face, tf){

                    c0 = F_C0       (i_face, tf);
                    tc = F_C0_THREAD(i_face, tf);

                    C_UDMI(c0, tc, BC_gas) = 1.0;

                }end_f_loop(i_face, tf)
            }
        }

        BC_gas_initialized = 1;
    }
#endif
}

/*************************************************************************************/
DEFINE_SOURCE(CFD_gas_sink, i_cell, t_gas, dS, eqn)
/*************************************************************************************/
{
#if RP_NODE

    if(BC_gas_initialized == 0) return 0.0;
    
    if(!t_gas) return 0.0;
    
    Thread *t_mix = THREAD_SUPER_THREAD(t_gas);
    
    if(C_UDMI(i_cell, t_mix, BC_gas) > 0.0){

        dS[eqn] = - Sink_coef * C_R(i_cell, t_gas) / CURRENT_TIMESTEP;

        return dS[eqn] * C_VOF(i_cell, t_gas);   // (kg/m3.s)
    }

#endif  
    return 0.0; 
}

/*************************************************************************************/
DEFINE_ON_DEMAND(CFD_init_Oxy)
/*************************************************************************************/
{
#if RP_NODE

#if 1

    int       i_cell;

    Domain    *d = Get_Domain(1);
  
    Thread    *t = NULL, *t_liq = NULL;

#endif

    thread_loop_c(t, d){
        
        t_liq = THREAD_SUB_THREAD(t, liq_phase_id);
        
        if(THREAD_STORAGE(t_liq, SV_UDS_I(Oxy))!= NULL){
            
            begin_c_loop(i_cell, t){
                
                C_UDSI(i_cell, t_liq, Oxy) = Oxy_init;

            }end_c_loop(i_cell, t)
            
            Message0("\nCFD_init_Oxy with %e", Oxy_init);
        }
        else{

            Message0("\nCFD_init_Oxy failed");
        }
    }

#endif
}

/*************************************************************************************/
DEFINE_SOURCE(CFD_Oxy_source, i_cell, t_liq, dS, eqn)
/*************************************************************************************/
{
#if RP_NODE

    double vof_water  = C_VOF(i_cell, t_liq);
    double vof_bubble = 1.0 - vof_water;

    double dmdtOxy =   0.0;
    double cell_area = 0.0;

    Thread *t_mix = THREAD_SUPER_THREAD(t_liq);

    // sanity checks
    if(C_UDSI(i_cell, t_liq, Oxy) < Oxy_init) C_UDSI(i_cell, t_liq, Oxy) = Oxy_init;
    if(C_UDSI(i_cell, t_liq, Oxy) > Oxy_eq)   C_UDSI(i_cell, t_liq, Oxy) = Oxy_eq;

    dS[eqn] = 0.0;

    if((vof_bubble > Vof_cutoff) &&
       (vof_water  > Vof_cutoff)){

        cell_area = 6.0 * vof_bubble * C_VOLUME(i_cell, t_mix) / Bubble_diam;     // disperse sphere approx.

        dmdtOxy = React_trans_coeff * cell_area * vof_water * C_R(i_cell, t_liq) * (Oxy_eq - C_UDSI(i_cell, t_liq, Oxy)); // (kg/m3.s)

        dS[eqn] = - React_trans_coeff * cell_area * vof_water * C_R(i_cell, t_liq);
    }

    C_UDMI(i_cell, t_mix, Oxy_react_rate) = dmdtOxy / C_VOLUME(i_cell, t_mix);
    C_UDMI(i_cell, t_mix, Oxy_react_area) = cell_area;
    C_UDMI(i_cell, t_mix, Oxy_bubble_vof) = vof_bubble;

    return dmdtOxy; // (kg/m3.s)
#endif  
    return 0.0;
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_write_Oxy_mass)
/*************************************************************************************/
{
#if RP_NODE

#if 1

  int       i_cell;
  
  double    oxy_mass, oxy_mass_global;

  Domain    *d = Get_Domain(1);
  
  Thread    *t = NULL, *t_liq = NULL;
  
  char      filename[80] = "./CFD_Oxy.out";

  FILE      *f_out = NULL;

#endif

    // calc gas vol
    {
        oxy_mass = 0.0;
        
        thread_loop_c(t,d){ 

            t_liq = THREAD_SUB_THREAD(t, liq_phase_id);

            if((THREAD_STORAGE(t_liq, SV_VOF)       != NULL) &&
               (THREAD_STORAGE(t_liq, SV_UDS_I(Oxy))!= NULL)){
            
                begin_c_loop_int(i_cell, t){
         
                    oxy_mass += C_UDSI(i_cell, t_liq, Oxy) * C_VOF(i_cell, t_liq) * C_VOLUME(i_cell, t) * C_R(i_cell, t_liq);
                    
                }end_c_loop_int(i_cell, t)
            }
        }
        
        oxy_mass_global = PRF_GRSUM1(oxy_mass);
    }

    // node-0 writes gas_vol_global
    if(myid == 0){
        
        // open file
        {
            if(CFD_Oxy_initialized == 0){
                
                f_out = fopen(filename, "w");
                
                CFD_Oxy_initialized = 1;
            }
            else{

                f_out = fopen(filename, "a");
            }
                
            if(f_out == NULL){

                Message0("\nERROR: Could not open %s", filename);

                return;
            }
        }

        fprintf(f_out, "%e %e\n", CURRENT_TIME, oxy_mass_global);

        fclose(f_out);
    }

    Message0("\nCFD_write_Oxy_mass\n"); 
 
#endif  
}