#include "udf.h"

#include <stdio.h>

/* (C)  2025/26
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/  

#if RP_NODE

    enum{
        gas,
        solid,
        Phase_name_count
    };

    enum{
        mix_solid,
        sec_gas,
        UDSI_name_count
    };

    enum{
        mix_solid_vof,
        UDMI_name_count
    };
    static int Startup_energy_monitor_initialized = 0;
    static int Mix_ind_initialized = 0;
    static int Mass_monitor_initialized = 0;

    static int    dmean_initialized = 0;
    static double dmean_mix_0 = 0.0;

#endif

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_write_energy)
/*************************************************************************************/
{
#if RP_NODE

#if 1

    int       i_cell;

    double    vel_mag;
    double    resolved_energy[2], vel[3];

    Domain    *d = Get_Domain(1);
    Thread    *t = NULL, *t_gas = NULL, *t_solid = NULL;

    FILE      *f_out = NULL;
    char      filename[80] = "CFD_start_energy.out";

#endif

    // calc total kinetic energy (resolved and unresolved)
    {
        resolved_energy[gas  ] = 0.0;
        resolved_energy[solid] = 0.0;

        thread_loop_c(t,d){ 

            t_gas =   THREAD_SUB_THREAD(t, gas  );
            t_solid = THREAD_SUB_THREAD(t, solid);

            begin_c_loop_int(i_cell, t){

                NV_D(vel, =, C_U(i_cell, t_gas), C_V(i_cell, t_gas), C_W(i_cell, t_gas));
                vel_mag = NV_MAG(vel);

                resolved_energy[gas] += C_VOLUME(i_cell, t) * C_R(i_cell, t_gas) * C_VOF(i_cell, t_gas) * vel_mag * vel_mag / 2.0;

                NV_D(vel, =, C_U(i_cell, t_solid), C_V(i_cell, t_solid), C_W(i_cell, t_solid));
                vel_mag = NV_MAG(vel);

                resolved_energy[solid] += C_VOLUME(i_cell, t) * C_R(i_cell, t_solid) * C_VOF(i_cell, t_gas) * vel_mag * vel_mag / 2.0;

            }

        end_c_loop_int(i_cell, t)}

        resolved_energy[gas  ] =   PRF_GRSUM1(resolved_energy[gas  ]);
        resolved_energy[solid] =   PRF_GRSUM1(resolved_energy[solid]);
    }


    // node-0 writes energies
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

        fprintf(f_out, "%e %e %e\n", CURRENT_TIME, resolved_energy[gas], resolved_energy[solid]);

        fclose(f_out);
    }

    Message0("\nCFD_write_energy\n"); 

#endif
}


/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_write_mix_ind)
/*************************************************************************************/
{
#if RP_NODE

#if 1

    int       i_cell;

    double    mass;
    double    mass_mix, mean_mix, dmean_mix, mix_ind;

    Domain    *d = Get_Domain(1);
    Thread    *t = NULL, *t_solid = NULL;

    FILE      *f_out = NULL;
    char      filename[80] = "CFD_mix_ind.out";

#endif

    // calc mean concs
    {
        mass =     0.0;
        mass_mix = 0.0;
        mean_mix = 0.0;

        thread_loop_c(t,d){ 

            t_solid = THREAD_SUB_THREAD(t, solid);

            begin_c_loop_int(i_cell,t){

                mass +=     C_VOLUME(i_cell, t) * C_VOF(i_cell, t_solid) * C_R(i_cell, t_solid);
                mass_mix += C_VOLUME(i_cell, t) * C_VOF(i_cell, t_solid) * C_R(i_cell, t_solid) * C_UDSI(i_cell, t_solid, mix_solid);

            }end_c_loop_int(i_cell,t)
        }

        mass =     PRF_GRSUM1(mass);
        mass_mix = PRF_GRSUM1(mass_mix);

        if(mass > 0.0){

            mean_mix = mass_mix / mass;
        }
    }

    // calc dmean concs
    {
        mass_mix =  0.0;
        dmean_mix = 0.0;

        thread_loop_c(t,d){

            t_solid = THREAD_SUB_THREAD(t, solid);

            begin_c_loop_int(i_cell,t){

                mass_mix += C_VOLUME(i_cell, t) * C_VOF(i_cell, t_solid) * C_R(i_cell, t_solid)

                            * fabs(C_UDSI(i_cell, t_solid, mix_solid) - mean_mix);

            }end_c_loop_int(i_cell,t)
        }

        mass_mix = PRF_GRSUM1(mass_mix);

        if(mass > 0.0){

            dmean_mix = mass_mix / mass;
        }

        if(dmean_initialized == 0){

            dmean_mix_0 = dmean_mix;

            dmean_initialized = 1;
        }
    }

    // node-0 writes mixing indices
    if(myid == 0){

        // open file
        {
            if(Mix_ind_initialized == 0){

                f_out = fopen(filename, "w");

                Mix_ind_initialized = 1;
            }
            else{

                f_out = fopen(filename, "a");
            }
                
            if(f_out == NULL){

                Message0("\nERROR: Could not open %s", filename);

                return;
            }
        }

        mix_ind = 1.0 - dmean_mix/dmean_mix_0;

        fprintf(f_out, "%e %e\n", CURRENT_TIME, mix_ind);

        fclose(f_out);
    }

    Message0("\nCFD_write_mix_ind\n"); 

#endif
}


/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_write_mass)
/*************************************************************************************/
{
#if RP_NODE

#if 1

    int       i_cell;

    double    sec_gas_mass;

    Domain    *d = Get_Domain(1);
    Thread    *t = NULL, *t_gas = NULL;

    FILE      *f_out = NULL;
    char      filename[80] = "CFD_mass.out";

#endif

    // calc sec_gas_mass
    {
        sec_gas_mass =        0.0;

        thread_loop_c(t,d){

            t_gas = THREAD_SUB_THREAD(t, gas);

            begin_c_loop_int(i_cell,t){

                sec_gas_mass +=   C_VOLUME(i_cell, t) * C_VOF(i_cell, t_gas) * C_R(i_cell, t_gas)

                                * C_UDSI(i_cell, t_gas, sec_gas);

            }end_c_loop_int(i_cell,t)
        }

        sec_gas_mass =   PRF_GRSUM1(sec_gas_mass);
    }

    // node-0 writes CoGs
    if(myid == 0){

        // open file
        {
            if(Mass_monitor_initialized == 0){

                f_out = fopen(filename, "w");

                Mass_monitor_initialized = 1;
            }
            else{

                f_out = fopen(filename, "a");
            }
                
            if(f_out == NULL){

                Message0("\nERROR: Could not open %s", filename);

                return;
            }
        }

        fprintf(f_out, "%e %e\n", CURRENT_TIME, sec_gas_mass);

        fclose(f_out);
    }

    Message0("\nCFD_write_mass\n"); 

#endif
}


/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_set_solid_mix_UDMI)
/*************************************************************************************/
{
#if RP_NODE

#if 1

    int       i_cell;

    Domain    *d = Get_Domain(1);
    Thread    *t = NULL, *t_solid = NULL;

#endif

    // set UDMI field for mix_solid * vof
    {
        thread_loop_c(t,d){

            t_solid = THREAD_SUB_THREAD(t, solid);

            begin_c_loop_int(i_cell,t){

                C_UDMI(i_cell, t, mix_solid_vof) =   C_VOF(i_cell, t_solid) * C_UDSI(i_cell, t_solid, mix_solid);

            }end_c_loop_int(i_cell,t)
        }
    }

    Message0("\nCFD_set_solid_mix_UDMI\n"); 

#endif
}
