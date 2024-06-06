#include "udf.h"


/* (C)  2016 
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/  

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


