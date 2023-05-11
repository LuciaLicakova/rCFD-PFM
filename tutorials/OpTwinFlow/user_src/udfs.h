#include "udf.h"

#define MONITORING_TIMESTEP 0.02

#define REACT_MAGN_FACTOR 1.0
#define RHO_METAL 2750.0
#define RHO_PART     1.6
#define MU_METAL     0.13
#define GRAVITY      9.81
#define SURF_TENS    0.07
                                                                /* vof_init */
#define Z_MIN  0.0	 /* min. and max. converter height (m), needed for init */
#define Z_MAX  6.2
#define DEL_Z 0.01                                         /* step for init */

#define MASS_METAL 230000.0                      /* total mass for init, kg */
/*#define SPEC_METAL_START 0.04*/                /* marker WEIGHT perc. - START */
/*#define SPEC_BUBBLE_START 0.0*/

/*#define L   255*/                            /* reaction equilibrium constant */
/*#define kb  1.e-2*/                 /* mass transfer coefficient bubble (m/s) */
/*#define km  1.e-2*/                  /* mass transfer coefficient metal (m/s) */

#define ALPHACP 1.0                                        /* 4way-coupling */
#define PS 10.0
#define BETA 1.0
#define PART_F_FACT 0.0005

#define ALPHA_LIMIT 0.61                                         /* mapping */
#define C_MAP 0.105

#define SMALL_NR     1.e-10                                    /* VOF - LES */
#define C_sigma      1.0
#define TIMESTEP_SOURCE_START 10

/*#define MIN_MAX_PERC 0.985*/                       /* for plotting, animation */

#define T_STEADY 0.0                /* reactions actually start immediately */

/*real bubReactMass;*/

enum                                                         /* USER FIELDS */
{
  alpha_p,    /* bubble concentration in a cell */
  surface_p,  /* m^2, total bubble surface in a cell */
  react,
  mixEffMetal,
  tauS,
  dtauSdx,
  dtauSdy,
  dtauSdz,
  alpha,
  dAlphadx,         /* 10 */
  dAlphady,
  dAlphadz,
  deltaS,
  nx,
  ny,
  nz,
  kappaN,
  laplacianAlpha,
  mut,
  tauUU00,          /* 20 */
  tauUU01,
  tauUU02,
  tauUU11,
  tauUU12,
  tauUU22,
  Smomx,
  Smomy,
  Smomz,
  Smass,            /* 29 */
  UDMI_NUM
};

enum                                                  /* Species in a phase */
{
 PHASE_SPEC,
 PHASE_PURE,
 NUM_OF_MY_SPECS
};

enum                                                  /* DPM user variables */
{
  part_volume,
  part_surface,
  part_num_in_parcel,
  part_Re,
  part_Eo,
  part_c,
  p_map,             /* 7 */
  TP_USER_NUM
};

/* ------------------------------------------------------------------------ */

