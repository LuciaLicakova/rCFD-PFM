#include "udf.h"
#include "rh_plant.h"

/* (C)  2016
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(write_circ_rate)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*tliq;
  face_t f;
  double circ=0.,x[3];
#if RP_HOST
  FILE *fi_c=fopen("circ_rate.out","a");
#endif

  thread_loop_f(t,d){if(THREAD_TYPE(t)==THREAD_F_INTERIOR){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_f_loop_int(f,t){

    F_CENTROID(x,f,t);
    if((x[0]>0.)&&(x[2]>3.98)&&(x[2]<4.02)){    /* slice in down snorkel */

      circ+=fabs(F_FLUX(f,tliq));          /* (kg/s) */

  }}end_f_loop_int(f,t)}}

#if RP_NODE
  circ=PRF_GRSUM1(circ);
#endif

  node_to_host_real_1(circ);

#if RP_HOST
  fprintf(fi_c,"%f %e\n",CURRENT_TIME,circ);
  fclose(fi_c);
#endif

  Message0("\n... wrote circ rate ...\n");
}

