#include "udf.h"
#include "rh_plant.h"

/* (C)  2016
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

static int  alpha_dt_initialized=0;

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(write_alpha_dt)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_steel;
  cell_t c;

  if(!alpha_dt_initialized) {alpha_dt_initialized=1;

    thread_loop_c(t,d){t_steel=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){

        C_UDMI(c,t,alpha_old)=C_VOF(c,t_steel);

    }end_c_loop_int(c,t)}

  }else{

    thread_loop_c(t,d){t_steel=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){

        C_UDMI(c,t,alpha_dt)=(C_VOF(c,t_steel)-C_UDMI(c,t,alpha_old))/CURRENT_TIMESTEP;
    C_UDMI(c,t,alpha_old)=C_VOF(c,t_steel);

    }end_c_loop_int(c,t)}}

  Message0("\n... wrote alpha_dt ...\n");
}

/*************************************************************************************/
DEFINE_ON_DEMAND(get_flux_imbalance_now)
/*************************************************************************************/
{
  Domain    *d=Get_Domain(1);
  Thread    *t,*tliq,*ct;
  cell_t    c,c0,c1;
  face_t    f;
  double    tot_flux_imbalance=0.,tot_fabs_flux_imbalance=0.;

    thread_loop_c(t,d){begin_c_loop_int(c,t){
        C_UDMI(c,t,flux_imbalance)=0.;
        C_UDMI(c,t,fabs_flux_imbalance)=0.;
    }end_c_loop_int(c,t)}

    thread_loop_f(t,d){if(THREAD_TYPE(t)==THREAD_F_INTERIOR){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_f_loop_int(f,t){

        c0=F_C0(f,t);c1=F_C1(f,t);ct=F_C0_THREAD(f,t);
        C_UDMI(c0,ct,flux_imbalance)-=F_FLUX(f,tliq);
        C_UDMI(c1,ct,flux_imbalance)+=F_FLUX(f,tliq);

        C_UDMI(c0,ct,fabs_flux_imbalance)+=fabs(F_FLUX(f,tliq));
        C_UDMI(c1,ct,fabs_flux_imbalance)+=fabs(F_FLUX(f,tliq));

    }end_f_loop_int(f,t)}}

    thread_loop_c(t,d){begin_c_loop_int(c,t){
        tot_flux_imbalance+=C_UDMI(c,t,flux_imbalance);
        tot_fabs_flux_imbalance+=C_UDMI(c,t,fabs_flux_imbalance);
    }end_c_loop_int(c,t)}

    tot_flux_imbalance=PRF_GRSUM1(tot_flux_imbalance);tot_fabs_flux_imbalance=PRF_GRSUM1(tot_fabs_flux_imbalance);

    Message0("\n... total flux imbalance %f, tot_fabs_flux_imbalance %f ...\n",tot_flux_imbalance,tot_fabs_flux_imbalance);
}
