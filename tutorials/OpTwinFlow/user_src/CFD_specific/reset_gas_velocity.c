#include "udf.h"
#include "rh_plant.h"
#include "rh_rec.h"

/* (C)  2015
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(adjust_gas_vel)
/*************************************************************************************/
{
  Domain *d;
  Thread *t,*t_gas;
  cell_t c;

  d=Get_Domain(1);

  thread_loop_c(t,d){

    if(NNULLP(THREAD_SUB_THREAD(t,2)))  t_gas=THREAD_SUB_THREAD(t,2);
    else                                t_gas=THREAD_SUB_THREAD(t,1);

    begin_c_loop_int(c,t){
      if(C_VOF(c,t_gas)>VOF_GAS_VEL_RESET){
        C_U(c,t)=0.;
        C_V(c,t)=0.;
        C_W(c,t)=0.;}
  }end_c_loop_int(c,t)}

  Message0("\n... adjusted gas vel. field ...\n");
}

/*************************************************************************************/
DEFINE_ADJUST(adjust_gas_vel_every_iter,d)
/*************************************************************************************/
{
  Thread *t,*t_gas;
  cell_t c;


  thread_loop_c(t,d){

    if(NNULLP(THREAD_SUB_THREAD(t,2)))     t_gas=THREAD_SUB_THREAD(t,2);
    else                     t_gas=THREAD_SUB_THREAD(t,1);

    begin_c_loop_int(c,t){
      if(C_VOF(c,t_gas)>VOF_GAS_VEL_RESET){
        C_U(c,t)=0.;
        C_V(c,t)=0.;
        C_W(c,t)=0.;}
  }end_c_loop_int(c,t)}

}

/*************************************************************************************/
DEFINE_ON_DEMAND(adjust_gas_vel_now)
/*************************************************************************************/
{
  Domain *d;
  Thread *t,*t_gas;
  cell_t c;

  d=Get_Domain(1);

  thread_loop_c(t,d){

    if(NNULLP(THREAD_SUB_THREAD(t,2)))     t_gas=THREAD_SUB_THREAD(t,2);
    else                     t_gas=THREAD_SUB_THREAD(t,1);

    begin_c_loop_int(c,t){
      if(C_VOF(c,t_gas)>VOF_GAS_VEL_RESET){
        C_U(c,t)=0.;
        C_V(c,t)=0.;
        C_W(c,t)=0.;}
  }end_c_loop_int(c,t)}

  Message0("\n... adjusted gas vel. field ...\n");
}
