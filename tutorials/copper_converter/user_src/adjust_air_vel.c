#include "slopping.h"

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(adjust_gas_vel)
/*************************************************************************************/
{
  Domain *d;
  Thread *t,*t_gas;
  cell_t c;

  d=Get_Domain(1);

  thread_loop_c(t,d){

  if(NNULLP(THREAD_SUB_THREAD(t,2)))    t_gas=THREAD_SUB_THREAD(t,2);
  else                                  t_gas=THREAD_SUB_THREAD(t,1);

  begin_c_loop_int(c,t){
    if(C_VOF(c,t_gas)>0.95){
      C_U(c,t)=0.;
      C_V(c,t)=0.;
      C_W(c,t)=0.;}
  }end_c_loop_int(c,t)}

  Message0("\nadjusted gas vel. field \n");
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

  if(NNULLP(THREAD_SUB_THREAD(t,2)))    t_gas=THREAD_SUB_THREAD(t,2);
  else                                  t_gas=THREAD_SUB_THREAD(t,1);

  begin_c_loop_int(c,t){
    if(C_VOF(c,t_gas)>0.95){
      C_U(c,t)=0.;
      C_V(c,t)=0.;
      C_W(c,t)=0.;}
  }end_c_loop_int(c,t)}

  Message0("\nadjusted gas vel. field \n");
}
