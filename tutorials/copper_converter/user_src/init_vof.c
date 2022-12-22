#include "slopping.h"

#define HS 	0.18
#define HSL 	0.28

/*************************************************************************************/
DEFINE_INIT(set_VOF_slag,d)
/*************************************************************************************/
{
  cell_t c;
  Thread *t,*t_gas,*t_slag,*t_copper;
  real x[ND_ND];

  Message0("\n...set_VOF_slag...\n");

  thread_loop_c(t,d){
    t_slag=THREAD_SUB_THREAD(t,0);
    t_copper=THREAD_SUB_THREAD(t,1);
    t_gas=THREAD_SUB_THREAD(t,2);
    begin_c_loop_all(c,t){
      C_CENTROID(x,c,t);
      if(x[2]<HS){
        C_VOF(c,t_copper)=1.;
        C_VOF(c,t_slag)=0.;
        C_VOF(c,t_gas)=0.;
      }else if(x[2]<HSL){
        C_VOF(c,t_copper)=0.;
        C_VOF(c,t_slag)=1.;
        C_VOF(c,t_gas)=0.;     
      }else{
        C_VOF(c,t_copper)=0.;
        C_VOF(c,t_slag)=0.;
        C_VOF(c,t_gas)=1.;
  }}end_c_loop_all(c,t)}

  
}

/*************************************************************************************/
DEFINE_INIT(set_VOF,d)
/*************************************************************************************/
{
  cell_t c;
  Thread *t,*t_g,*t_f;
  real x[ND_ND];

  thread_loop_c(t,d){
    t_f=THREAD_SUB_THREAD(t,0);
    t_g=THREAD_SUB_THREAD(t,1);
    begin_c_loop_all(c,t){
      C_CENTROID(x,c,t);
      if(x[2]<HS){
        C_VOF(c,t_f)=1.;
        C_VOF(c,t_g)=0.;
      }else{
        C_VOF(c,t_f)=0.;
        C_VOF(c,t_g)=1.;
  }}end_c_loop_all(c,t)}

  Message0("\n...set_VOF...\n");
  
}
