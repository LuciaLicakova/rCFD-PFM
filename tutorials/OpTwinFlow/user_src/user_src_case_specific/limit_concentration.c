#include "rh_plant.h"

/* (C) 	2016 
	Stefan Pirker
	Particulate Flow Modelling
	Johannes Kepler University, Linz, Austria
	www.particulate-flow.at
*/	

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(limit_conc)
/*************************************************************************************/
{
  Domain *d;
  Thread *t,*tliq;
  cell_t c;
    
  d=Get_Domain(1);
	     
  thread_loop_c(t,d){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){
      if(C_YI(c,tliq,SPEC_H)>SPEC_H_0) C_YI(c,tliq,SPEC_H)=SPEC_H_0;
  }end_c_loop_int(c,t)}

  Message0("\n... limited conc. field ...\n");
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(limit_conc_at_end)
/*************************************************************************************/
{
  Domain *d;
  Thread *t,*tliq;
  cell_t c;

  d=Get_Domain(1);
    
  thread_loop_c(t,d){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){
      if(C_VOF(c,tliq)<VOF_MIN_RESET_CONC) C_YI(c,tliq,SPEC_H)=REACT_H_EQ/2.;
      if(C_YI(c,tliq,SPEC_H)>SPEC_H_0) C_YI(c,tliq,SPEC_H)=SPEC_H_0;
  }end_c_loop_int(c,t)}

}


/*************************************************************************************/
DEFINE_ADJUST(limit_conc_every_iter,d)
/*************************************************************************************/
{
  Thread *t,*tliq;
  cell_t c;
    
  thread_loop_c(t,d){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){
      if(C_VOF(c,tliq)<VOF_MIN_RESET_CONC) C_YI(c,tliq,SPEC_H)=0.;
  }end_c_loop_int(c,t)}

}

/*************************************************************************************/
DEFINE_ON_DEMAND(limit_conc_now)
/*************************************************************************************/
{
  Domain *d;
  Thread *t,*tliq;
  cell_t c;
    
  d=Get_Domain(1);
	     
  thread_loop_c(t,d){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){
      if(C_YI(c,tliq,SPEC_H)>SPEC_H_0) C_YI(c,tliq,SPEC_H)=SPEC_H_0;
  }end_c_loop_int(c,t)}

  Message0("\n... limited conc. field ...\n");
}
