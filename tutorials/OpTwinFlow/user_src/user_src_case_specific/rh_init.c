#include "rh_plant.h"

/* (C) 	2016 
	Stefan Pirker
	Particulate Flow Modelling
	Johannes Kepler University, Linz, Austria
	www.particulate-flow.at
*/	


/*************************************************************************************/
DEFINE_INIT(set_vel_fluc,d)
/*************************************************************************************/
{
  cell_t c;
  Thread *t;
  real rand_real;
  
  thread_loop_c(t,d){begin_c_loop_all(c,t){

        /* init v-fluc (for LES) */
        rand_real=-1.+2.*(double)rand()/(double)RAND_MAX; 	/* [-1..1] */
        C_U(c,t)=rand_real*V_FLUC_MAX;
        rand_real=-1.+2.*(double)rand()/(double)RAND_MAX; 	/* [-1..1] */
        C_V(c,t)=rand_real*V_FLUC_MAX;
        rand_real=-1.+2.*(double)rand()/(double)RAND_MAX; 	/* [-1..1] */
        C_W(c,t)=rand_real*V_FLUC_MAX;
      
  }end_c_loop_all(c,t)}

  Message0("\n...set_vel_fluc...\n");
}


/*************************************************************************************/
DEFINE_INIT(set_volume_fraction,d)
/*************************************************************************************/
{
  cell_t c;
  Thread *t,*tliq,*tgas;
  real x[3];
  
  thread_loop_c(t,d){
    tliq=THREAD_SUB_THREAD(t,PH_LIQ);
    tgas=THREAD_SUB_THREAD(t,PH_GAS);
    begin_c_loop_all(c,t){

    C_CENTROID(x,c,t);
    if(x[2]<LIQ_VC_LEVEL){ 	
       C_VOF(c,tliq)=1.;C_VOF(c,tgas)=0.;}
    else{							
       C_VOF(c,tliq)=0.;C_VOF(c,tgas)=1.;}
      
  }end_c_loop_all(c,t)}

  Message0("\n...set initial volume fraction...\n");
}

/*************************************************************************************/
DEFINE_INIT(set_conc,d)
/*************************************************************************************/
{
  cell_t c;
  Thread *t,*tliq;
  
  thread_loop_c(t,d){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){
      C_YI(c,tliq,SPEC_H)=SPEC_H_0;
  }end_c_loop_int(c,t)}

  Message0("\n... initialized conc. field ...\n");
}

/*************************************************************************************/
DEFINE_ON_DEMAND(init_test_conc_now)
/*************************************************************************************/
{
  Domain *d;
  Thread *t,*tliq;
  cell_t c;
  double x[3];
    
  d=Get_Domain(1);
	     
  thread_loop_c(t,d){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){
      C_CENTROID(x,c,t);
      if(x[2]<1.)      	C_YI(c,tliq,SPEC_H)=SPEC_H_0;
      else 		C_YI(c,tliq,SPEC_H)=SPEC_H_0;
  }end_c_loop_int(c,t)}

  Message0("\n... initialized test conc. field ...\n");
}
