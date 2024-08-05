#include "udf.h"
#include "rh_plant.h"

/* (C)  2016
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/


/*************************************************************************************/
DEFINE_EXECUTE_AT_END(remove_gas_from_steel)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_gas,*t_steel;
  cell_t c;
  double x[3];

  thread_loop_c(t,d){

    t_steel=THREAD_SUB_THREAD(t,PH_LIQ);
    t_gas=THREAD_SUB_THREAD(t,PH_GAS);

     begin_c_loop_int(c,t){
       C_CENTROID(x,c,t);
       if(x[2]<(LIQ_VC_LEVEL-0.5)){
         C_VOF(c,t_steel)=1.;C_VOF(c,t_gas)=0.;}
  }end_c_loop_int(c,t)}

  Message0("\n... removed gas from lower steel bath ...\n");
}
