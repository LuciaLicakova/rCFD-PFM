#include "udf.h"
#include "rh_plant.h"


/*************************************************************************************/
DEFINE_ON_DEMAND(adjust_mass_now)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_steel;
  cell_t c;
  real steel_mass;

  steel_mass=0.;
  thread_loop_c(t,d){
    t_steel=THREAD_SUB_THREAD(t,PH_LIQ);
    begin_c_loop_int(c,t){
      steel_mass+=C_VOF(c,t_steel)*C_R(c,t_steel)*C_VOLUME(c,t);
  }end_c_loop_int(c,t)}

#if RP_NODE
  steel_mass=PRF_GRSUM1(steel_mass);
#endif

  node_to_host_real_1(steel_mass);

  thread_loop_c(t,d){
    t_steel=THREAD_SUB_THREAD(t,PH_LIQ);
    begin_c_loop_int(c,t){
      C_UDMI(c,t,liq_source)=(LIQ_MASS-steel_mass)*
                                C_VOF(c,t_steel)*C_R(c,t_steel)/steel_mass;     /* (kg/s.m3) */
  }end_c_loop_int(c,t)}

  Message0("\n... global mass: %f initial mass: %f...\n",steel_mass,(double)LIQ_MASS);
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(adjust_mass)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_steel;
  cell_t c;
  real steel_mass;

  steel_mass=0.;
  thread_loop_c(t,d){
    t_steel=THREAD_SUB_THREAD(t,PH_LIQ);
    begin_c_loop_int(c,t){
      steel_mass+=C_VOF(c,t_steel)*C_R(c,t_steel)*C_VOLUME(c,t);
  }end_c_loop_int(c,t)}

#if RP_NODE
  steel_mass=PRF_GRSUM1(steel_mass);
#endif

  node_to_host_real_1(steel_mass);

  thread_loop_c(t,d){
    t_steel=THREAD_SUB_THREAD(t,PH_LIQ);
    begin_c_loop_int(c,t){
      C_UDMI(c,t,liq_source)=(LIQ_MASS-steel_mass)*
                                C_VOF(c,t_steel)*C_R(c,t_steel)/steel_mass;     /* (kg/s.m3) */
  }end_c_loop_int(c,t)}

  Message0("\n... global mass: %f initial mass: %f...\n",steel_mass,(double)LIQ_MASS);
}


/*************************************************************************************/
DEFINE_SOURCE(metal_mass,c,t,dS,eqn)
/*************************************************************************************/
{
    return  C_UDMI(c,t,liq_source);
}
