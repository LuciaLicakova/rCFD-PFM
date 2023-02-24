#include "slopping.h"

#define CU_GLOBAL       88870.0
#define CU_GLOBAL_SLAG  1975.

#define CU_MAXZ         -1.
#define SLAG_MAX_VOF    0.05

#define K_CU_MASS       1e2
#define K_SLAG_MASS     1e2

#define K_REMOVE_DISP_GES   5e0
#define MIN_VOF_REMOVE_GAS  1e-3
#define MAX_VOF_REMOVE_GAS  2e-1


/*************************************************************************************/
DEFINE_EXECUTE_AT_END(adjust_mass_three_phase)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_cu,*t_slag,*t_gas;
  cell_t c;
  real cu_mass=0.,slag_mass=0.,x[3];

  thread_loop_c(t,d){
    t_slag=THREAD_SUB_THREAD(t,0);
    t_cu=THREAD_SUB_THREAD(t,1);
    begin_c_loop_int(c,t){
      slag_mass+=C_VOF(c,t_slag)*C_R(c,t_slag)*C_VOLUME(c,t);
      cu_mass+=C_VOF(c,t_cu)*C_R(c,t_cu)*C_VOLUME(c,t);
  }end_c_loop_int(c,t)}

#if RP_NODE
  cu_mass=PRF_GRSUM1(cu_mass);
  slag_mass=PRF_GRSUM1(slag_mass);
#endif

  node_to_host_real_2(cu_mass,slag_mass);
  host_to_node_real_2(cu_mass,slag_mass);

  thread_loop_c(t,d){
    t_slag=THREAD_SUB_THREAD(t,0);
    t_cu=THREAD_SUB_THREAD(t,1);
    t_gas=THREAD_SUB_THREAD(t,2);
    begin_c_loop_int(c,t){

      C_CENTROID(x,c,t);
      if(x[2]<CU_MAXZ){ C_UDMI(c,t,cu_source)=K_CU_MASS*(CU_GLOBAL-cu_mass);                /* (kg/s.m3) */
                    /*C_UDMI(c,t,react1)+=C_YI(c,t_cu,SPEC1_ID)*C_UDMI(c,t,cu_source);
                    C_UDMI(c,t,react1_dS)+=C_UDMI(c,t,cu_source);
                    C_UDMI(c,t,react2)+=C_YI(c,t_cu,SPEC2_ID)*C_UDMI(c,t,cu_source);
                    C_UDMI(c,t,react2_dS)+=C_UDMI(c,t,cu_source);*/
      }else             C_UDMI(c,t,cu_source)=0.;

      if(C_VOF(c,t_slag)>SLAG_MAX_VOF)  C_UDMI(c,t,slag_source)=K_SLAG_MASS*(CU_GLOBAL_SLAG-slag_mass); /* (kg/s.m3) */
      else                              C_UDMI(c,t,slag_source)=0.;


      if((C_VOF(c,t_gas)<MAX_VOF_REMOVE_GAS)&&(C_VOF(c,t_gas)>MIN_VOF_REMOVE_GAS))
                    C_UDMI(c,t,gas_source)=-K_REMOVE_DISP_GES*C_VOF(c,t_gas);
      else          C_UDMI(c,t,gas_source)=0.;

  }end_c_loop_int(c,t)}


  Message0("\n... adjusted global masses: %f , %f...\n",cu_mass, slag_mass);


}


/*************************************************************************************/
DEFINE_EXECUTE_AT_END(adjust_mass_two_phase)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_cu;
  cell_t c;
  real cu_mass;

  cu_mass=0.;
  thread_loop_c(t,d){
    t_cu=THREAD_SUB_THREAD(t,0);
    begin_c_loop_int(c,t){
      cu_mass+=C_VOF(c,t_cu)*C_R(c,t_cu)*C_VOLUME(c,t);
  }end_c_loop_int(c,t)}

#if RP_NODE
  cu_mass=PRF_GRSUM1(cu_mass);
#endif

  node_to_host_real_1(cu_mass);
  host_to_node_real_1(cu_mass);

  thread_loop_c(t,d){
    t_cu=THREAD_SUB_THREAD(t,0);
    begin_c_loop_int(c,t){
      C_UDMI(c,t,cu_source)=(CU_GLOBAL-cu_mass)*
                            C_VOF(c,t_cu)*C_R(c,t_cu)/cu_mass;    /* (kg/s.m3) */
  }end_c_loop_int(c,t)}

  Message0("\n... adjusted global mass: %f ...\n",cu_mass);
}


/*************************************************************************************/
DEFINE_SOURCE(metal_mass,c,t,dS,eqn)
/*************************************************************************************/
{
    return  C_UDMI(c,t,cu_source);
}
DEFINE_SOURCE(slag_mass,c,t,dS,eqn)
{
    return  C_UDMI(c,t,slag_source);
}
DEFINE_SOURCE(remove_dispered_gas_in_liquid,c,t,dS,eqn)
{
    return  C_UDMI(c,t,gas_source);
}



