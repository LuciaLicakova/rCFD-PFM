#include "slopping.h"

#define ALPHA_CU_MIN    0.001

#define D_DROPLET       2e-3
#define D_BUBBLE        1e-2

#define K_REACT1        1e-2
#define K_REACT2        1e-2

DEFINE_EXECUTE_AT_END(adjust_reaction_rates)
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_cu,*t_slag;
  cell_t c;
  real alpha_cu,alpha_slag,alpha_bubble;
  real V_cu_slag,A_cu_slag,V_cu_bubble,A_cu_bubble;
  real mass_spec1,react1_ges=0.,mass_spec2,react2_ges=0.;
  real mass_spec1_ges=0.,mass_spec2_ges=0.;
  real slag_mass=0.,cu_mass=0.,bubble_mass=0.;
  real A_cu_slag_ges=0.,A_cu_bubble_ges=0.;
  int i;
#if RP_HOST
  FILE *fi=fopen("noSloshing_react.out","a");
#endif
  thread_loop_c(t,d){
    t_slag=THREAD_SUB_THREAD(t,0);
    t_cu=THREAD_SUB_THREAD(t,1);

    begin_c_loop_int(c,t){
    for(i=0;i<4;i++) C_UDMI(c,t,(react1+i))=0.;
    }end_c_loop_int(c,t)

    begin_c_loop_int(c,t){if(C_VOF(c,t_cu)>ALPHA_CU_MIN){

    /* real volume fractions */
    alpha_cu=C_VOF(c,t_cu)-C_UDMI(c,t,alpha_b)*C_VOF(c,t_cu)/(C_VOF(c,t_cu)+C_VOF(c,t_slag));
    alpha_slag=C_VOF(c,t_slag)-C_UDMI(c,t,alpha_b)*C_VOF(c,t_slag)/(C_VOF(c,t_cu)+C_VOF(c,t_slag));
    alpha_bubble=C_UDMI(c,t,alpha_b);

    /*interfacial areas */
    V_cu_slag=(C_VOF(c,t_cu)+C_VOF(c,t_slag))*C_VOLUME(c,t);
    A_cu_slag=6*alpha_cu*alpha_slag/((alpha_cu+alpha_slag)*D_DROPLET)*V_cu_slag;    /* (m2) */
    A_cu_slag_ges+=A_cu_slag;
    V_cu_bubble=C_VOF(c,t_cu)*C_VOLUME(c,t);
    A_cu_bubble=6*alpha_cu*alpha_bubble/((alpha_cu+alpha_bubble)*D_BUBBLE)*V_cu_bubble;
    A_cu_bubble_ges+=A_cu_bubble;

    /* reaction rates */
    mass_spec1=C_YI(c,t_cu,SPEC1_ID)*alpha_cu*C_R(c,t_cu);                          /* (kg/m3) */
    C_UDMI(c,t,react1)=-A_cu_slag*K_REACT1*mass_spec1/C_VOLUME(c,t);                /* (kg/s.m3), [K_REACT]=(m/s) */
    C_UDMI(c,t,react1_dS)=-A_cu_slag*K_REACT1*alpha_cu*C_R(c,t_cu)/C_VOLUME(c,t);
    react1_ges+=C_UDMI(c,t,react1)*C_VOLUME(c,t);                                   /* (kg/s) */
    mass_spec1_ges+=C_YI(c,t_cu,SPEC1_ID)*C_VOF(c,t_cu)*C_VOLUME(c,t)*C_R(c,t_cu);  /* (kg) */

    mass_spec2=C_YI(c,t_cu,SPEC2_ID)*alpha_cu*C_R(c,t_cu);
    C_UDMI(c,t,react2)=-A_cu_bubble*K_REACT2*mass_spec2/C_VOLUME(c,t);
    C_UDMI(c,t,react2_dS)=-A_cu_bubble*K_REACT2*alpha_bubble*C_R(c,t_cu)/C_VOLUME(c,t);
    react2_ges+=C_UDMI(c,t,react2)*C_VOLUME(c,t);
    mass_spec2_ges+=C_YI(c,t_cu,SPEC2_ID)*C_VOF(c,t_cu)*C_VOLUME(c,t)*C_R(c,t_cu);

  }}end_c_loop_int(c,t)

  begin_c_loop_int(c,t){
    /* control phase masses */
    slag_mass+=C_VOF(c,t_slag)*C_R(c,t_slag)*C_VOLUME(c,t);
    cu_mass+=C_VOF(c,t_cu)*C_R(c,t_cu)*C_VOLUME(c,t);
    bubble_mass+=C_UDMI(c,t,alpha_b)*1.*C_VOLUME(c,t);      /* (kg) */
  }end_c_loop_int(c,t)}

#if RP_NODE
  react1_ges=PRF_GRSUM1(react1_ges);
  react2_ges=PRF_GRSUM1(react2_ges);
  mass_spec1_ges=PRF_GRSUM1(mass_spec1_ges);
  mass_spec2_ges=PRF_GRSUM1(mass_spec2_ges);
  slag_mass=PRF_GRSUM1(slag_mass);
  cu_mass=PRF_GRSUM1(cu_mass);
  bubble_mass=PRF_GRSUM1(bubble_mass);
  A_cu_slag_ges=PRF_GRSUM1(A_cu_slag_ges);
  A_cu_bubble_ges=PRF_GRSUM1(A_cu_bubble_ges);
#endif

  node_to_host_real_6(react1_ges,react2_ges,mass_spec1_ges,mass_spec2_ges,slag_mass,cu_mass);
  node_to_host_real_3(A_cu_slag_ges,A_cu_bubble_ges,bubble_mass);

#if RP_HOST
  fprintf(fi,"%f %f %f %f %f %f %f %f %f %f\n",CURRENT_TIME,mass_spec1_ges,react1_ges,mass_spec2_ges,react2_ges,A_cu_slag_ges,A_cu_bubble_ges,cu_mass,slag_mass,bubble_mass);
  fclose(fi);
  Message("\n... global reaction rates (kg/s): %f , %f...\n",react1_ges,react2_ges);
#endif
}


DEFINE_SOURCE(react1_sink,c,t,dS,eqn)
{
    dS[eqn]=C_UDMI(c,t,react1_dS);
    return  C_UDMI(c,t,react1);
}
DEFINE_SOURCE(react2_sink,c,t,dS,eqn)
{
    dS[eqn]=C_UDMI(c,t,react2_dS);
    return  C_UDMI(c,t,react2);
}
