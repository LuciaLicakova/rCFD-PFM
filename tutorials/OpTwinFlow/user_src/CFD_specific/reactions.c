#include "udf.h"
#include "rh_plant.h"

/* (C)  2016
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(set_reaction_at_end)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_steel;
  cell_t c;
  double A_bubbles,A_droplets;

  if(CURRENT_TIME>REACT_START_TIME){     /* consider reactions */

  thread_loop_c(t,d){

    begin_c_loop_int(c,t){
      C_UDMI(c,t,react_H)=0.;C_UDMI(c,t,react_H_dS)=0.;
    }end_c_loop_int(c,t)

    begin_c_loop_int(c,t){t_steel=THREAD_SUB_THREAD(t,PH_LIQ);
      if(C_VOF(c,t_steel)>REACT_VOF_MIN){

        /* no volume displacement due to bubble plumes is considered */

        /* bubble plumes */
        if(C_UDMI(c,t,alpha_b)>1.) C_UDMI(c,t,alpha_b)=1.;
        A_bubbles=6.*C_UDMI(c,t,alpha_b)*(1.-C_UDMI(c,t,alpha_b))/REACT_D_BUBBLE*C_VOLUME(c,t);

        /* free surface, splashing */
        A_droplets=6.*C_VOF(c,t_steel)*(1.-C_VOF(c,t_steel))/REACT_D_DROPLET*C_VOLUME(c,t);

        C_UDMI(c,t,react_H_area)=A_bubbles+A_droplets;

        /* reaction rate [H] => H */
        /*********************************************************************************************************/
        C_UDMI(c,t,react_H) = REACT_H_KAPPA*C_UDMI(c,t,react_H_area)/C_VOLUME(c,t) *
                              (C_R(c,t_steel)*C_YI(c,t_steel,SPEC_H) -
                              C_R(c,t_steel)*REACT_H_EQ);        /* (kg/m³s) */
        /*********************************************************************************************************/


        /* internal control, set implicit terms */

        /* reaction from steel to gas ? */
        if (C_UDMI(c,t,react_H)>0.){

          /* enough material for reaction ? */
          if(C_UDMI(c,t,react_H)<C_R(c,t_steel)*C_VOF(c,t_steel)*C_YI(c,t_steel,SPEC_H)/CURRENT_TIMESTEP){
            C_UDMI(c,t,react_H_dS) = REACT_H_KAPPA*(C_UDMI(c,t,react_H_area)/C_VOLUME(c,t))*C_R(c,t_steel);
          }else{
            C_UDMI(c,t,react_H)=C_R(c,t_steel)*C_VOF(c,t_steel)*C_YI(c,t_steel,SPEC_H)/CURRENT_TIMESTEP;
            C_UDMI(c,t,react_H_dS) = C_R(c,t_steel)*C_VOF(c,t_steel)/CURRENT_TIMESTEP;}

        /* reaction from gas to steel ? */
        }else{

          /* not needed in this case, see AOD project */

    }}end_c_loop_int(c,t)}

    Message0("\n... reaction sources set ...\n");

  }}else{ /* no reactions considered...*/

    thread_loop_c(t,d){
      t_steel=THREAD_SUB_THREAD(t,PH_LIQ);
      begin_c_loop_int(c,t){
        C_YI(c,t_steel,SPEC_H)=SPEC_H_0;
        C_UDMI(c,t,react_H)=0.;
    }end_c_loop_int(c,t)}

    Message0("\n... reaction sources not set ...\n");
  }
}



/*************************************************************************************/
DEFINE_SOURCE(react_H_source,c,t,dS,eqn)
/*************************************************************************************/
{
    dS[eqn] = -C_UDMI(c,t,react_H_dS);
    return -C_UDMI(c,t,react_H);
}


/*************************************************************************************/
DEFINE_EXECUTE_AT_END(write_statistics)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_steel;
  cell_t c;
  double react_area_tot=0.,react_tot=0.;
  double steel_mass=0.,steel_mass_spec=0.;

#if RP_HOST
  FILE *fi_re=fopen("global_react.out","a");
  FILE *fi_sp=fopen("global_spec.out","a");
  double spec_steel_mean=0.;
#endif

  thread_loop_c(t,d){

    t_steel=THREAD_SUB_THREAD(t,PH_LIQ);

    begin_c_loop_int(c,t){

      react_area_tot+=C_UDMI(c,t,react_H_area);
      react_tot+=C_UDMI(c,t,react_H)*C_VOLUME(c,t);

      steel_mass+=C_VOF(c,t_steel)*C_R(c,t_steel)*C_VOLUME(c,t);
      steel_mass_spec+=C_VOF(c,t_steel)*C_R(c,t_steel)*C_VOLUME(c,t)*C_YI(c,t_steel,SPEC_H);

  }end_c_loop_int(c,t)}

#if RP_NODE
  react_area_tot=PRF_GRSUM1(react_area_tot);react_tot=PRF_GRSUM1(react_tot);
  steel_mass=PRF_GRSUM1(steel_mass);steel_mass_spec=PRF_GRSUM1(steel_mass_spec);
#endif

  node_to_host_real_2(react_area_tot,react_tot);
  node_to_host_real_2(steel_mass,steel_mass_spec);

#if RP_HOST
  if(steel_mass>0.) spec_steel_mean=steel_mass_spec/steel_mass;

  fprintf(fi_re,"%f %e %e\n",CURRENT_TIME,react_area_tot,react_tot);
  fprintf(fi_sp,"%f %e %e\n",CURRENT_TIME,steel_mass,spec_steel_mean);
  fclose(fi_re);fclose(fi_sp);
#endif

  Message0("\n... wrote reaction statistics ...\n");
}

/*************************************************************************************/
DEFINE_ON_DEMAND(write_statistics_now)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t,*t_steel;
  cell_t c;
  double react_area_tot=0.,react_tot=0.;
  double steel_mass=0.,steel_mass_spec=0.;

#if RP_HOST
  FILE *fi_re=fopen("global_react.out","a");
  FILE *fi_sp=fopen("global_spec.out","a");
  double spec_steel_mean=0.;
#endif

  thread_loop_c(t,d){

    t_steel=THREAD_SUB_THREAD(t,PH_LIQ);

    begin_c_loop_int(c,t){

      react_area_tot+=C_UDMI(c,t,react_H_area);
      react_tot+=C_UDMI(c,t,react_H)*C_VOLUME(c,t);

      steel_mass+=C_VOF(c,t_steel)*C_R(c,t_steel)*C_VOLUME(c,t);
      steel_mass_spec+=C_VOF(c,t_steel)*C_R(c,t_steel)*C_VOLUME(c,t)*C_YI(c,t_steel,SPEC_H);

  }end_c_loop_int(c,t)}

#if RP_NODE
  react_area_tot=PRF_GRSUM1(react_area_tot);react_tot=PRF_GRSUM1(react_tot);
  steel_mass=PRF_GRSUM1(steel_mass);steel_mass_spec=PRF_GRSUM1(steel_mass_spec);
#endif

  node_to_host_real_2(react_area_tot,react_tot);
  node_to_host_real_2(steel_mass,steel_mass_spec);

#if RP_HOST
  if(steel_mass>0.) spec_steel_mean=steel_mass_spec/steel_mass;

  fprintf(fi_re,"%f %e %e\n",CURRENT_TIME,react_area_tot,react_tot);
  fprintf(fi_sp,"%f %e %e\n",CURRENT_TIME,steel_mass,spec_steel_mean);
  fclose(fi_re);fclose(fi_sp);
#endif

  Message0("\n... wrote reaction statistics ...\n");
}
