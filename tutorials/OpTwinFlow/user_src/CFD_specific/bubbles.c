#include "udf.h"
#include "rh_plant.h"

/* (C)  2015
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/


/*************************************************************************************/
DEFINE_DPM_INJECTION_INIT(init_particles,I)
/*************************************************************************************/
{
  Particle     *p;
  loop(p,I->p_init){
     p->user[p_init]=1.;}        /* internal marker to identify new bubbles */
}

/*************************************************************************************/
DEFINE_DPM_SCALAR_UPDATE(bubble_update,c,t,initialize,p)
/*************************************************************************************/
{
  Thread *tg;
  double  mp,d_alpha,k,vp[3],x[3],my_rho;

  if(NNULLP(THREAD_SUB_THREAD(t,2)))    tg=THREAD_SUB_THREAD(t,2);
  else                                  tg=THREAD_SUB_THREAD(t,1);


  /* Initialization */
  /******************/

  if(p->user[p_init]>0.){ p->user[p_init]=-1.;
    p->user[p_flowrate]=P_FLOW_RATE(p);

    /*
    C_CENTROID(x,c,t);
    p->user[p_p0]=PRES_BUBBLE_VC+LIQ_RHO*9.81*fabs(LIQ_VC_LEVEL-x[2]);
    */
  }

  /* post Proc. */
  /**************/

    mp=P_FLOW_RATE(p) * P_DT(p);

    C_CENTROID(x,c,t);
    my_rho=fabs(LIQ_VC_LEVEL-x[2])/1.1*0.8+0.2;

    /*d_alpha    = mp/p->state.rho/C_VOLUME(c,t);*/

    d_alpha    = mp/my_rho/C_VOLUME(c,t);

    C_UDMI(c,t,alpha_b_new) += d_alpha;    /* dpm volume fraction (.) */


  /* mimick liqid-gas reaction */
  /*****************************/

    /*
    C_UDMI(c,t,react_H) = REACT_H_TMP;     (kg/m3.s)
    p->user[p_flowrate]+=C_UDMI(c,t,react_H)*C_VOLUME(c,t)*P_DT(p);
    */


  /* particle velocity limiter */
  /*****************************/

    NV_D(vp,=,p->state.V[0],p->state.V[1],p->state.V[2]);
    if(NV_MAG(vp)>PART_V_MAX){
      k=PART_V_MAX/NV_MAG(vp);  /* 0..1 */
      p->state.V[0]=p->state.V[0]*k;p->state.V[1]=p->state.V[1]*k;p->state.V[2]=p->state.V[2]*k;}


  /* kill bubbles */
  /****************/
  if(C_VOF(c,tg)>0.5) p->stream_index=-1;

}


/*************************************************************************************/
DEFINE_EXECUTE_AT_END(init_bubble_UDMI)
/*************************************************************************************/
{
  Domain *d;
  Thread *t;
  cell_t c;

  d=Get_Domain(1);

  thread_loop_c(t,d){
    begin_c_loop_int(c,t){
      C_UDMI(c,t,alpha_b)=C_UDMI(c,t,alpha_b_new);
      C_UDMI(c,t,alpha_b_new)=0.;
  }end_c_loop_int(c,t)}

  Message0("\n... bubble UDMI initialized ...\n");
}

/* drag law acording to Singh (CORUS), mail 19.10.2009 */
/* all parameters are internal, because an in depth valifdation is still missing */

/*************************************************************************************/
DEFINE_DPM_DRAG(drag_singh_dp,Re,p)
/*************************************************************************************/
{
  Thread *t;
  cell_t  c;
  real bubbleDiam = 0.02;
  real liqLength = 0.01;
  real ifLengthScaleG,ifLengthScaleL,ifLengthScale;
  real vfGTransMin = 0.5,vfGTransMax = 0.7;
  real deltaVf,vfFactorG,vfFactorL;
  real vslip;
  real muStarG,muMixG,ReMixG,CdSphereG,EoG,g=9.81;
  real CdEllipseInf,fRd,eRd,CdEllipse,CdCap,CdG;
  real ReL,CdSphereL,CdCrit,CdL,Cd;
  real Kgl;
  real rho_l=6980.,rho_g=1.;
  real mu_l=0.0062,mu_g=1.7894e-5;
  real FL_drag;

  c=P_CELL(p);t=P_CELL_THREAD(p);

  if (C_UDMI(c,t,alpha_b)<1e-10)
    C_UDMI(c,t,alpha_b)=pow(bubbleDiam,3)/6.*M_PI/C_VOLUME(c,t);
  else if (C_UDMI(c,t,alpha_b)>0.9)
    C_UDMI(c,t,alpha_b)=0.9;

  deltaVf = vfGTransMax - vfGTransMin;
  vfFactorG = MIN(1., MAX(0., (vfGTransMax-C_UDMI(c,t,alpha_b))/deltaVf));
  vfFactorL = 1. - vfFactorG;

  ifLengthScaleG = 4.*(1.-C_UDMI(c,t,alpha_b))*bubbleDiam/(3.*rho_l) *
                   ((1.-C_UDMI(c,t,alpha_b))*rho_l + C_UDMI(c,t,alpha_b)*rho_g);
  ifLengthScaleL = 4.*C_UDMI(c,t,alpha_b)*liqLength/(3.*rho_g) *
                   (C_UDMI(c,t,alpha_b)*rho_g + (1.-C_UDMI(c,t,alpha_b))*rho_l);
  ifLengthScale = vfFactorG*ifLengthScaleG + vfFactorL*ifLengthScaleL;

  vslip = sqrt(pow((C_U(c,t)-p->state.V[0]),2)+
               pow((C_V(c,t)-p->state.V[1]),2)+
               pow((C_W(c,t)-p->state.V[2]),2));


/* Ishii-Zuber */
/***************/

  muStarG = (mu_g+0.4*mu_l)/(mu_g+mu_l);
  muMixG = mu_l*pow((1.-MIN(0.99,MAX(C_UDMI(c,t,alpha_b),0.01))),(-2.5*muStarG));

  ReMixG = rho_l*MAX(vslip,1e-3)*bubbleDiam/muMixG;

  CdSphereG = 24./ReMixG*(1+0.15*pow(ReMixG,0.687));
  EoG = g*(rho_l-rho_g)*pow(bubbleDiam,2)/0.05;     /* [N m^-1] */
  CdEllipseInf = 0.67*sqrt(EoG);
  fRd = mu_l/muMixG*sqrt(1-MIN(0.99,MAX(C_UDMI(c,t,alpha_b),0.01)));
  eRd = (1.+17.67*pow(fRd,(6./7.)))/(18.67*fRd);
  CdEllipse = eRd*CdEllipseInf;
  CdCap = 2.67*pow((1.-MIN(0.99,MAX(C_UDMI(c,t,alpha_b),0.01))),2.);

  if(CdSphereG>=CdEllipse) CdG = CdSphereG;
  else CdG = MIN(CdEllipse,CdCap);


/* Schiller-Naumann */
/********************/

   ReL = rho_g*MAX(vslip,1e-3)*liqLength / mu_g;
   CdSphereL = 24./ReL*(1+0.15*pow(ReL,0.687));
   CdCrit = 0.44;
   CdL = MAX(CdSphereL,CdCrit);

   Cd = vfFactorG*CdG + vfFactorL*CdL;

   Kgl=Cd*
       (rho_g*C_UDMI(c,t,alpha_b)+rho_l*(1.-C_UDMI(c,t,alpha_b)))*
       C_UDMI(c,t,alpha_b)*(1.-C_UDMI(c,t,alpha_b))/ifLengthScale*
       vslip;


   FL_drag = bubbleDiam*bubbleDiam/mu_l*Kgl;

   return FL_drag;

}

