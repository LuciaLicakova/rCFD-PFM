#include "slopping.h"

/* drag law acording to Singh (CORUS), mail 19.10.2009 */

DEFINE_DPM_DRAG(drag_singh_dp,Re,p)
{
  Thread *t;
  cell_t  c;
  real bubbleDiam = 0.01;
  real liqLength = 0.01;
  real ifLengthScaleG,ifLengthScaleL,ifLengthScale;
  real vfGTransMin = 0.5,vfGTransMax = 0.7;
  real deltaVf,vfFactorG,vfFactorL;
  real vslip;
  real muStarG,muMixG,ReMixG,CdSphereG,EoG,g=9.81;
  real CdEllipseInf,fRd,eRd,CdEllipse,CdCap,CdG;
  real ReL,CdSphereL,CdCrit,CdL,Cd;
  real Kgl;
  real rho_l=7800.,rho_g=1.;
  real mu_l=3.3e-3,mu_g=1e-5;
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
  EoG = g*(rho_l-rho_g)*pow(bubbleDiam,2)/0.05; 	/* [N m^-1] */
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
   
   p->user[p_my_drag]=FL_drag;
  
   return FL_drag;

}
