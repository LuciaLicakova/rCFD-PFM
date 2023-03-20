#include "slopping.h"

#define PART_V_MAX  200.


/*************************************************************************************/
DEFINE_DPM_SCALAR_UPDATE(bubble_update,c,t,initialize,p)
/*************************************************************************************/
{
  double  mp,alpha_n,d_alpha,k,vp[3];
  Thread *tg;

  if(NNULLP(THREAD_SUB_THREAD(t,2)))    tg=THREAD_SUB_THREAD(t,2);
  else                                  tg=THREAD_SUB_THREAD(t,1);

  /* post Proc. */
  /**************/

    alpha_n = C_UDMI(c,t,alpha_b_new);

    mp=P_FLOW_RATE(p) * P_DT(p);
    d_alpha = mp/p->state.rho/C_VOLUME(c,t);

    C_UDMI(c,t,alpha_b_new) += d_alpha;             /* dpm volume fraction (.) */


  /* particle velocity limiter */
  /*****************************/

    NV_D(vp,=,p->state.V[0],p->state.V[1],p->state.V[2]);
    if(NV_MAG(vp)>PART_V_MAX){
      k=PART_V_MAX/NV_MAG(vp);  /* 0..1 */
      p->state.V[0]=p->state.V[0]*k;p->state.V[1]=p->state.V[1]*k;p->state.V[2]=p->state.V[2]*k;}


  /* kill bubbles */
  /****************/
  if(C_VOF(c,tg)>0.5) p->stream_index=-1;

#if 0
  /* variable flowrate */
  /*********************/
  if (p->user[p_init]>= 0.){
    p->user[p_init]=-1.;
    p->flow_rate=fabs(sin(CURRENT_TIME/1.5*M_PI)*P_FLOW_RATE(p));
    p->user[p_flowrate]=P_FLOW_RATE(p);}
#endif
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
      C_UDMI(c,t,alpha_b_new)=0;
  }end_c_loop_int(c,t)}

  Message0("\nbubble UDMI initialized \n");
}
