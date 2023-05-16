#include "udfs.h"
#include "udfsDPM.h"

/* ------------------------------------------------------------------------ */

DEFINE_DPM_SCALAR_UPDATE(particle_scalar_update,c,t,initialize,tp)
{
  Thread *t_gas = THREAD_SUB_THREAD(t,1);
  
  if (initialize)
  {
    TP_USER_REAL(tp,part_volume)  = 1./6. * M_PI * 
                                      TP_DIAM(tp) * TP_DIAM(tp) * TP_DIAM(tp);
    TP_USER_REAL(tp,part_surface) = M_PI * TP_DIAM(tp) * TP_DIAM(tp);
    
                     /* the option "Track With Fluid Flow Time Step" in DPM */
                                    /* must be ON in order for this to work */
    /*TP_USER_REAL(tp,part_num_in_parcel) = TP_FLOW_RATE(tp) * 
                                               CURRENT_TIMESTEP / TP_MASS(tp);*/
    /*TP_USER_REAL(tp,part_num_in_parcel) = TP_INIT_MASS(tp) / 
                            (TP_INIT_RHO(tp) * TP_USER_REAL(tp, part_volume));*/
    TP_USER_REAL(tp,part_num_in_parcel) = tp->number_in_parcel;
    /*TP_USER_REAL(tp,part_c) = SPEC_BUBBLE_START;*/
  }
  else
  {
    real uRel[3];
    
    uRel[0] = C_U(c,t) - TP_VEL(tp)[0];
    uRel[1] = C_V(c,t) - TP_VEL(tp)[1];
    uRel[2] = C_W(c,t) - TP_VEL(tp)[2];
      
      TP_USER_REAL(tp,part_Re) = RHO_METAL * TP_DIAM(tp) * NV_MAG(uRel) 
                                                                     / MU_METAL;
    
    TP_USER_REAL(tp,part_Eo) = GRAVITY * (RHO_METAL - RHO_PART) 
                                           * pow(TP_DIAM(tp),2.0) / SURF_TENS;
    
    /*if ((C_VOF(c,t_gas) > 0.1) || (TP_POS(tp)[2] > 0.0))*/
    if (C_VOF(c,t_gas) > 0.1)
    {
      MARK_TP(tp,P_FL_REMOVED);
    }
  }
}

/* ------------------------------------------------------------------------ */

DEFINE_EXECUTE_AT_END(setDPMvalues)
{
  Domain *d = Get_Domain(1);
  /*Thread *t, *t_metal;*/
  Thread *t;
  cell_t c;
  
  Injection *Ilist = Get_dpm_injections();
  Injection *I;
  Particle *tp;
  
  /*real cMetal, cBubble;*/
  /*real dm, dmPart, dV;*/
  /*real bubReactProc = 0.0;*/
  
  struct pMapping *aNode;
  
  int adressNew = 0;
  int i;
  /*real dp, np, Vp, Sp, Vc;*/
  real np, Vp, Vc;
  
  /*real k0 = 1. / */                                     /* m/s, reaction rate */
    /*((real)RHO_METAL / ((real)kb * (real)RHO_PART * (real)L) + 1. / (real)km);*/
  
  thread_loop_c(t,d)        /* first, delete values from previous time step */
  {
    begin_c_loop_int(c,t)
    {
      C_UDMI(c,t,alpha_p)   = 0.0;
      /*C_UDMI(c,t,surface_p) = 0.0;*/
      /*C_UDMI(c,t,react)     = 0.0;*/
    }
    end_c_loop_int(c,t)
  }
  
  if (CURRENT_TIME > T_STEADY)                        /* consider reactions */
  {
    loop(I,Ilist)               /* set sources for each particle and sum up */
    {
      loop(tp,I->p)
      {
        aNode = create_pMapping_Node();
        adressNew = (long)aNode;
        TP_USER_REAL(tp,p_map) = adressNew;
        
        aNode->pos[0] = TP_POS(tp)[0];
        aNode->pos[1] = TP_POS(tp)[1];
        aNode->pos[2] = TP_POS(tp)[2];
        aNode->totalMapVal = 0.0;
        aNode->cCounter = 0;
        aNode->pReachInterface = 0;
        
        c = TP_CELL(tp);
        t = TP_CELL_THREAD(tp);
        /*t_metal = THREAD_SUB_THREAD(t,0);*/
        
        getMappingParameters(tp,c,t);
        takeCell(aNode,c,t);
        
        /*dp = TP_DIAM(tp);*/
        np = TP_USER_REAL(tp,part_num_in_parcel);
        Vp = TP_USER_REAL(tp,part_volume);
        /*cBubble = TP_USER_REAL(tp,part_c);*/
        /*dmPart = 0.0;*/
        
        struct pCells * iterCell = aNode->cFirst;
        for (i = 0; i < aNode->cCounter; ++i)
        {
          if (NNULLP(iterCell))
          {
            c = iterCell->c;
            t = iterCell->t;
            Vc = C_VOLUME(c,t);
            C_UDMI(c,t,alpha_p) += 
                       (Vp * np * iterCell->mapVal / aNode->totalMapVal) / Vc;
            /*Sp = TP_USER_REAL(tp,part_surface) 
                                      * iterCell->mapVal / aNode->totalMapVal;*/
            /*C_UDMI(c,t,surface_p) += Sp;*/
            /*cMetal = C_YI(c,t_metal,PHASE_SPEC);*/
            /*dm = Sp * RHO_METAL * k0  * (cMetal - cBubble / L) 
                                                           * CURRENT_TIMESTEP;*/
            /*dmPart += dm;*/
            /*C_UDMI(c,t,react) += dm * np / CURRENT_TIMESTEP / Vc;*//*(kg/m^3 s)*/
            iterCell = iterCell->next;
          }
        }
        
        /*dV = dmPart / RHO_PART;*/
        /*TP_USER_REAL(tp,part_c) = (cBubble * Vp + dV) / (Vp + dV);*/
        /*Vp += dV;*/
        /*TP_USER_REAL(tp,part_volume) = Vp;*/
        /*dp = pow((Vp * 6. / M_PI),1./3.);
        TP_DIAM(tp) = dp;
        TP_USER_REAL(tp,part_surface) = M_PI * dp * dp;
        TP_MASS(tp) = Vp * RHO_PART;
        TP_FLOW_RATE(tp) = np * TP_MASS(tp) / CURRENT_TIMESTEP;
        
        bubReactProc += dmPart * np;*/
      }
    }
    
    loop(I,Ilist)
    {
      loop(tp,I->p)
      {
        aNode = (pMapping*)(long)TP_USER_REAL(tp,p_map);
        delete_pMapping_Node(aNode);
      }
    }
  }
  /*
  #if RP_NODE
    bubReactProc = PRF_GRSUM1(bubReactProc);
  #endif
  node_to_host_real_1(bubReactProc);
  */
  /*Message0("\n Mass for bubbles: %g\n",bubReactProc);*/
  /*
  bubReactMass += bubReactProc;
  node_to_host_real_1(bubReactMass);
  */
  /*Message0("\n Cummulative mass for bubbles: %g\n",bubReactMass);*/
}

/* ------------------------------------------------------------------------ */

DEFINE_EXECUTE_AT_END(DPM_4way_coupling)
{
  Domain *d = Get_Domain(1);
    cell_t c, cNext;
    Thread *t, *tNext, *tf;
    face_t f;
    
    real alphaP = 0.0;
    real denom = 0.0;
    int n, i;
    real x0[3], x1[3], n01[3];
    real nMag;
    real A[ND_ND];
    real Amag;
    real wTerm;
    real sumTerm[ND_ND];
    
    thread_loop_c(t,d)                                          /* calc. tauS */
    {
        begin_c_loop_int(c,t)
        {
          alphaP = C_UDMI(c,t,alpha_p);
          denom = MAX((ALPHACP-alphaP),1.0e-06);
          C_UDMI(c,t,tauS) = PS * pow(alphaP,BETA) / denom;
        }
        end_c_loop_int(c,t)
    }
    
    thread_loop_c(t,d)                      /* calc. Nabla tauS - Green-Gauss */
    {
        begin_c_loop_int(c,t)
        {
          C_CENTROID(x0,c,t);
          for (i=0; i<ND_ND; i++) sumTerm[i] = 0.0;
          
          c_face_loop(c,t,n)
          {
            f  = C_FACE(c,t,n);
            tf = C_FACE_THREAD(c,t,n);
            
            if (NNULLP(THREAD_T1(tf)))                  /* if not boundary face */
            {
              F_AREA(A,f,tf);
              Amag = NV_MAG(A);
              
              if (F_C0(f,tf) == c)
              {
                tNext = THREAD_T1(tf);
                cNext = F_C1(f,tf);
              }
              else
              {
                tNext = THREAD_T0(tf);
                cNext = F_C0(f,tf);
              }
              
              C_CENTROID(x1,cNext,tNext);
              NV_VV(n01, =, x1, -, x0);
              nMag = NV_MAG(n01);
              for (i=0; i<ND_ND; i++) n01[i] /= nMag;
              
              wTerm = 0.5 * (C_UDMI(c,t,tauS) + C_UDMI(cNext,tNext,tauS)) * Amag;
              for (i=0; i<ND_ND; i++) sumTerm[i] += wTerm * n01[i];
            }
          }
          
          C_UDMI(c,t,dtauSdx) = sumTerm[0] / C_VOLUME(c,t);
          C_UDMI(c,t,dtauSdy) = sumTerm[1] / C_VOLUME(c,t);
          C_UDMI(c,t,dtauSdz) = sumTerm[2] / C_VOLUME(c,t);
        }
        end_c_loop_int(c,t)
    }
}

/* ------------------------------------------------------------------------ */

DEFINE_DPM_DRAG(drag_singh_dp,Re,tp)
{
  real Rep = TP_USER_REAL(tp,part_Re);
  if (Rep < 0.001) Rep = 0.001;
  real Eo  = TP_USER_REAL(tp,part_Eo);
  
  /* ---- Schiller-Naumann ---- */
  
  real CDsphere;
  if (Rep <= 1000.0) CDsphere = 24. / Rep * (1. + 0.15 * pow(Rep,0.687));
  else CDsphere = 0.44;
  
  /* ---- Ishii-Zuber ---- see Fluent theory guide p. 445 */
                           /* viscous regime already calculated -> CDsphere */
  real CDdist = 0.667 * pow(Eo,0.5);                    /* distorted regime */
  real CDcap  = 2.667;                              /* spherical cap regime */
  
  real CDishii = MAX(CDsphere, MIN(CDdist, CDcap));
  
  /* --------------------------- */
  
  Thread *t = TP_CELL_THREAD(tp);
  cell_t c  = TP_CELL(tp);
  
  real beta = MIN(1.0, MAX(0.0, (0.7 - C_UDMI(c,t,alpha_p)) / 0.5));
  
  real CD = beta * CDishii + (1. - beta) * CDsphere;
  
  return (0.75 * CD * Rep);
}

/* ------------------------------------------------------------------------ */

DEFINE_DPM_BODY_FORCE(DPM_body_force,tp,i)
{
    cell_t c = TP_CELL(tp);
    Thread *t = TP_CELL_THREAD(tp);
  
  /* ------------------------- collisional force */
  
  real colforce[3];
  
  if (C_UDMI(c,t,alpha_p) == 0.0)
  {
    colforce[0] = 0.0;
    colforce[1] = 0.0;
    colforce[2] = 0.0;
  }
  else
  {
    real partConc = C_UDMI(c,t,alpha_p) * RHO_PART;
    
    colforce[0] = -1.0 / partConc * C_UDMI(c,t,dtauSdx);
    colforce[1] = -1.0 / partConc * C_UDMI(c,t,dtauSdy);
    colforce[2] = -1.0 / partConc * C_UDMI(c,t,dtauSdz);
  }
  
  colforce[0] *= PART_F_FACT;
  colforce[1] *= PART_F_FACT;
  colforce[2] *= PART_F_FACT;
  
  /* --------------------- lift force - Tomiyama */
  
  real Eo = TP_USER_REAL(tp,part_Eo);
  real dh = TP_DIAM(tp) * pow((1. + 0.163 * pow(Eo,0.757)),1./3.);
  real Eod = GRAVITY * (RHO_METAL - RHO_PART) * pow(dh,2.0) / SURF_TENS;
  real fEod = 0.00105 * pow(Eod,3.) - 0.0159 * pow(Eod,2.) - 0.0204 * Eod
                                                                      + 0.474;
  real CLTomiyama;
  if (Eod < 4.0)
  {
    CLTomiyama = MIN(0.288 * tanh(0.121*TP_USER_REAL(tp,part_Re)),fEod);
  }
  else if (Eod <= 10)
  {
    CLTomiyama = fEod;
  }
  else
  {
    CLTomiyama = -0.27;
  }
  
  real uRel[3];
    uRel[0] = C_U(c,t) - TP_VEL(tp)[0];
    uRel[1] = C_V(c,t) - TP_VEL(tp)[1];
    uRel[2] = C_W(c,t) - TP_VEL(tp)[2];
    
    real nablaCrossUf[3];
  nablaCrossUf[0] = C_DWDY(c,t) - C_DVDZ(c,t);
  nablaCrossUf[1] = C_DUDZ(c,t) - C_DWDX(c,t);
  nablaCrossUf[2] = C_DVDX(c,t) - C_DUDY(c,t);
  
  real aHelp[3];
  NV_CROSS(aHelp,uRel,nablaCrossUf);
  
  real flTomiyama[3];                                              /* m/s^2 */
  flTomiyama[0] = -CLTomiyama * RHO_METAL / RHO_PART * aHelp[0];
  flTomiyama[1] = -CLTomiyama * RHO_METAL / RHO_PART * aHelp[1];
  flTomiyama[2] = -CLTomiyama * RHO_METAL / RHO_PART * aHelp[2];
  
  /* ------------------------------------------- */
  
  double bodyforce;
  if (i==0)      bodyforce = colforce[0] + flTomiyama[0];
  else if (i==1) bodyforce = colforce[1] + flTomiyama[1];
  else if (i==2) bodyforce = colforce[2] + flTomiyama[2];
  else bodyforce = 0.0;
  
  return bodyforce;
}

/* ------------------------------------------------------------------------ */

