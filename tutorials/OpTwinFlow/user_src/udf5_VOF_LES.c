#include "udfs.h"
#include "udfsVOFLES.h"

/* ------------------------------------------------------------------------ */

DEFINE_EXECUTE_AT_END(VOF_LES_values)
{
  Domain *d = Get_Domain(1);
	cell_t c;
	Thread *t, *tw;
	
	real resVec[3];
	
	real nablaAlpha[3], absNablaAlpha, nVec[3];
	
	int i,j;
	real g[3][3], gT[3][3], gS[3][3], gTS[3][3], s[3][3], Sijd[3][3], Sij[3][3];
  real gkk2, Ls, SijDD, SijdDD;
  real kappa = 0.41;
  real Cw = 0.325;
  real waleTerm, mTerm, bracketTerm;
  
  real StauUUx, StauUUy, StauUUz;
  
  real Ssigma;
	
	thread_loop_c(t,d)                              /* set alpha - C_VOF(c,t) */
	{
		begin_c_loop_int(c,t)
		{
		  tw = THREAD_SUB_THREAD(t,0);
		  C_UDMI(c,t,alpha) = C_VOF(c,tw);
		}
		end_c_loop_int(c,t)
	}
	
	thread_loop_c(t,d)                     /* calc. Nabla alpha - Green-Gauss */
	{
		begin_c_loop_int(c,t)
		{
		  nablaScalar(alpha,resVec,c,t);
		  
		  C_UDMI(c,t,dAlphadx) = resVec[0];
		  C_UDMI(c,t,dAlphady) = resVec[1];
		  C_UDMI(c,t,dAlphadz) = resVec[2];
		}
		end_c_loop_int(c,t)
	}
	
	thread_loop_c(t,d)                           /* interface normal vector n */
	{
		begin_c_loop_int(c,t)
		{
      nablaAlpha[0] = C_UDMI(c,t,dAlphadx);
      nablaAlpha[1] = C_UDMI(c,t,dAlphady);
      nablaAlpha[2] = C_UDMI(c,t,dAlphadz);
      
      absNablaAlpha = NV_MAG(nablaAlpha);
      C_UDMI(c,t,deltaS) = absNablaAlpha;
      
      if (absNablaAlpha > SMALL_NR)
      {
        nVec[0] = nablaAlpha[0] / absNablaAlpha;
        nVec[1] = nablaAlpha[1] / absNablaAlpha;
        nVec[2] = nablaAlpha[2] / absNablaAlpha;
      }
      else
      {
        nVec[0] = 0.0;
        nVec[1] = 0.0;
        nVec[2] = 0.0;
      }
      
      C_UDMI(c,t,nx) = nVec[0];
      C_UDMI(c,t,ny) = nVec[1];
      C_UDMI(c,t,nz) = nVec[2];
		}
		end_c_loop_int(c,t)
  }
	
	thread_loop_c(t,d)                 /* LES-WALE model, theory guide p. 116 */
	{
		begin_c_loop_int(c,t)
		{                                                               /* g_ij */
		  g[0][0] = C_DUDX(c,t); g[0][1] = C_DVDX(c,t); g[0][2] = C_DWDX(c,t);
		  g[1][0] = C_DUDY(c,t); g[1][1] = C_DVDY(c,t); g[1][2] = C_DWDY(c,t);
		  g[2][0] = C_DUDZ(c,t); g[2][1] = C_DVDZ(c,t); g[2][2] = C_DWDZ(c,t);
		  
		  transposeTensor(g,gT);                                        /* g_ji */
		  squareTensor(g,gS);                                            /* g^2 */
		  squareTensor(gT,gTS);                                         /* gT^2 */
      sumTensor(gS,gTS,s);                          /* theory guide (4.292) */
      gkk2 = gS[0][0] + gS[1][1] + gS[2][2];
      
      for (i = 0; i < 3; ++i)
      {
        for (j = 0; j < 3; ++j)
        {
          Sijd[i][j] = 0.5 * s[i][j];
          
          if (i == j) Sijd[i][j] -= 0.333 * gkk2;
        }
      }
                                                    /* theory guide (4.291) */
      Ls = MIN(kappa * C_WALL_DIST(c,t), Cw * pow(C_VOLUME(c,t),1./3.));
      
                                                    /* theory guide (4.274) */
                            /* rate-of-strain tensor for the resolved scale */
      Sij[0][0] = C_DUDX(c,t);
      Sij[1][1] = C_DVDY(c,t);
      Sij[2][2] = C_DWDZ(c,t);
      Sij[0][1] = 0.5 * (C_DUDY(c,t) + C_DVDX(c,t));
      Sij[1][0] = Sij[0][1];
      Sij[0][2] = 0.5 * (C_DUDZ(c,t) + C_DWDX(c,t));
      Sij[2][0] = Sij[0][2];
      Sij[1][2] = 0.5 * (C_DVDZ(c,t) + C_DWDY(c,t));
      Sij[2][1] = Sij[1][2];
      
      SijDD = doubleDot(Sij,Sij);
      SijdDD = doubleDot(Sijd,Sijd);
                                                    /* theory guide (4.290) */
      waleTerm = pow(SijdDD,3./2.)/(pow(SijDD,5./2.)+pow(SijdDD,5./4.));
      waleTerm = pow(waleTerm,2.0);
      
      C_UDMI(c,t,kappaN) = 0.0;                              /* kappa Mahdi */
      nablaScalar(nx, resVec, c, t);
		  C_UDMI(c,t,kappaN) -= resVec[0];
		  nablaScalar(ny, resVec, c, t);
		  C_UDMI(c,t,kappaN) -= resVec[1];
		  nablaScalar(nz, resVec, c, t);
		  C_UDMI(c,t,kappaN) -= resVec[2];
		                                  /* nabla^2 = laplacian alpha - scalar */
		  C_UDMI(c,t,laplacianAlpha) = 0.0;
		  nablaScalar(dAlphadx,resVec,c,t);
		  C_UDMI(c,t,laplacianAlpha) += resVec[0];
		  nablaScalar(dAlphady,resVec,c,t);
		  C_UDMI(c,t,laplacianAlpha) += resVec[1];
		  nablaScalar(dAlphadz,resVec,c,t);
		  C_UDMI(c,t,laplacianAlpha) += resVec[2];
		  
		  mTerm = pow(C_sigma,2.0) * SURF_TENS / C_R(c,t) * C_UDMI(c,t,kappaN) *
		                                               C_UDMI(c,t,laplacianAlpha);
		  
		  bracketTerm = waleTerm - mTerm;
		  if (bracketTerm < 0.0) bracketTerm = 0.0;
		  bracketTerm = pow(bracketTerm,0.5);
      
      C_UDMI(c,t,mut) = C_R(c,t) * Ls * Ls * bracketTerm;
    }
		end_c_loop_int(c,t)
	}
  
  thread_loop_c(t,d)                                              /* tau_uu */
	{
		begin_c_loop_int(c,t)
		{
      C_UDMI(c,t,tauUU00) = 2.0 * C_UDMI(c,t,mut) * Sij[0][0];
      C_UDMI(c,t,tauUU01) = 2.0 * C_UDMI(c,t,mut) * Sij[0][1];
      C_UDMI(c,t,tauUU02) = 2.0 * C_UDMI(c,t,mut) * Sij[0][2];
      C_UDMI(c,t,tauUU11) = 2.0 * C_UDMI(c,t,mut) * Sij[1][1];
      C_UDMI(c,t,tauUU12) = 2.0 * C_UDMI(c,t,mut) * Sij[1][2];
      C_UDMI(c,t,tauUU22) = 2.0 * C_UDMI(c,t,mut) * Sij[2][2];
    }
		end_c_loop_int(c,t)
	}
  
  thread_loop_c(t,d)                          /* Source - tau_uu (momentum) */
	{
		begin_c_loop_int(c,t)
		{
      StauUUx = 0.0;
      StauUUy = 0.0;
      StauUUz = 0.0;
      
      nablaScalar(tauUU00, resVec, c, t);
      StauUUx -= resVec[0];
      nablaScalar(tauUU01, resVec, c, t);
      StauUUx -= resVec[1];
      StauUUy -= resVec[0];
      nablaScalar(tauUU02, resVec, c, t);
      StauUUx -= resVec[2];
      StauUUz -= resVec[0];
      nablaScalar(tauUU11, resVec, c, t);
      StauUUy -= resVec[1];
      nablaScalar(tauUU12, resVec, c, t);
      StauUUy -= resVec[2];
      StauUUz -= resVec[1];
      nablaScalar(tauUU22, resVec, c, t);
      StauUUz -= resVec[3];
            
      C_UDMI(c,t,Smomx) = StauUUx;
      C_UDMI(c,t,Smomy) = StauUUy;
      C_UDMI(c,t,Smomz) = StauUUz;
    }
		end_c_loop_int(c,t)
	}
	
	thread_loop_c(t,d)                         /* Source - S_sigma (momentum) */
	{
		begin_c_loop_int(c,t)
		{
		  Ssigma = C_UDMI(c,t,mut) / C_MU_L(c,t);
		  Ssigma = pow(Ssigma,0.5);
		  Ssigma += 1.0;
		  Ssigma *= SURF_TENS * C_UDMI(c,t,kappaN) * C_UDMI(c,t,deltaS);
		  
      C_UDMI(c,t,Smomx) += Ssigma * C_UDMI(c,t,nx);
      C_UDMI(c,t,Smomy) += Ssigma * C_UDMI(c,t,ny);
      C_UDMI(c,t,Smomz) += Ssigma * C_UDMI(c,t,nz);
    }
		end_c_loop_int(c,t)
	}
	
	                                               /* Source - S_alpha (mass) */
	           /* changes total mass considerably - I wouldn't recommend it...*/
	/*thread_loop_c(t,d)
	{
		begin_c_loop_int(c,t)
		{
		  C_UDMI(c,t,Smass) = -(RHO_WATER - RHO_AIR) / C_R(c,t) * 
		                             C_UDMI(c,t,mut) * C_UDMI(c,t,laplacianAlpha);
    }
		end_c_loop_int(c,t)
	}*/
}

/* ------------------------------------------------------------------------ */

DEFINE_TURBULENT_VISCOSITY(muSGS,c,t)
{
  real result = 0.0;
  if (N_TIME > TIMESTEP_SOURCE_START) result = C_UDMI(c,t,mut);
  return result;
}

/* ------------------------------------------------------------------------ */

DEFINE_SOURCE(xmom_source,c,t,dS,eqn)
{
  real source = 0.0;
  if (N_TIME > TIMESTEP_SOURCE_START) source = C_UDMI(c,t,Smomx);
  return source;
}

/* ------------------------------------------------------------------------ */

DEFINE_SOURCE(ymom_source,c,t,dS,eqn)
{
  real source = 0.0;
  if (N_TIME > TIMESTEP_SOURCE_START) source = C_UDMI(c,t,Smomy);
  return source;
}

/* ------------------------------------------------------------------------ */

DEFINE_SOURCE(zmom_source,c,t,dS,eqn)
{
  real source = 0.0;
  if (N_TIME > TIMESTEP_SOURCE_START) source = C_UDMI(c,t,Smomz);
  return source;
}

/* ------------------------------------------------------------------------ */

DEFINE_SOURCE(massW_source,c,tw,dS,eqn)
{
  real source = 0.0;
  if (N_TIME > 10) source = C_UDMI(c,tw,Smass);
  return source;
}

/* ------------------------------------------------------------------------ */

