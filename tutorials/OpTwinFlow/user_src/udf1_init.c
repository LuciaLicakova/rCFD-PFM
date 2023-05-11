#include "udfs.h"

/* ------------------------------------------------------------------------ */

DEFINE_INIT(init_VOF,d)
{
  cell_t c;
  Thread *t, *t_metal, *t_gas;
  real x[ND_ND];
  real zLow = Z_MIN;
  real zUp  = Z_MIN + DEL_Z;
  real mM  = 0.0, mMall = 0.0;
  real vofStep = 0.1, vofPart = vofStep;
  
  thread_loop_c(t,d)
  {
    Message0("\nInitialise %gkg of metal. \n", MASS_METAL);
    
    t_metal = THREAD_SUB_THREAD(t,0);
    t_gas   = THREAD_SUB_THREAD(t,1);
                                                           /* set vof metal */
    while ((mMall + mM) < MASS_METAL && zLow < Z_MAX)
    {
      mMall += mM;
      host_to_node_real_1(mMall);
      mM = 0.0;
      
      begin_c_loop_int(c,t)
      {
        C_CENTROID(x,c,t);
        
        if(x[2] > zLow && x[2] <= zUp)
        {
          C_VOF(c,t_metal) = 1.;
          C_VOF(c,t_gas) = 0.;
          
          mM += C_VOLUME(c,t_metal) * C_R(c,t_metal);
        }
      }
      end_c_loop_int(c,t)
      
      #if RP_NODE
        mM = PRF_GRSUM1(mM);
      #endif
      node_to_host_real_1(mM);
      
      if ((mMall + mM) > MASS_METAL)
      {
        mM = 0.0;
        
        while (mMall < MASS_METAL && vofPart <= 1.0)
        {
          begin_c_loop_int(c,t)
          {
            C_CENTROID(x,c,t);
            
            if(x[2] > zLow && x[2] <= zUp)
            {
              C_VOF(c,t_metal) = vofPart;
              C_VOF(c,t_gas) = 1.0 - vofPart;
              
              mM += C_VOLUME(c,t_metal) * C_R(c,t_metal) * vofPart;
            }
          }
          end_c_loop_int(c,t)
          
          #if RP_NODE
            mM = PRF_GRSUM1(mM);
          #endif
          node_to_host_real_1(mM);
          if ((mMall + mM) > MASS_METAL) mMall += mM;
          host_to_node_real_1(mMall);
          mM = 0.0;
          
          vofPart += vofStep;
        }
      }
      
      zLow = zUp;
      zUp += DEL_Z;
    }
    
    if (zLow > Z_MAX) Message0("\n Too much metal! \n");
    
                                                             /* set vof gas*/
    while (zLow < Z_MAX)
    {
      begin_c_loop_int(c,t)
      {
        C_CENTROID(x,c,t);
        
        if(x[2] > zLow && x[2] <= zUp)
        {
          C_VOF(c,t_metal) = 0.;
          C_VOF(c,t_gas) = 1.;
        }
      }
      end_c_loop_int(c,t)
      
      zLow = zUp;
      zUp += DEL_Z;
    }
  }
}

/* ------------------------------------------------------------------------ */

