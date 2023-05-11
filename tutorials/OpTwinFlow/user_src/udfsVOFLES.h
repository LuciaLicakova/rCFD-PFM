/* ------------------------------------------------------------------------ */
                                                  /* function names (intro) */

void transposeTensor(real x[3][3], real xT[3][3]);
void squareTensor(real x[3][3], real xS[3][3]);
void sumTensor(real a[3][3], real b[3][3], real c[3][3]);
real doubleDot(real a[3][3], real b[3][3]);
void nablaScalar(int udmiPlace, real res[3], cell_t c, Thread *t);

/* ------------------------------------------------------------------------ */

void transposeTensor(real x[3][3], real xT[3][3])
{
  int i,j;
  
  for (i = 0; i < 3; ++i)
  {
    for (j = 0; j < 3; ++j)
    {
      xT[i][j] = x[j][i];
    }
  }
}

/* ------------------------------------------------------------------------ */

void squareTensor(real x[3][3], real xS[3][3])
{
  int i,j,k;
  
  for (i = 0; i < 3; ++i)
  {
    for (j = 0; j < 3; ++j)
    {
      xS[i][j] = 0.0;
    }
  }
  
  for (i = 0; i < 3; ++i)
  {
    for (j = 0; j < 3; ++j)
    {
      for (k = 0; k < 3; ++k)
      {
        xS[i][j] += x[i][k] * x[k][j];
      }
    }
  }
}

/* ------------------------------------------------------------------------ */

void sumTensor(real a[3][3], real b[3][3], real c[3][3])
{
  int i,j;
  
  for (i = 0; i < 3; ++i)
  {
    for (j = 0; j < 3; ++j)
    {
      c[i][j] = a[i][j] + b[i][j];
    }
  }
}

/* ------------------------------------------------------------------------ */

real doubleDot(real a[3][3], real b[3][3])
{
  int i,j;
  
  real c = 0.0;
  
  for (i = 0; i < 3; ++i)
  {
    for (j = 0; j < 3; ++j)
    {
      c += a[i][j] * b[i][j];
    }
  }
  
  return c;
}

/* ------------------------------------------------------------------------ */

void nablaScalar(int udmiPlace, real res[3], cell_t c, Thread *t)
{
  cell_t cNext;
  Thread *tNext, *tf;
  face_t f;
  
  int n, i;
  real x0[3], x1[3], n01[3];
  real nMag;
  real sumTerm[3];
  real A[3];
  real Amag;
  real wTerm;
  
  C_CENTROID(x0,c,t);
  for (i=0; i<3; i++) sumTerm[i] = 0.0;
  
  c_face_loop(c,t,n)
  {
    f  = C_FACE(c,t,n);
    tf = C_FACE_THREAD(c,t,n);
    
    F_AREA(A,f,tf);
    Amag = NV_MAG(A);
    
    if (NNULLP(THREAD_T1(tf)))                      /* if not boundary face */
    {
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
      for (i=0; i<3; i++) n01[i] /= nMag;
      
      wTerm = 0.5 * (C_UDMI(c,t,udmiPlace) + C_UDMI(cNext,tNext,udmiPlace)) * Amag;
      if (fabs(wTerm) < SMALL_NR) wTerm = 0.0;
      for (i=0; i<3; i++) sumTerm[i] += wTerm * n01[i];
    }
    else                                                   /* boundary face */
    {
      F_CENTROID(x1,f,tf);
      NV_VV(n01, =, x1, -, x0);
      nMag = NV_MAG(n01);
      for (i=0; i<3; i++) n01[i] /= nMag;
      
      wTerm = C_UDMI(c,t,udmiPlace) * Amag;
      if (fabs(wTerm) < SMALL_NR) wTerm = 0.0;
      for (i=0; i<3; i++) sumTerm[i] += wTerm * n01[i];
    }
  }
  
  res[0] = sumTerm[0] / C_VOLUME(c,t);
  res[1] = sumTerm[1] / C_VOLUME(c,t);
  res[2] = sumTerm[2] / C_VOLUME(c,t);
}

/* ------------------------------------------------------------------------ */

