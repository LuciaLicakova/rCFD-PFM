typedef struct pCells
{
  cell_t c;
  Thread *t;
  real mapVal;
  struct pCells * next;
}
pCells;

/* ------------------------------------------------------------------------ */

typedef struct pMapping
{
  real pSigma;
  real pr;
  real pos[3];
  real totalMapVal;
  int  cCounter;
  int  pReachInterface;
  struct pCells * cFirst;
  struct pCells * cLast;
}
pMapping;

/* ------------------------------------------------------------------------ */
/* ------------------------------------------------------------------------ */
                                                  /* function names (intro) */

pCells * create_pCells_Node();
void delete_pCells_Node(pCells * node);
pMapping * create_pMapping_Node();
void delete_pMapping_Node(pMapping * node);

void getMappingParameters(Particle *tp, cell_t c, Thread *t);
real getDistance(real a[3], real b[3]);
real mappingFunction(real x, real sigma);

void takeCell(pMapping *aNode, cell_t c, Thread *t);

/* ------------------------------------------------------------------------ */
/* ------------------------------------------------------------------------ */

pCells * create_pCells_Node()
{
  pCells * newNode = (pCells *) malloc(sizeof(pCells));
  
  if(newNode == NULL) return NULL;      /* make sure there is enough memory */
  
  /*newNode->next = (pCells *) malloc(sizeof(pCells *));*/ /* malloc for next */
  /*if(newNode->next == NULL) return NULL;*/
  newNode->next = NULL;
  
  return newNode;                                           /* return value */
}

/* ------------------------------------------------------------------------ */

void delete_pCells_Node(pCells * node)
{
  if(node == NULL) return;                      /* base case -- (last item) */

  delete_pCells_Node(node->next); /* recurse case -- (there are more items) */
  free(node);
}

/* ------------------------------------------------------------------------ */

pMapping * create_pMapping_Node()
{
  pMapping * newNode = (pMapping *) malloc(sizeof(pMapping));
  
  if(newNode == NULL) return NULL;      /* make sure there is enough memory */
  
  newNode->cFirst = create_pCells_Node();
  newNode->cLast = newNode->cFirst;
  
  return newNode;                                           /* return value */
}

/* ------------------------------------------------------------------------ */

void delete_pMapping_Node(pMapping * node)
{
  if(node == NULL) return;
  delete_pCells_Node(node->cFirst);
  free(node);
}

/* ------------------------------------------------------------------------ */
/* ------------------------------------------------------------------------ */

void getMappingParameters(Particle *tp, cell_t c, Thread *t)
{
  /*real dp = TP_DIAM(tp);*/
  real Vp = TP_USER_REAL(tp,part_volume);
  real Vc = C_VOLUME(c,t);
  real alpha0 = Vp / Vc;
  
  real VpLimit = Vc * ALPHA_LIMIT;
  real sigmaLimit = pow(VpLimit * C_MAP,1.0/3.0);
  
  real sigma;
  if (alpha0 < ALPHA_LIMIT) sigma = sigmaLimit;
  else sigma = pow(Vp * C_MAP,1.0/3.0);
  
  real r = sigma / 0.329;
  
  struct pMapping *myP = (pMapping *)(long)TP_USER_REAL(tp,p_map);
  myP->pSigma = sigma;
  myP->pr = r;
}

/* ------------------------------------------------------------------------ */

real getDistance(real a[3], real b[3])
{
  real x = fabs(a[0]-b[0]);
  real y = fabs(a[1]-b[1]);
  real z = fabs(a[2]-b[2]);
  return sqrt(x*x + y*y + z*z);
}

/* ------------------------------------------------------------------------ */

real mappingFunction(real x, real sigma)
{
  real a = 2.0 * M_PI * sigma * sigma;
  real b = pow(a,-1.5); /* ^-3/2 */
  real c = -(x * x) / (2.0 * sigma * sigma);
  return (b * exp(c));
}

/* ------------------------------------------------------------------------ */

void takeCell(pMapping *aNode, cell_t c, Thread *t)
{
  face_t f;
  Thread *tf;
  Node *node;
  cell_t cnext;
  Thread *tnext;
  int nf,nn;
  real pos_n[3];
  int cChecked;
  int i;
  int cellI1, cellI2;
  real c_pos[3];
  real distance = 0.0;
  
  struct pCells *thisCell = aNode->cLast;
  thisCell->c = c;
  thisCell->t = t;
  
  aNode->cCounter += 1;
  
  C_CENTROID(c_pos,c,t);
  distance = getDistance(aNode->pos,c_pos);
  thisCell->mapVal = mappingFunction(distance, aNode->pSigma);
  aNode->totalMapVal += thisCell->mapVal;
  
  c_face_loop(c,t,nf)
  {
    f  = C_FACE(c,t,nf);
    tf = C_FACE_THREAD(c,t,nf);
    
    f_node_loop(f,tf,nn)
    {
      node = F_NODE(f,tf,nn);
      pos_n[0] = NODE_X(node);
      pos_n[1] = NODE_Y(node);
      pos_n[2] = NODE_Z(node);
      if (getDistance(pos_n,aNode->pos) < aNode->pr)
      {
        struct pCells * newCell;
        /* ................................... */
        if (NNULLP(THREAD_T0(tf)))
        {
          cChecked = 0;
          cnext = F_C0(f,tf);
          tnext = THREAD_T0(tf);
          cellI1 = cnext;
          
          newCell = aNode->cFirst;
          for (i = 0; i < aNode->cCounter; ++i)
          {
            if (NNULLP(newCell))
            {
              cellI2 = newCell->c;
              if (cellI1 == cellI2) cChecked = 1;
              newCell = newCell->next;
            }
          }
          
          if ((cChecked == 0) && (C_PART(cnext,tnext) == myid))
          {
            newCell = create_pCells_Node();
            aNode->cLast->next = newCell;
            aNode->cLast = newCell;
            takeCell(aNode,cnext,tnext);
          }
          if (C_PART(cnext,tnext) != myid) aNode->pReachInterface = 1;
        }
        /* ................................... */
        if (NNULLP(THREAD_T1(tf)))
        {
          cChecked = 0;
          cnext = F_C1(f,tf);
          tnext = THREAD_T1(tf);
          cellI1 = cnext;
          
          newCell = aNode->cFirst;
          for (i = 0; i < aNode->cCounter; ++i)
          {
            if (NNULLP(newCell))
            {
              cellI2 = newCell->c;
              if (cellI1 == cellI2) cChecked = 1;
              newCell = newCell->next;
            }
          }
          
          if ((cChecked == 0) && (C_PART(cnext,tnext) == myid))
          {
            newCell = create_pCells_Node();
            aNode->cLast->next = newCell;
            aNode->cLast = newCell;
            takeCell(aNode,cnext,tnext);
          }
          if (C_PART(cnext,tnext) != myid) aNode->pReachInterface = 1;
        }
      } /* get distance (in the radius) */
    } /* f_node_loop */
  } /* c_face_loop */
}

/* ------------------------------------------------------------------------ */

