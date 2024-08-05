#include "udf.h"
#include "rh_plant.h"

/* (C)  2013,2016
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

#define FLUID_ID    2

static int first_time_visited=1;

#if RP_NODE
static real probe_pos[NUM_PROBES][3];
static real dist_vec[NUM_PROBES][3];
static int  probe_cell[NUM_PROBES];
#endif
static real probe_vel[NUM_PROBES][3];

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(write_probes)
/*************************************************************************************/
{

#if RP_NODE
  Domain *d=Get_Domain(1);;
  Thread *t;
  cell_t c;
  real   x[3],dist,min_dist[NUM_PROBES];
#endif
  real *array_real;
  int  i,pe;
  int  size = 4*NUM_PROBES;
#if RP_HOST
  FILE *fi_x=NULL;;
  FILE *fi_y=NULL;
  FILE *fi_z=NULL;
#endif

#if RP_NODE
  if (first_time_visited){first_time_visited=0;

/*************************************************************************************/
/* User Input */
/*************************************************************************************/

    probe_pos[0][0]=0.;
    probe_pos[0][1]=0.;
    probe_pos[0][2]=2.;

    probe_pos[1][0]=0.48;
    probe_pos[1][1]=0.;
    probe_pos[1][2]=2.;

    probe_pos[2][0]=-0.48;
    probe_pos[2][1]=0.;
    probe_pos[2][2]=2.;

    probe_pos[3][0]=0.;
    probe_pos[3][1]=0.48;
    probe_pos[3][2]=2.;

    probe_pos[4][0]=0.;
    probe_pos[4][1]=-0.48;
    probe_pos[4][2]=2.;

    probe_pos[5][0]=0.;
    probe_pos[5][1]=0.;
    probe_pos[5][2]=1.;

    probe_pos[6][0]=0.48;
    probe_pos[6][1]=0.;
    probe_pos[6][2]=1.;

    probe_pos[7][0]=-0.48;
    probe_pos[7][1]=0.;
    probe_pos[7][2]=1.;

    probe_pos[8][0]=0.;
    probe_pos[8][1]=0.48;
    probe_pos[8][2]=1.;

    probe_pos[9][0]=0.;
    probe_pos[9][1]=-0.48;
    probe_pos[9][2]=1.;

/*************************************************************************************/

    thread_loop_c(t,d){
      for(i=0;i<NUM_PROBES;i++){
        min_dist[i]=1e5;
        begin_c_loop_int(c,t){

          C_CENTROID(x,c,t);

      dist=sqrt((x[0]-probe_pos[i][0])*(x[0]-probe_pos[i][0])+
                (x[1]-probe_pos[i][1])*(x[1]-probe_pos[i][1])+
                (x[2]-probe_pos[i][2])*(x[2]-probe_pos[i][2]));

      if(dist<min_dist[i]){
        min_dist[i]=dist;
        probe_cell[i]=c;
        dist_vec[i][0]=probe_pos[i][0]-x[0];dist_vec[i][1]=probe_pos[i][1]-x[1];
        dist_vec[i][2]=probe_pos[i][2]-x[2];
        probe_vel[i][0]=dist;}
    }end_c_loop_int(c,t)

    }}

    for(i=0;i<NUM_PROBES;i++){
      probe_vel[i][0]=PRF_GRLOW1(probe_vel[i][0]);}

    for(i=0;i<NUM_PROBES;i++)
      if(probe_vel[i][0]<min_dist[i]) probe_cell[i]=-1;

    Message0("\n... initialized postprocessing probes...\n");

/************************************************************************************/
  }else{ /* first_time_called */

    t=Lookup_Thread(d,FLUID_ID);
    array_real = (real *)malloc(size * sizeof(real));
    for(i=0;i<NUM_PROBES;i++){
      array_real[(4*i+0)]=(real)probe_cell[i];
      if(probe_cell[i]>0){
    array_real[(4*i+1)]=C_U(probe_cell[i],t)+
       dist_vec[i][0]*C_U_G(probe_cell[i],t)[0]+dist_vec[i][1]*C_U_G(probe_cell[i],t)[1]+
       dist_vec[i][2]*C_U_G(probe_cell[i],t)[2];
    array_real[(4*i+2)]=C_V(probe_cell[i],t)+
       dist_vec[i][0]*C_V_G(probe_cell[i],t)[0]+dist_vec[i][1]*C_V_G(probe_cell[i],t)[1]+
       dist_vec[i][2]*C_V_G(probe_cell[i],t)[2];
    array_real[(4*i+3)]=C_W(probe_cell[i],t)+
        dist_vec[i][0]*C_W_G(probe_cell[i],t)[0]+dist_vec[i][1]*C_W_G(probe_cell[i],t)[1]+
       dist_vec[i][2]*C_W_G(probe_cell[i],t)[2];}}


  pe = (I_AM_NODE_ZERO_P) ? node_host : node_zero;
  PRF_CSEND_REAL(pe, array_real, size, myid);
  free(array_real);

  if (I_AM_NODE_ZERO_P)
  compute_node_loop_not_zero (pe)
  {
     array_real = (real *)malloc(size * sizeof(real));
     PRF_CRECV_REAL(pe, array_real, size, pe);
     PRF_CSEND_REAL(node_host, array_real, size, myid);
     free((char *)array_real);
  }

 }
#endif
#if RP_HOST

  if(first_time_visited) first_time_visited=0;
  else{

    compute_node_loop (pe){
      array_real = (real *)malloc(size * sizeof(real));
      PRF_CRECV_REAL(node_zero, array_real, size, node_zero);
      for (i=0; i<NUM_PROBES; i++){
        if(array_real[(4*i)]>=0){
      probe_vel[i][0]=array_real[(4*i+1)];
      probe_vel[i][1]=array_real[(4*i+2)];
      probe_vel[i][2]=array_real[(4*i+3)];}}

      free(array_real);}

    fi_x=fopen("point_probes_ux.out","a");
    fprintf(fi_x,"%f ",CURRENT_TIME);
    for(i=0;i<NUM_PROBES;i++) fprintf(fi_x,"%f ",probe_vel[i][0]);
    fprintf(fi_x,"\n");
    fclose(fi_x);

    fi_y=fopen("point_probes_uy.out","a");
    fprintf(fi_y,"%f ",CURRENT_TIME);
    for(i=0;i<NUM_PROBES;i++) fprintf(fi_y,"%f ",probe_vel[i][1]);
    fprintf(fi_y,"\n");
    fclose(fi_y);

    fi_z=fopen("point_probes_uz.out","a");
    fprintf(fi_z,"%f ",CURRENT_TIME);
    for(i=0;i<NUM_PROBES;i++) fprintf(fi_z,"%f ",probe_vel[i][2]);
    fprintf(fi_z,"\n");
    fclose(fi_z);

    Message("\n... wrote post-processing probes...\n");
  }
#endif
}
