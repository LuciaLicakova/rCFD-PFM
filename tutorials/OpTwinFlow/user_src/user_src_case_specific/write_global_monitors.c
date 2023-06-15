#include "rh_plant.h"

/* (C) 	2016 
	Stefan Pirker
	Particulate Flow Modelling
	Johannes Kepler University, Linz, Austria
	www.particulate-flow.at
*/	

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(write_global_monitors)
/*************************************************************************************/
{
  Domain *d=Get_Domain(1);
  Thread *t;
  cell_t c;
  double mass=0.,mass_conc=0.,conc_max=0.,conc_min=1.;
  
#if RP_HOST  
  FILE *fi_c=fopen("global_conc.out","a");
  double conc_mean=0.;
#endif    

  thread_loop_c(t,d){begin_c_loop_int(c,t){
    
	mass+=C_R(c,t)*C_VOLUME(c,t);
	mass_conc+=C_R(c,t)*C_VOLUME(c,t)*C_YI(c,t,SPEC_H);
	if(C_YI(c,t,SPEC_H)>conc_max) conc_max=C_YI(c,t,SPEC_H);
	if(C_YI(c,t,SPEC_H)<conc_min) conc_min=C_YI(c,t,SPEC_H);
	
  }end_c_loop_int(c,t)}

#if RP_NODE
  mass=PRF_GRSUM1(mass);mass_conc=PRF_GRSUM1(mass_conc);
  conc_max=PRF_GRHIGH1(conc_max);conc_min=PRF_GRLOW1(conc_min);
#endif 

  node_to_host_real_4(mass,mass_conc,conc_max,conc_min);

#if RP_HOST
  if(mass>0.) conc_mean=mass_conc/mass;

  fprintf(fi_c,"%f %e %e %e\n",CURRENT_TIME,conc_mean,conc_min,conc_max);
  fclose(fi_c);
#endif 

  Message0("\n... wrote global_statistics ...\n");
}

/*************************************************************************************/
DEFINE_ON_DEMAND(write_histogram)
/*************************************************************************************/
{
#if RP_NODE
  Domain 		*d=Get_Domain(1);
  Thread 		*t;
  cell_t 		c;
  double		mass=0.,bin_width;
  int			a=0;
#endif
  double		*array=NULL;
  int			i,size,pe;
#if RP_HOST  
  FILE 			*fi=fopen("global_hist.out","a");
  double		bin_values[N_BINS];
#endif    

 
#if RP_NODE

    size=N_BINS;
    array=(real*)malloc(size * sizeof(double));
    for(i=0;i<N_BINS;i++){
    
      mass=0.;
      thread_loop_c(t,d){begin_c_loop_int(c,t){
    
        bin_width=(MAX_BIN_CONC-MIN_BIN_CONC)/(double)(N_BINS);
    
        if((C_YI(c,t,SPEC_H)>MIN_BIN_CONC+(double)(i)*bin_width)&&
	   (C_YI(c,t,SPEC_H)<MIN_BIN_CONC+(double)(i+1)*bin_width))
	 
	   mass+=C_R(c,t)*C_VOLUME(c,t);
      
        /* don't clip to range */   
        if((i==0)&&(C_YI(c,t,SPEC_H)<=MIN_BIN_CONC)) 		mass+=C_R(c,t)*C_VOLUME(c,t);
        if((i==(N_BINS-1))&&(C_YI(c,t,SPEC_H)>=MAX_BIN_CONC)) 	mass+=C_R(c,t)*C_VOLUME(c,t);
      
      }end_c_loop_int(c,t)}
      
      array[a]=mass;a++;}
  
    pe=(I_AM_NODE_ZERO_P) ? node_host : node_zero;
  
    PRF_CSEND_INT(pe, &size, 1, myid);
    PRF_CSEND_REAL(pe, array, size, myid);
  
    free(array);
    if (I_AM_NODE_ZERO_P)
      compute_node_loop_not_zero(pe){
        PRF_CRECV_INT(pe, &size, 1, pe);
        array=(double*)malloc(size * sizeof(double));
        PRF_CRECV_REAL(pe, array, size, pe);
        
        PRF_CSEND_INT(node_host, &size, 1, myid);
        PRF_CSEND_REAL(node_host, array, size, myid);
      
        free((char *)array);}
#endif

#if RP_HOST
  for(i=0;i<N_BINS;i++) bin_values[i]=0.;
  
  compute_node_loop(pe){
    PRF_CRECV_INT(node_zero, &size, 1, node_zero);
    array=(double*)malloc(size * sizeof(double));
    PRF_CRECV_REAL(node_zero, array, size, node_zero);
    
    for(i=0;i<N_BINS;i++) bin_values[i]+=array[i];
        
    free(array);
  }
  
  for(i=0;i<N_BINS;i++) bin_values[i]+=array[i];

  fprintf(fi,"%f ",CURRENT_TIME);
  for(i=0;i<N_BINS;i++) fprintf(fi,"%f ",bin_values[i]);
  fprintf(fi,"\n");  
  fclose (fi);
  
  Message("\n... global histogram written on demand ...\n");
#endif
}

/*************************************************************************************/
DEFINE_ON_DEMAND(get_tot_spec)
/*************************************************************************************/
{
  Domain 		*d=Get_Domain(1);
  Thread 		*t,*tliq;
  cell_t 		c;
  double		spec=0.;

  thread_loop_c(t,d){tliq=THREAD_SUB_THREAD(t,PH_LIQ);begin_c_loop_int(c,t){
      spec+=C_YI(c,tliq,SPEC_H)*C_R(c,tliq)*C_VOF(c,tliq)*C_VOLUME(c,t);
  }end_c_loop_int(c,t)}
 
#if RP_NODE
  spec=PRF_GRSUM1(spec);
#endif 
  
  Message0("\n... total spec %f...\n",spec);
}

