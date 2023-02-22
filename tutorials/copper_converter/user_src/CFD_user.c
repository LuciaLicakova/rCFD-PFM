#include <udf.h>
#include <sys/stat.h>

/* (C)  2022 
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/  


#if RP_NODE

#define     _ip_monitoring_intervall    20

static  int     ip_file_counter = 0;

// UDMIs copied from slopping.h
enum{
    alpha_b,        
    alpha_b_new,
    cu_source,
    slag_source,
    gas_source,
    react1,
    react2,
    react1_dS,
    react2_dS,          // 8  
    number_of_UDMIs
};  

#endif 

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_write_ip_at_end)
/*************************************************************************************/
{
#if RP_NODE

    /* REMARK: quick & dirty code with lots of duplications */

#if 1   /* local vars */ 

    int     i_cell, i_node, i_phase;
    
    int     number_of_int_cells, total_number_of_int_cells, number_of_int_cells_from_node;
    
    short   file_open_sucess = 0;
    
    double  x[3], sum_of_all_phases;
    
    double  *list_of_double = NULL, *list_of_double_from_node = NULL;
    
    char    ip_filename[40];
    
    FILE    *f_ip = NULL;
    
    Domain  *d = Get_Domain(1);
    
    Thread  *t = NULL, *t_slag = NULL, *t_cu = NULL, *t_gas = NULL;
    
#endif  

    if((N_TIME % _ip_monitoring_intervall) == 0){
        
        /* nodes determine their number of int cells and allocate list_of_double */
        {
            number_of_int_cells = 0;
            
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                number_of_int_cells ++;

            }end_c_loop_int(i_cell, t)}}
            
            total_number_of_int_cells = PRF_GRSUM1(number_of_int_cells);

            list_of_double = (double*)malloc(number_of_int_cells * sizeof(double));
        }
        
        /* node-0 tries to open ip file */
        {
            if(myid == 0){

                // create output directory
                mkdir("./data",0777);
                
                mkdir("./data/ip",0777);
            
                sprintf(ip_filename, "./data/ip/%05d.ip", ip_file_counter);
                
                f_ip = fopen(ip_filename, "w");
                
                if(f_ip){
                
                    file_open_sucess = 1;
                }
                else{
                    
                    Message0("\n\nERROR: CFD_write_ip_at_end, f_ip == NULL\n\n");
                }   
            }
            
            file_open_sucess = PRF_GRHIGH1(file_open_sucess);
        }
                
        if(file_open_sucess){

            /* nodes send their data to node 0 */
            if(myid > 0){
                
                /* x_coord */
                {
                    PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                    
                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){
                        
                        C_CENTROID(x, i_cell, t);

                        list_of_double[i_cell] = x[0];

                    }end_c_loop_int(i_cell, t)}}
                    
                    PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                }
                
                /* y_coord */
                {
                    PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                    
                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){
                        
                        C_CENTROID(x, i_cell, t);

                        list_of_double[i_cell] = x[1];

                    }end_c_loop_int(i_cell, t)}}
                    
                    PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                }

                /* z_coord */
                {
                    PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                    
                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){
                        
                        C_CENTROID(x, i_cell, t);

                        list_of_double[i_cell] = x[2];

                    }end_c_loop_int(i_cell, t)}}
                    
                    PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                }
                
                /* mp-1 (slag) */
                {
                    PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                    
                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){
                        
                        t_slag = THREAD_SUB_THREAD(t,0);
                        
                        t_cu =   THREAD_SUB_THREAD(t,1);

                        t_gas =  THREAD_SUB_THREAD(t,2);
                        
                        begin_c_loop_int(i_cell, t){
                        
                            sum_of_all_phases = C_VOF(i_cell, t_slag) + C_VOF(i_cell, t_cu) + C_VOF(i_cell, t_gas) + C_UDMI(i_cell, t, alpha_b);

                            if(sum_of_all_phases > 0.0){
                                
                                list_of_double[i_cell] = C_VOF(i_cell, t_slag) / sum_of_all_phases;
                            }

                        }end_c_loop_int(i_cell, t)
                        
                    }}
                    
                    PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                }
                
                /* mp-2 (copper) */
                {
                    PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                    
                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){
                        
                        t_slag = THREAD_SUB_THREAD(t,0);
                        
                        t_cu =   THREAD_SUB_THREAD(t,1);

                        t_gas =  THREAD_SUB_THREAD(t,2);
                        
                        begin_c_loop_int(i_cell, t){
                        
                            sum_of_all_phases = C_VOF(i_cell, t_slag) + C_VOF(i_cell, t_cu) + C_VOF(i_cell, t_gas) + C_UDMI(i_cell, t, alpha_b);

                            if(sum_of_all_phases > 0.0){
                                
                                list_of_double[i_cell] = C_VOF(i_cell, t_cu) / sum_of_all_phases;
                            }

                        }end_c_loop_int(i_cell, t)
                        
                    }}
                    
                    PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                }
                
                /* mp-3 (gas) */
                {
                    PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                    
                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){
                        
                        t_slag = THREAD_SUB_THREAD(t,0);
                        
                        t_cu =   THREAD_SUB_THREAD(t,1);

                        t_gas =  THREAD_SUB_THREAD(t,2);
                        
                        begin_c_loop_int(i_cell, t){
                        
                            sum_of_all_phases = C_VOF(i_cell, t_slag) + C_VOF(i_cell, t_cu) + C_VOF(i_cell, t_gas) + C_UDMI(i_cell, t, alpha_b);

                            if(sum_of_all_phases > 0.0){
                                
                                list_of_double[i_cell] = (C_VOF(i_cell, t_gas) + C_UDMI(i_cell, t, alpha_b)) / sum_of_all_phases;
                            }

                        }end_c_loop_int(i_cell, t)
                        
                    }}
                    
                    PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                }

                /* we patch a vof velocity field onto a multi-fluid simulation */
                for(i_phase = 0; i_phase < 3; i_phase++){
                    
                    /* ux */
                    {
                        PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                        
                        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                            list_of_double[i_cell] = C_U(i_cell, t);

                        }end_c_loop_int(i_cell, t)}}
                        
                        PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                    }

                    /* uy */
                    {
                        PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                        
                        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                            list_of_double[i_cell] = C_V(i_cell, t);

                        }end_c_loop_int(i_cell, t)}}
                        
                        PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                    }

                    /* uz */
                    {
                        PRF_CSEND_INT(node_zero, &number_of_int_cells, 1, myid);
                        
                        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                            list_of_double[i_cell] = C_W(i_cell, t);

                        }end_c_loop_int(i_cell, t)}}
                        
                        PRF_CSEND_REAL(node_zero, list_of_double, number_of_int_cells, myid);
                    }
                }
                
            }

            /* node-0 opens ip file and writes header, coords. and data and closes ip file */
            if(myid == 0){
                
                if(f_ip){

                    // write header
                    {
                        fprintf(f_ip, "3\n");
                        fprintf(f_ip, "3\n");
                        fprintf(f_ip, "%d\n", total_number_of_int_cells);
                        fprintf(f_ip, "12\n");
                        fprintf(f_ip, "mp-1\n");
                        fprintf(f_ip, "mp-2\n");
                        fprintf(f_ip, "mp-3\n");
                        fprintf(f_ip, "x-velocity-1\n");
                        fprintf(f_ip, "y-velocity-1\n");
                        fprintf(f_ip, "z-velocity-1\n");
                        fprintf(f_ip, "x-velocity-2\n");
                        fprintf(f_ip, "y-velocity-2\n");
                        fprintf(f_ip, "z-velocity-2\n");
                        fprintf(f_ip, "x-velocity-3\n");
                        fprintf(f_ip, "y-velocity-3\n");
                        fprintf(f_ip, "z-velocity-3\n");
                    }           

                    // write data
                    {
                        // x-coord
                        {
                            fprintf(f_ip, "(");
                            
                            // node-0 data
                            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){
                                
                                C_CENTROID(x, i_cell, t);

                                fprintf(f_ip, "%e\n", x[0]);

                            }end_c_loop_int(i_cell, t)}}
                            
                            // other node's data
                            for(i_node = 1; i_node < (node_last + 1); i_node++){

                                PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                
                                PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                
                                for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                    
                                    fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                }

                                free(list_of_double_from_node);
                            }

                            fprintf(f_ip, ")\n");                           
                        }

                        // y-coord
                        {
                            fprintf(f_ip, "(");
                            
                            // node-0 data
                            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){
                                
                                C_CENTROID(x, i_cell, t);

                                fprintf(f_ip, "%e\n", x[1]);

                            }end_c_loop_int(i_cell, t)}}
                            
                            // other node's data
                            for(i_node = 1; i_node < (node_last + 1); i_node++){

                                PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                
                                PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                
                                for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                    
                                    fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                }

                                free(list_of_double_from_node);
                            }

                            fprintf(f_ip, ")\n");                           
                        }

                        // z-coord
                        {
                            fprintf(f_ip, "(");
                            
                            // node-0 data
                            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){
                                
                                C_CENTROID(x, i_cell, t);

                                fprintf(f_ip, "%e\n", x[2]);

                            }end_c_loop_int(i_cell, t)}}
                            
                            // other node's data
                            for(i_node = 1; i_node < (node_last + 1); i_node++){

                                PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                
                                PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                
                                for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                    
                                    fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                }

                                free(list_of_double_from_node);
                            }

                            fprintf(f_ip, ")\n");                           
                        }

                        // mp-1 (slag)
                        {
                            fprintf(f_ip, "(");
                            
                            // node-0 data
                            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){
                                
                                t_slag = THREAD_SUB_THREAD(t,0);
                                
                                t_cu =   THREAD_SUB_THREAD(t,1);

                                t_gas =  THREAD_SUB_THREAD(t,2);
                                
                                begin_c_loop_int(i_cell, t){
                                
                                    sum_of_all_phases = C_VOF(i_cell, t_slag) + C_VOF(i_cell, t_cu) + C_VOF(i_cell, t_gas) + C_UDMI(i_cell, t, alpha_b);

                                    if(sum_of_all_phases > 0.0){
                                        
                                        fprintf(f_ip, "%e\n", (C_VOF(i_cell, t_slag) / sum_of_all_phases));
                                    }

                                }end_c_loop_int(i_cell, t)
                                
                            }}
                            
                            // other node's data
                            for(i_node = 1; i_node < (node_last + 1); i_node++){

                                PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                
                                PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                
                                for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                    
                                    fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                }

                                free(list_of_double_from_node);
                            }

                            fprintf(f_ip, ")\n");                                                       
                        }

                        // mp-2 (copper)
                        {
                            fprintf(f_ip, "(");
                            
                            // node-0 data
                            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){
                                
                                t_slag = THREAD_SUB_THREAD(t,0);
                                
                                t_cu =   THREAD_SUB_THREAD(t,1);

                                t_gas =  THREAD_SUB_THREAD(t,2);
                                
                                begin_c_loop_int(i_cell, t){
                                
                                    sum_of_all_phases = C_VOF(i_cell, t_slag) + C_VOF(i_cell, t_cu) + C_VOF(i_cell, t_gas) + C_UDMI(i_cell, t, alpha_b);

                                    if(sum_of_all_phases > 0.0){
                                        
                                        fprintf(f_ip, "%e\n", (C_VOF(i_cell, t_cu) / sum_of_all_phases));
                                    }

                                }end_c_loop_int(i_cell, t)
                                
                            }}
                            
                            // other node's data
                            for(i_node = 1; i_node < (node_last + 1); i_node++){

                                PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                
                                PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                
                                for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                    
                                    fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                }

                                free(list_of_double_from_node);
                            }

                            fprintf(f_ip, ")\n");                           
                        }

                        // mp-3 (gas)
                        {
                            fprintf(f_ip, "(");
                            
                            // node-0 data
                            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){
                                
                                t_slag = THREAD_SUB_THREAD(t,0);
                                
                                t_cu =   THREAD_SUB_THREAD(t,1);

                                t_gas =  THREAD_SUB_THREAD(t,2);
                                
                                begin_c_loop_int(i_cell, t){
                                
                                    sum_of_all_phases = C_VOF(i_cell, t_slag) + C_VOF(i_cell, t_cu) + C_VOF(i_cell, t_gas) + C_UDMI(i_cell, t, alpha_b);

                                    if(sum_of_all_phases > 0.0){
                                        
                                        fprintf(f_ip, "%e\n", ((C_VOF(i_cell, t_gas) + C_UDMI(i_cell, t, alpha_b))/ sum_of_all_phases));
                                    }

                                }end_c_loop_int(i_cell, t)
                                
                            }}
                            
                            // other node's data
                            for(i_node = 1; i_node < (node_last + 1); i_node++){

                                PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                
                                PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                
                                for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                    
                                    fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                }

                                free(list_of_double_from_node);
                            }

                            fprintf(f_ip, ")\n");                           
                        }
                        
                        for(i_phase = 0; i_phase < 3; i_phase++){

                            // ux
                            {                           
                                fprintf(f_ip, "(");
                                
                                // node-0 data
                                thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                                    fprintf(f_ip, "%e\n", C_U(i_cell, t));

                                }end_c_loop_int(i_cell, t)}}
                                
                                // other node's data
                                for(i_node = 1; i_node < (node_last + 1); i_node++){

                                    PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                    list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                    
                                    PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                    
                                    for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                        
                                        fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                    }

                                    free(list_of_double_from_node);
                                }

                                fprintf(f_ip, ")\n");                           
                            }
    
                            // uy
                            {
                                fprintf(f_ip, "(");
                                
                                // node-0 data
                                thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                                    fprintf(f_ip, "%e\n", C_V(i_cell, t));

                                }end_c_loop_int(i_cell, t)}}
                                
                                // other node's data
                                for(i_node = 1; i_node < (node_last + 1); i_node++){

                                    PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                    list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                    
                                    PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                    
                                    for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                        
                                        fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                    }

                                    free(list_of_double_from_node);
                                }

                                fprintf(f_ip, ")\n");                           
                            }

                            // uz
                            {
                                fprintf(f_ip, "(");
                                
                                // node-0 data
                                thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                                    fprintf(f_ip, "%e\n", C_W(i_cell, t));

                                }end_c_loop_int(i_cell, t)}}
                                
                                // other node's data
                                for(i_node = 1; i_node < (node_last + 1); i_node++){

                                    PRF_CRECV_INT(i_node, &number_of_int_cells_from_node, 1, i_node);

                                    list_of_double_from_node = (double*)malloc(number_of_int_cells_from_node * sizeof(double));
                                    
                                    PRF_CRECV_REAL(i_node, list_of_double_from_node, number_of_int_cells_from_node, i_node);
                                    
                                    for(i_cell = 0; i_cell < number_of_int_cells_from_node; i_cell++){
                                        
                                        fprintf(f_ip, "%e\n", list_of_double_from_node[i_cell]);
                                    }

                                    free(list_of_double_from_node);
                                }

                                fprintf(f_ip, ")\n");                           
                            }
                        }
                    }

                    fclose(f_ip);
                }
                else{
                    
                    Message0("\n\nERROR: CFD_write_ip_at_end, f_ip == NULL\n");
                }
            }

            ip_file_counter ++;
        }

        /* free local vars */
        {
            free(list_of_double);
        }

    }

    Message0("\n\nCFD_write_ip_at_end, ip_file_counter: %d\n", ip_file_counter);
    
#endif  
}   