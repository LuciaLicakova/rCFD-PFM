#include <udf.h>

#if RP_NODE

#define _LARGE  1.0e10;

static int      _calibration_initialized = 0;

static int      _calibration_reset_counter = 0;

static double   _x_min[3], _x_max[3];

static int      _calibration_file_initialized = 0;

#define         _time_steps_per_monitoring_interval     10

#define         _tracer_start_interval  (((N_TIME + _time_steps_per_monitoring_interval/2) % _time_steps_per_monitoring_interval) == 0)

enum{
  spec_cal_x, 
  spec_cal_y,
  spec_cal_z,
  spec_cal_rest,
  
  _number_of_cal_species
};

enum{
  uds_cal_x, 
  uds_cal_y,
  uds_cal_z,
  
  _number_of_cal_uds
};

enum{
  c_cal_x, 
  c_cal_y,
  c_cal_z,
  c_cal_dx, 
  c_cal_dy,
  c_cal_dz,
  _number_of_UDMIs
};

#endif

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(run_calibration_uds)
/*************************************************************************************/
{
#if RP_NODE

#if 1   // local vars

    int     i_dim, i_cell;
    
    int     cell_count;

    double  x[3], x_new[3];

    Domain  *d = Get_Domain(1);

    Thread  *t = NULL;
    
    char    file_name[80];
    
    FILE    *f_out = NULL;
    
#endif  

    // initialize x_min, x_max (at the time the first tracers are started)
    if(_calibration_initialized == 0){

        for(i_dim = 0; i_dim < 3; i_dim ++){

            _x_min[i_dim] = _LARGE;
            _x_max[i_dim] = -_LARGE;
        }

        thread_loop_c(t,d){ begin_c_loop_int(i_cell, t){
    
            C_CENTROID(x, i_cell, t);

            for(i_dim = 0; i_dim < 3; i_dim ++){
                
                if(_x_max[i_dim] < x[i_dim]) _x_max[i_dim] = x[i_dim];
                if(_x_min[i_dim] > x[i_dim]) _x_min[i_dim] = x[i_dim];
            }

        }end_c_loop_int(i_cell, t)}

        for(i_dim = 0; i_dim < 3; i_dim ++){

            _x_min[i_dim] = PRF_GRLOW1(_x_min[i_dim]);
            _x_max[i_dim] = PRF_GRHIGH1(_x_max[i_dim]);
        }

        _calibration_initialized = 1;
        
        Message0("\n... calibration initiated ...\n");
    }

    // eventually write calibration patterns
    if((_calibration_initialized == 1) && (_calibration_reset_counter > 0) && (_tracer_start_interval)){
        
        // write calibration field to UDMIs
        {
            thread_loop_c(t,d){ begin_c_loop_int(i_cell, t){
                
                for(i_dim = 0; i_dim < 3; i_dim ++){
                    
                    C_UDMI(i_cell, t, (c_cal_x + i_dim)) = C_UDSI(i_cell, t, (uds_cal_x + i_dim));
                }
                
                C_CENTROID(x, i_cell, t);   // real-world coord. 

                for(i_dim = 0; i_dim < 3; i_dim ++){
                    
                    x_new[i_dim] = C_UDSI(i_cell, t, (uds_cal_x + i_dim)) * (_x_max[i_dim] - _x_min[i_dim]) + _x_min[i_dim];    // real-world coord.
                        
                    C_UDMI(i_cell, t, (c_cal_dx + i_dim)) = x[i_dim] - x_new[i_dim];
                }

            }end_c_loop_int(i_cell, t)}
            
            Message0("\n... wrote calibration_patterns to UDMIs ...\n");
        }
        
        // write calibration field to file
        {
            
            // open file
            {
                sprintf(file_name,"cal_0_0_%d", myid);
                
                if(_calibration_file_initialized == 0){
                    
                    f_out = fopen(file_name, "w");
                    
                    _calibration_file_initialized = 1;
                }
                else{
                    
                    f_out = fopen(file_name, "a");
                }
                    
                if(f_out == NULL){

                    Message0("\nERROR: Could not open %s", file_name);

                    return;
                }
            }

            // write to file
            {
                cell_count = 0;
                
                thread_loop_c(t,d){begin_c_loop_int(i_cell, t){
                    
                    cell_count ++;
                    
                }end_c_loop_int(i_cell, t)}
                
                fprintf(f_out, "%d\n", cell_count);
            
                thread_loop_c(t,d){ begin_c_loop_int(i_cell, t){
                        
                        C_CENTROID(x, i_cell, t);

                        for(i_dim = 0; i_dim < 3; i_dim ++){
                        
                            x_new[i_dim] = C_UDSI(i_cell, t, (uds_cal_x + i_dim)) * (_x_max[i_dim] - _x_min[i_dim]) + _x_min[i_dim];    // absolute values
                            
                            fprintf(f_out, "%e ", x_new[i_dim]);
                        }
                        
                        fprintf(f_out, "\n");

                }end_c_loop_int(i_cell, t)}
            }

            fclose(f_out);

            Message0("\n... wrote calibration_patterns to file ...\n");         
        }
        
    }
    
    // event. reset calibration patterns
    if((_calibration_initialized == 1) && ((_tracer_start_interval) || (_calibration_reset_counter == 0))){
    
        thread_loop_c(t,d){ begin_c_loop(i_cell, t){

            C_CENTROID(x, i_cell, t);

            for(i_dim = 0; i_dim < 3; i_dim ++){
                
                C_UDSI(i_cell, t, (uds_cal_x + i_dim)) = (x[i_dim] - _x_min[i_dim]) / (_x_max[i_dim] - _x_min[i_dim]);
            }

        }end_c_loop(i_cell, t)}
        
        if(_tracer_start_interval){ // at the start phase, we just always reset before starting monitoring
            
            _calibration_reset_counter ++;
        }
        
        Message0("\n... reset_calibration_patterns # %d ...\n", _calibration_reset_counter);

    }

#endif
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(run_calibration_species)
/*************************************************************************************/
{
#if RP_NODE

#if 1   // local vars

    int     i_dim, i_cell;
    
    int     cell_count;

    double  x[3], x_new[3], local_sum_of_cal;

    Domain  *d = Get_Domain(1);

    Thread  *t = NULL;
    
    char    file_name[80];
    
    FILE    *f_out = NULL;
    
#endif  

    // initialize x_min, x_max (at the time the first tracers are started)
    if(_calibration_initialized == 0){

        for(i_dim = 0; i_dim < 3; i_dim ++){

            _x_min[i_dim] = _LARGE;
            _x_max[i_dim] = -_LARGE;
        }

        thread_loop_c(t,d){ begin_c_loop_int(i_cell, t){
    
            C_CENTROID(x, i_cell, t);

            for(i_dim = 0; i_dim < 3; i_dim ++){
                
                if(_x_max[i_dim] < x[i_dim]) _x_max[i_dim] = x[i_dim];
                if(_x_min[i_dim] > x[i_dim]) _x_min[i_dim] = x[i_dim];
            }

        }end_c_loop_int(i_cell, t)}

        for(i_dim = 0; i_dim < 3; i_dim ++){

            _x_min[i_dim] = PRF_GRLOW1(_x_min[i_dim]);
            _x_max[i_dim] = PRF_GRHIGH1(_x_max[i_dim]);
        }

        _calibration_initialized = 1;
        
        Message0("\n... calibration initiated ...\n");
    }

    // eventually write calibration patterns
    if((_calibration_initialized == 1) && (_calibration_reset_counter > 0) && (_tracer_start_interval)){
        
        // write calibration field to UDMIs
        {
            thread_loop_c(t,d){ begin_c_loop_int(i_cell, t){
                
                for(i_dim = 0; i_dim < 3; i_dim ++){
                    
                    C_UDMI(i_cell, t, (c_cal_x + i_dim)) = C_YI(i_cell, t, (spec_cal_x + i_dim));
                }
                
                C_CENTROID(x, i_cell, t);   // real-world coord. 

                for(i_dim = 0; i_dim < 3; i_dim ++){
                    
                    x_new[i_dim] = 3./1. * C_YI(i_cell, t, i_dim) * (_x_max[i_dim] - _x_min[i_dim]) + _x_min[i_dim];    // real-world coord.
                        
                    C_UDMI(i_cell, t, (c_cal_dx + i_dim)) = x[i_dim] - x_new[i_dim];
                }

            }end_c_loop_int(i_cell, t)}
            
            Message0("\n... wrote calibration_patterns to UDMIs ...\n");
        }
        
        // write calibration field to file
        {
            
            // open file
            {
                sprintf(file_name,"cal_0_0_%d", myid);
                
                if(_calibration_file_initialized == 0){
                    
                    f_out = fopen(file_name, "w");
                    
                    _calibration_file_initialized = 1;
                }
                else{
                    
                    f_out = fopen(file_name, "a");
                }
                    
                if(f_out == NULL){

                    Message0("\nERROR: Could not open %s", file_name);

                    return;
                }
            }

            // write to file
            {
                cell_count = 0;
                
                thread_loop_c(t,d){begin_c_loop_int(i_cell, t){
                    
                    cell_count ++;
                    
                }end_c_loop_int(i_cell, t)}
                
                fprintf(f_out, "%d\n", cell_count);
            
                thread_loop_c(t,d){ begin_c_loop_int(i_cell, t){
                        
                        C_CENTROID(x, i_cell, t);

                        for(i_dim = 0; i_dim < 3; i_dim ++){
                        
                            x_new[i_dim] = 3./1. * C_YI(i_cell, t, i_dim) * (_x_max[i_dim] - _x_min[i_dim]) + _x_min[i_dim];
                            
                            fprintf(f_out, "%e ", x_new[i_dim]);
                        }
                        
                        fprintf(f_out, "\n");

                }end_c_loop_int(i_cell, t)}
            }

            fclose(f_out);

            Message0("\n... wrote calibration_patterns to file ...\n");         
        }
        
    }
    
    // event. reset calibration patterns
    if((_calibration_initialized == 1) && ((_tracer_start_interval) || (_calibration_reset_counter == 0))){
    
        thread_loop_c(t,d){ begin_c_loop(i_cell, t){

            C_CENTROID(x, i_cell, t);

            local_sum_of_cal = 0.0;

            for(i_dim = 0; i_dim < 3; i_dim ++){
                
                C_YI(i_cell, t, i_dim) = 1./3. * (x[i_dim] - _x_min[i_dim]) / (_x_max[i_dim] - _x_min[i_dim]);
                
                local_sum_of_cal += C_YI(i_cell, t, i_dim);
            }
        
            C_YI(i_cell, t, spec_cal_rest) = 1.0 - local_sum_of_cal;

        }end_c_loop(i_cell, t)}
        
        if(_tracer_start_interval){ // at the start phase, we just always reset before starting monitoring
            
            _calibration_reset_counter ++;
        }
        
        Message0("\n... reset_calibration_patterns # %d ...\n", _calibration_reset_counter);

    }

#endif
}

/*************************************************************************************/
DEFINE_PROFILE(inflow_calibration, t, i_spec)
/*************************************************************************************/
{
#if RP_NODE

    int     i_face, i_dim;
    
    double  x[3], local_sum_of_cal;
    
    if(_calibration_initialized == 0){
        
        begin_f_loop_int(i_face, t){
            
            switch (i_spec)
            {
                case spec_cal_x:
                {
                    F_PROFILE(i_face, t, i_spec) = 0.0;
                    
                    break;
                }

                case spec_cal_y:
                {
                    F_PROFILE(i_face, t, i_spec) = 0.0;
                    
                    break;
                }

                case spec_cal_z:
                {
                    F_PROFILE(i_face, t, i_spec) = 0.0;
                    
                    break;
                }

                case spec_cal_rest:
                {
                    F_PROFILE(i_face, t, i_spec) = 1.0;
                    
                    break;
                }
                
            }   
            
        }end_f_loop_int(i_face, t)
    
    }
    else{   // _calibration_initialized = 1

        begin_f_loop_int(i_face, t){
            
            F_CENTROID(x, i_face, t);
            
            switch (i_spec)
            {
                case spec_cal_x:
                {
                    F_PROFILE(i_face, t, i_spec) = 1./3. * (x[0] - _x_min[0]) / (_x_max[0] - _x_min[0]);
                    
                    break;
                }

                case spec_cal_y:
                {
                    F_PROFILE(i_face, t, i_spec) = 1./3. * (x[1] - _x_min[1]) / (_x_max[1] - _x_min[1]);
                    
                    break;
                }

                case spec_cal_z:
                {
                    F_PROFILE(i_face, t, i_spec) = 1./3. * (x[2] - _x_min[2]) / (_x_max[2] - _x_min[2]);
                    
                    break;
                }

                case spec_cal_rest:
                {
                    local_sum_of_cal = 0.0;
                    
                    for(i_dim = 0; i_dim < 3; i_dim ++){
                
                        local_sum_of_cal +=  1./3. * (x[i_dim] - _x_min[i_dim]) / (_x_max[i_dim] - _x_min[i_dim]);
                    }
                
                    F_PROFILE(i_face, t, i_spec) = 1.0 - local_sum_of_cal;
                    
                    break;
                }
                
                default: break;
            }
            
        }end_f_loop_int(i_face, t)
    
    }
#endif  
}
