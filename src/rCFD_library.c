/* (C)  2021-23
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

#include "udf.h"

#include <stdio.h>
#include <string.h> //memset, strcmp
#include <time.h>   // clock


/**
 * @brief register user defined functions
 *
 * @param udf       name of user defined function to register to
 * @param callback  user function to be registered
 */
int rcfd_register_user_function(const char *udf, void (*callback)(void))
{

    if(strcmp(udf, "user_set_Solver_Dict") == 0){

        rCFD_UDF._user_set_Solver_Dict   = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_File_Dict") == 0){

        rCFD_UDF._user_set_File_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Phase_Dict") == 0){

        rCFD_UDF._user_set_Phase_Dict    = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Tracer_Dict") == 0){

        rCFD_UDF._user_set_Tracer_Dict   = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Norm_Dict") == 0){

        rCFD_UDF._user_set_Norm_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Rec_Dict") == 0){

        rCFD_UDF._user_set_Rec_Dict      = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Data_Dict") == 0){

        rCFD_UDF._user_set_Data_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Balance_Dict") == 0){

        rCFD_UDF._user_set_Balance_Dict  = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Topo_Dict") == 0){

        rCFD_UDF._user_set_Topo_Dict     = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Cell_Dict") == 0){

        rCFD_UDF._user_set_Cell_Dict     = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_set_Face_Dict") == 0){

        rCFD_UDF._user_set_Face_Dict     = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_pre_proc") == 0){

        rCFD_UDF._user_pre_proc          = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_init_cells") == 0){

        rCFD_UDF._user_init_cells        = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_faces") == 0){

        rCFD_UDF._user_init_faces        = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_cell_hosts") == 0){

        rCFD_UDF._user_init_cell_hosts   = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_init_Data") == 0){

        rCFD_UDF._user_init_Data         = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_set_layer") == 0){

        rCFD_UDF._user_set_layer         = (short(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_access_data_before_phase_loop") == 0){

        rCFD_UDF._user_access_data_before_phase_loop = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_access_data_before_shift") == 0){

        rCFD_UDF._user_access_data_before_shift = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_access_data_after_swap") == 0){

        rCFD_UDF._user_access_data_after_swap    = (void(*)(void*,const short))callback;
    }
    else if(strcmp(udf, "user_post") == 0){

        rCFD_UDF._user_post              = (void(*)(void*))callback;
    }
    else if(strcmp(udf, "user_set_Norm") == 0){

        rCFD_UDF._user_set_Norm          = (void(*)(void*))callback;
    }
    else{

        return -1;
    }

    return 0;
}

