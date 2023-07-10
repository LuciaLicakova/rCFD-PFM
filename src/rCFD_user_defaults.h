#ifndef RCFD_USER_DEFAULT_H
#define RCFD_USER_DEFAULT_H
/* (C)  2022
    Daniel Queteschiner
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

#include "rCFD_macros.h"
#include "rCFD_types.h"

    void user_set_Solver_Dict_default(void *handle){}

    void user_set_File_Dict_default(void *handle){}

    void user_set_Phase_Dict_default(void *handle){}

    void user_set_Tracer_Dict_default(void *handle){}

    void user_set_Norm_Dict_default(void *handle){}

    void user_set_Rec_Dict_default(void *handle){}

    void user_set_Data_Dict_default(void *handle){}

    void user_set_Balance_Dict_default(void *handle){}

    void user_set_Topo_Dict_default(void *handle){}

    void user_set_Cell_Dict_default(void *handle, const short i_layer){}

    void user_set_Face_Dict_default(void *handle, const short i_layer){}

    void user_pre_proc_default(void *handle){}

    void user_init_Data_default(void *handle, const short i_layer){}

    short user_set_layer_default(void *handle, const short current_layer){return 0;}

    void user_access_data_before_phase_loop_default(void *handle){}

    void user_access_data_before_shift_default(void *handle, const short i_phase){}

    void user_access_data_after_swap_default(void *handle, const short i_phase){}

    void user_post_default(void *handle){}

    double user_set_random_walk_velocity_default(void *handle){return 0.0;}

    void user_set_Norm_default(void *handle){}

    void user_set_rec_vars_default(void *handle, const short i_layer){}

    void user_register_default_functions(rCFD_type* rcfd)
    {
        rcfd->rCFD_UDF->_user_init_cells = NULL;
        rcfd->rCFD_UDF->_user_init_faces = NULL;
        rcfd->rCFD_UDF->_user_init_cell_hosts = NULL;
        REGISTER_RCFD_UDF_DEFAULT( user_set_Solver_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_File_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Phase_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Tracer_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Norm_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Rec_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Data_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Balance_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Topo_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Cell_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Face_Dict );
        REGISTER_RCFD_UDF_DEFAULT( user_pre_proc );
        REGISTER_RCFD_UDF_DEFAULT( user_init_Data );
        REGISTER_RCFD_UDF_DEFAULT( user_set_layer );
        REGISTER_RCFD_UDF_DEFAULT( user_access_data_before_phase_loop );
        REGISTER_RCFD_UDF_DEFAULT( user_access_data_before_shift );
        REGISTER_RCFD_UDF_DEFAULT( user_access_data_after_swap );
        REGISTER_RCFD_UDF_DEFAULT( user_post );
        REGISTER_RCFD_UDF_DEFAULT( user_set_random_walk_velocity );
        REGISTER_RCFD_UDF_DEFAULT( user_set_Norm );
        REGISTER_RCFD_UDF_DEFAULT( user_set_rec_vars );
    }


#endif

