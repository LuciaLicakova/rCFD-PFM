#ifndef RCFD_USER_DEFAULT_H
#define RCFD_USER_DEFAULT_H
/* (C)  2022
    Daniel Queteschiner
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void user_set_Solver_Dict_default(void){}

    void user_set_File_Dict_default(void){}

    void user_set_Phase_Dict_default(void){}

    void user_set_Tracer_Dict_default(void){}

    void user_set_Norm_Dict_default(void){}

    void user_set_Rec_Dict_default(void){}

    void user_set_Data_Dict_default(void){}

    void user_set_Balance_Dict_default(void){}

    void user_set_Topo_Dict_default(void){}

    void user_set_Cell_Dict_default(const short i_layer){}

    void user_set_Face_Dict_default(const short i_layer){}

    void user_pre_proc_default(void){}

    void user_init_Data_default(const short i_layer){}

    short user_set_layer_default(const short current_layer){return 0;}

    void user_access_data_before_phase_loop_default(void){}

    void user_access_data_before_shift_default(const short i_phase){}

    void user_access_data_after_swap_default(const short i_phase){}

    void user_post_default(void){}

    double user_set_random_walk_velocity_default(void){return 0.0;}

    void user_set_Norm_default(void){}

    void user_register_default_functions()
    {
        rCFD_UDF._user_init_cells = NULL;
        rCFD_UDF._user_init_faces = NULL;
        rCFD_UDF._user_init_cell_hosts = NULL;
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
    }


#endif

