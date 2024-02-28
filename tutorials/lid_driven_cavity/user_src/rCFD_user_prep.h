#ifndef RCFD_USER
#define RCFD_USER

#include "udf.h"
#include "rCFD_library.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/


    /* user names, definitions, global vars & auxiliary functions */
    /*************************************************************************************/

#if 1
        // names of phases
        enum{
            water,
            _number_of_phase_names
        };

#endif

    /* user dictionaries */
    /*************************************************************************************/

#if 1

    void user_set_solver_dict(void *handle)
    {
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "report_priority", 2);  // RP_INFO

        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 1.5);       // 1.0, 1.5

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 15);  // 10, 15

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 75);
        
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "calibration_on", 1);

        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "shifts_from_displacement_fields_on", 1);
    }

    void user_set_phase_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_r(handle, "Phase_Dict", -1, water, -1, "density", 1000.0);
#endif
    }

    void user_set_tracer_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_s(handle, "Tracer_Dict", -1, -1, -1, "format", "guide_by_value_format");
        
        rcfd_set_dict_property_i(handle, "Tracer_Dict", -1, -1, -1, "splitting_on", 0); // default 1
        
        rcfd_set_dict_property_i(handle, "Tracer_Dict", -1, -1, -1, "reverse_direction_on", 1);  // default 0
#endif
    }

    void user_set_calibration_dict(void *handle)
    {
#if RP_NODE
        rcfd_set_dict_property_i(handle, "Calibration_Dict", -1, -1, -1, "calibration_pruning_on", 0);
        
        rcfd_set_dict_property_i(handle, "Calibration_Dict", -1, -1, -1, "calibration_2nd_pruning_on", 0);
        
        rcfd_set_dict_property_r(handle, "Calibration_Dict", -1, -1, -1, "calibration_pruning_fraction", 0.05);
#endif
    }
    
    void user_set_rec_dict(void *handle)
    {
        rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "replay_format");
    }

    void user_set_cell_dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_cell_dict(handle, i_layer);
        
        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_user_vars", 50);
#endif
    }

    void user_set_face_dict(void *handle, const short i_layer)
    {
#if RP_NODE
        fluent_set_face_dict(handle, i_layer);
#endif
    }

#endif

    /* user initialization */
    /*************************************************************************************/

#if 1


#endif

    /* user data access */
    /*************************************************************************************/

#if 1


#endif

    /* register user functions */
    /*************************************************************************************/

    void user_register_functions(void *handle)
    {
        REGISTER_RCFD_UDF( user_set_solver_dict );
        REGISTER_RCFD_UDF( user_set_phase_dict );
        REGISTER_RCFD_UDF( user_set_tracer_dict );
        REGISTER_RCFD_UDF( user_set_calibration_dict );
        REGISTER_RCFD_UDF( user_set_rec_dict );
        
        REGISTER_RCFD_UDF( user_set_cell_dict );        
        REGISTER_RCFD_UDF( user_set_face_dict );
    }

#endif
