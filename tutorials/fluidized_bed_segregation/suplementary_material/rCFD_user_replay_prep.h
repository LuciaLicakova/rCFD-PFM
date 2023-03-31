#ifndef RCFD_USER
#define RCFD_USER

#include "rCFD_types.h"
#include "rCFD_globals.h"
#include "rCFD_defaults.h"
#include "rCFD_macros.h"
#include "rCFD_layer.h"

/* (C)  2021
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/


    /* user Names */
    /*************************************************************************************/

#if 1

    /* names of phases */
    enum{
        ph_gas,
        ph_solid,
        
        number_of_phase_names
    };


    #define     _batch_run  0

#endif

    /* user set Dicts */
    /*************************************************************************************/

#if 1

    void user_set_Solver_Dict(void)
    {
        Solver_Dict.verbose =                              high_verbose;

        Solver_Dict.number_of_phases =                     2;

        Solver_Dict.number_of_layers =                     1;

        Solver_Dict.max_number_of_cells_per_time_step =    5;

        Solver_Dict.global_time_step =                     2.0 * 5.0e-3;

        Solver_Dict.time_steps_per_monitoring_interval =   2;

        Solver_Dict.number_of_frames =                     (996 / 2);

        Solver_Dict.number_of_runs =                       1;

        Solver_Dict.max_fill_loops =                       5;

        Solver_Dict.data_drifting_on =                     1;

        Solver_Dict.number_of_drift_loops =                1;

        Solver_Dict.face_swap_diffusion_on =               0;

        Solver_Dict.recurrence_process_on =                1;

        Solver_Dict.control_conc_sum_on =                  1;

        Solver_Dict.balance_correction_on =                1;
    }

    void user_set_Phase_Dict(void)
    {
#if RP_NODE
        int i_phase;

        loop_phases{

            if(i_phase == ph_gas){

                Phase_Dict[i_phase].number_of_data = 0;

                Phase_Dict[i_phase].time_step = Solver_Dict.global_time_step;

                Phase_Dict[i_phase].density = 1.0;

                Phase_Dict[i_phase].vof_max = 1.0;
            }

            if(i_phase == ph_solid){

                Phase_Dict[i_phase].number_of_data = 2;

                Phase_Dict[i_phase].time_step = Solver_Dict.global_time_step;

                Phase_Dict[i_phase].density = 1450.0;

                Phase_Dict[i_phase].vof_max = 0.65;

                Phase_Dict[i_phase].hindered_drift_on = 1;
            }
        }
#endif
    }

    void user_set_Tracer_Dict(void)
    {
#if RP_NODE

        Tracer_Dict.format = guide_by_value_format;
#endif
    }

    void user_set_Rec_Dict(void)
    {
        Rec_Dict.format = replay_format;    // replay_format or quarter_jumps_format
    }


#endif

    /* user init */
    /*************************************************************************************/

#if 1

#endif

    /* user accesses Data */
    /*************************************************************************************/

#if 1


#endif

    /* register user functions */
    /*************************************************************************************/

    void user_register_functions()
    {
        REGISTER_RCFD_UDF( user_set_Solver_Dict );
        REGISTER_RCFD_UDF( user_set_Phase_Dict );
        REGISTER_RCFD_UDF( user_set_Tracer_Dict );
        REGISTER_RCFD_UDF( user_set_Rec_Dict );
    }

#endif
