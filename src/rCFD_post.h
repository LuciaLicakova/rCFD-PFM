#ifndef RCFD_POST
#define RCFD_POST

#include <time.h>
#include "rCFD_types.h"
#include "rCFD_macros.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void post_init_all(rCFD_type* rcfd)
    {
#if RP_NODE

        report_stop_timer(rcfd, UT_INIT);

        report_print0(rcfd, "\n...post_init_all");

#endif
    }

    void post_read(rCFD_type* rcfd)
    {
#if RP_NODE

        report_stop_timer(rcfd, UT_READ_DB);

#endif
    }

    void post_read_shift(rCFD_type* rcfd)
    {
#if RP_NODE

        report_stop_timer(rcfd, UT_READ_C2C);

        // Message & transcript
        report_print0(rcfd, "\n...post_shift_read");

        if(rcfd->Solver_Dict->profiling_on){

            report_print0(rcfd, "   --> Read %d C2Cs from %s in %.3e %s",
                          rcfd->Solver->total_number_of_C2Cs_read,
                          rcfd->File_Dict->C2C_filename,
                          report_get_timer_total(rcfd, UT_READ_C2C),
                          report_get_time_unit_name(rcfd));
        }
        else{

            report_print0(rcfd, "   --> Read %d C2Cs from %s",
                          rcfd->Solver->total_number_of_C2Cs_read,
                          rcfd->File_Dict->C2C_filename);
        }

#endif
    }

    void post_run(rCFD_type* rcfd)
    {
#if RP_NODE

        report_stop_timer(rcfd, UT_RUN);

        // Message & transcript
        report_print0(rcfd, "\n...post_run");

        if(rcfd->Solver_Dict->profiling_on){

            double global_time_all = PRF_GRHIGH1(report_get_timer_total(rcfd, UT_GLOBAL));
            report_print0(rcfd, "   --> global run counter %d (of %d), global time %e and global compute time %.3e %s",
                          rcfd->Solver->global_run_counter,
                          rcfd->Solver_Dict->number_of_runs,
                          rcfd->Solver_Dict->global_time_step * rcfd->Solver->global_run_counter,
                          global_time_all,
                          report_get_time_unit_name(rcfd));
        }
        else{

            report_print0(rcfd, "   --> global run counter %d (of %d), global time %.3e",
                          rcfd->Solver->global_run_counter,
                          rcfd->Solver_Dict->number_of_runs,
                          rcfd->Solver_Dict->global_time_step * rcfd->Solver->global_run_counter);
        }

#endif
    }

    void post_run_update_frame(rCFD_type* rcfd)
    {
#if RP_NODE

#if 1   // local vars

#ifdef RCFD_LIB_ISLANDS
        int     i_island;
#endif

        FILE    *f_out = NULL;

#endif

        report_stop_timer(rcfd, UT_RUN_UPDATE);

        /* write file */
        if((rcfd->Rec_Dict->monitor_rec_frames_on) && (myid == 0)){

            // open file
            {
                if(rcfd->Solver->rec_frames_monitor_file_opened == 0){

                    f_out = fopen(rcfd->File_Dict->Rec_Frames_filename, "w");

                    rcfd->Solver->rec_frames_monitor_file_opened = 1;
                }
                else{

                    f_out = fopen(rcfd->File_Dict->Rec_Frames_filename, "a");
                }
            }

            if(f_out){

#ifdef RCFD_LIB_ISLANDS
                //loop_islands
                for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

                    fprintf(f_out, "%d ", rcfd->Rec->global_frame_of_island[i_island]);
                }
#else
                fprintf(f_out, "%d ", rcfd->Rec->global_frame);
#endif

                fprintf(f_out, "\n");

                fclose(f_out);
            }
        }

        report_info0(rcfd, RC_RUN_UPDATE, "post_run_update_frame: global_run_counter %d", rcfd->Solver->global_run_counter);

#endif
    }

    void post_run_shift(rCFD_type* rcfd, const int i_phase)
    {
#if RP_NODE

        report_stop_timer(rcfd, UT_RUN_SHIFT);

        report_info0(rcfd, RC_RUN_SHIFT, "post_run_shift: global_run_counter %d, i_phase %d", rcfd->Solver->global_run_counter, i_phase);
#endif
    }

    void post_run_swap(rCFD_type* rcfd, const int i_phase)
    {
#if RP_NODE

        report_stop_timer(rcfd, UT_RUN_SWAP);

        report_info0(rcfd, RC_RUN_SWAP, "post_run_swap: global_run_counter %d, i_phase %d", rcfd->Solver->global_run_counter, i_phase);
#endif
    }

    void post_run_balance(rCFD_type* rcfd, const int i_phase)
    {
#if RP_NODE

        report_stop_timer(rcfd, UT_RUN_BALANCE);

#if 1   // local vars

        int     i_data;

        FILE    *f_balance = NULL;

#endif

        if(myid == 0){

            //loop_data
            for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                if( (rcfd->Balance_Dict[i_phase][i_data].write_balance_to_file) &&

                    ((rcfd->Solver->global_run_counter % rcfd->Balance_Dict[i_phase][i_data].write_balance_to_file_interval) == 0)){

                    // open file
                    {
                        if(rcfd->Solver->balance_file_opened == 0){

                            f_balance = fopen(rcfd->File_Dict->Balance_filename, "w");

                            rcfd->Solver->balance_file_opened = 1;
                        }
                        else{
                            f_balance = fopen(rcfd->File_Dict->Balance_filename, "a");
                        }
                    }

                    // write balance and close file
                    if(f_balance){

                        fprintf(f_balance, "%d, %d, %d, %e, %e\n", rcfd->Solver->global_run_counter, i_phase, i_data,

                            rcfd->Balance[i_phase][i_data].mass_integral_global, rcfd->Balance[i_phase][i_data].mass_integral_target_global);

                        fclose(f_balance);
                    }
                }
            }
        }

        report_info0(rcfd, RC_RUN_BALANCE,"post_run_balance: global_run_counter %d, i_phase %d", rcfd->Solver->global_run_counter, i_phase);
#endif
    }

    void post_free(rCFD_type* rcfd)
    {
#if RP_NODE

        report_stop_timer(rcfd, UT_GLOBAL);

        /* Transcript and Message */
        report_print0(rcfd, "\n...post_free\n");

        report_summary(rcfd);

        if(myid == 0){

            time_t  current_time = time(NULL);
            char    *c_time_string =  ctime(&current_time);

            report_print0(rcfd, "\n...rCFD_%s finished at %s",
                          (rcfd->Solver_Dict->mode == run_mode) ? "run" : "prep",
                          c_time_string);
        }

#endif

        {
            int i;
            if (rcfd->Report->file_is_open) {
                fclose(rcfd->Report->report_file);
                rcfd->Report->report_file = NULL;
                rcfd->Report->file_is_open = 0;
            }
            if (rcfd->Report->file0_is_open) {
                if (myid == 0) {
                    fclose(rcfd->Report->report_file0);
                }
                rcfd->Report->report_file0 = NULL;
                rcfd->Report->file0_is_open = 0;
            }
            free_i_2d(rcfd->Report->number_of_reports);
            for(i = 0; i < UT_MAX; ++i)
                unit_timer_destroy(rcfd->Report->timers[i]);
        }


        free(rcfd->File_Dict->tracer_start_position_filename);
        free(rcfd->File_Dict->C2C_filename);
        free(rcfd->File_Dict->Prep_Transscript_filename);
        free(rcfd->File_Dict->Run_Transscript_filename);
        free(rcfd->File_Dict->Norm_filename);
        free(rcfd->File_Dict->vof_filename);
        free(rcfd->File_Dict->local_diff_filename);
        free(rcfd->File_Dict->rec_user_filename);
        free(rcfd->File_Dict->Jump_filename);
        free(rcfd->File_Dict->Matrix_filename);
        free(rcfd->File_Dict->Balance_filename);
        free(rcfd->File_Dict->Rec_Frames_filename);
        free(rcfd->File_Dict->Topo_filename);
    }

#endif
