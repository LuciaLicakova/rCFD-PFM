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

    void post_update_stopwatch(rCFD_type* rcfd, int code_part)
    {
        if((code_part < 0) || (code_part >= _number_of_code_stopwatches)){

            Message("\nWARNING post_update_stopwatch (myid %d): code_part %d out of range", myid, code_part);

            return;
        }

        double      elapsed_time;

        elapsed_time = (double)(clock() - rcfd->Solver->stopwatch[code_part])/(double)CLOCKS_PER_SEC;  // (s)

        elapsed_time = PRF_GRHIGH1(elapsed_time);

        rcfd->Solver->accumulated_time[code_part] += elapsed_time;
    }

    void post_init_all(rCFD_type* rcfd)
    {
#if RP_NODE

        post_update_stopwatch(rcfd, code_init);

        Message0("\n\n...post_init_all\n");

#endif
    }

    void post_read(rCFD_type* rcfd)
    {
#if RP_NODE

        post_update_stopwatch(rcfd, code_read);

#endif
    }

    void post_read_shift(rCFD_type* rcfd)
    {
#if RP_NODE

        post_update_stopwatch(rcfd, code_read_shift);

        // Message & transcript
        if(myid == 0){

            FILE    *f_trn = fopen(rcfd->File_Dict->Run_Transscript_filename, "a");

            if(f_trn){

                fprintf(f_trn,"\n\nrCFD_read_C2Cs");

                fprintf(f_trn,"\n\n   Read %d C2Cs from %s in %f seconds",

                    rcfd->Solver->total_number_of_C2Cs_read, rcfd->File_Dict->C2C_filename,

                    rcfd->Solver->accumulated_time[code_read_shift]);

                fclose(f_trn);
            }

            Message0("\n...post_shift_read ->  Read %d C2Cs from %s in %f seconds",

                rcfd->Solver->total_number_of_C2Cs_read, rcfd->File_Dict->C2C_filename, rcfd->Solver->accumulated_time[code_read_shift]);
        }

#endif
    }

    void post_run(rCFD_type* rcfd)
    {
#if RP_NODE

        post_update_stopwatch(rcfd, code_run);

        // Message & transcript
        if(myid == 0){

            FILE    *f_trn = fopen(rcfd->File_Dict->Run_Transscript_filename, "a");

            if(f_trn){

                fprintf(f_trn,"\n\nrCFD_run");

                fprintf(f_trn,"\n\n   %d Runs @ global run counter %d",

                    rcfd->Solver_Dict->number_of_runs, rcfd->Solver->global_run_counter);

                fprintf(f_trn,"\n\n   ... global real world time %e and global compute time %e ...\n",

                    rcfd->Solver_Dict->global_time_step * (double)rcfd->Solver->global_run_counter, rcfd->Solver->accumulated_time[code_run]);

                fclose(f_trn);
            }

            Message("\n...rCFD_run -> global run counter %d, global time %e and global compute time %e\n",

                rcfd->Solver->global_run_counter, rcfd->Solver->global_time, rcfd->Solver->accumulated_time[code_run]);
        }

#endif
    }

    void post_run_update_frame(rCFD_type* rcfd)
    {
#if RP_NODE

#if 1   // local vars

        int     i_island;

        FILE    *f_out = NULL;

#endif

        post_update_stopwatch(rcfd, code_run_update_frame);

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

                loop_islands{

                    fprintf(f_out, "%d ", rcfd->Rec->global_frame[i_island]);
                }

                fprintf(f_out, "\n");

                fclose(f_out);
            }
        }

        if(rcfd->Solver_Dict->verbose){

            Message0("\n\npost_run_update_frame: global_run_counter %d", rcfd->Solver->global_run_counter);
        }

#endif
    }

    void post_run_shift(rCFD_type* rcfd, const int i_phase)
    {
#if RP_NODE

        post_update_stopwatch(rcfd, code_run_shift);

        if(rcfd->Solver_Dict->verbose){

            Message0("\n\npost_run_shift: global_run_counter %d, i_phase %d", rcfd->Solver->global_run_counter, i_phase);
        }
#endif
    }

    void post_run_swap(rCFD_type* rcfd, const int i_phase)
    {
#if RP_NODE

        post_update_stopwatch(rcfd, code_run_swap);

        if(rcfd->Solver_Dict->verbose){

            Message0("\n\npost_run_swap: global_run_counter %d, i_phase %d\n", rcfd->Solver->global_run_counter, i_phase);
        }
#endif
    }

    void post_run_balance(rCFD_type* rcfd, const int i_phase)
    {
#if RP_NODE

        post_update_stopwatch(rcfd, code_run_balance);

#if 1   // local vars

        int     i_data;

        FILE    *f_balance = NULL;

#endif

        if(myid == 0){

            loop_data{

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

                            rcfd->Balance[_i_balance].mass_integral_global, rcfd->Balance[_i_balance].mass_integral_target_global);

                        fclose(f_balance);
                    }
                }
            }
        }

        if(rcfd->Solver_Dict->verbose){

            Message0("\n\npost_run_balance: global_run_counter %d, i_phase %d\n", rcfd->Solver->global_run_counter, i_phase);
        }
#endif
    }

    void post_free(rCFD_type* rcfd)
    {
#if RP_NODE

        post_update_stopwatch(rcfd, code_overall);

        /* Transcript and Message */
        if(myid == 0){

            FILE    *f_trn = NULL;

            if(rcfd->Solver_Dict->mode == preparation_mode){

                f_trn = fopen(rcfd->File_Dict->Prep_Transscript_filename, "a" );
            }
            else{

                f_trn = fopen(rcfd->File_Dict->Run_Transscript_filename, "a" );
            }

            if(f_trn){

                time_t      current_time = time(NULL);

                char        *c_time_string =  ctime(&current_time);

                if(rcfd->Solver_Dict->mode == preparation_mode){

                    fprintf(f_trn,"\n\nrCFD_prep ends @ %s", c_time_string);
                }
                else{

                    fprintf(f_trn,"\n\nrCFD_run ends @ %s", c_time_string);
                }

                // write wall clock times
                if(rcfd->Solver_Dict->profiling_on){

                    fprintf(f_trn,"\n\nrCFD wall-clock time summary:");
                    fprintf(f_trn,"\n");
                    fprintf(f_trn,"\n    code_overall:        %e", rcfd->Solver->accumulated_time[code_overall]);
                    fprintf(f_trn,"\n    code_init:           %e", rcfd->Solver->accumulated_time[code_init]);
                    fprintf(f_trn,"\n    code_read:           %e", rcfd->Solver->accumulated_time[code_read]);
                    fprintf(f_trn,"\n    code_read_shift:     %e", rcfd->Solver->accumulated_time[code_read_shift]);
                    fprintf(f_trn,"\n    code_run:            %e", rcfd->Solver->accumulated_time[code_run]);
                    fprintf(f_trn,"\n    code_run_frame:      %e", rcfd->Solver->accumulated_time[code_run_update_frame]);
                    fprintf(f_trn,"\n    code_run_shift:      %e", rcfd->Solver->accumulated_time[code_run_shift]);
                    fprintf(f_trn,"\n    code_run_swap:       %e", rcfd->Solver->accumulated_time[code_run_shift]);
                    fprintf(f_trn,"\n    code_run_balance:    %e", rcfd->Solver->accumulated_time[code_run_shift]);
                }

                fclose(f_trn);
            }

            Message0("\n\n...rCFD_free_all");

        }

#endif
        free(rcfd->Solver->stopwatch);
        free(rcfd->Solver->accumulated_time);
        {
            int i;
            if (rcfd->Report->file_is_open) {
                fclose(rcfd->Report->report_file);
                rcfd->Report->report_file = NULL;
                rcfd->Report->file_is_open = 0;
            }
            if (rcfd->Report->file0_is_open) {
                fclose(rcfd->Report->report_file0);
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
        free(rcfd->File_Dict->Jump_filename);
        free(rcfd->File_Dict->Matrix_filename);
        free(rcfd->File_Dict->Balance_filename);
        free(rcfd->File_Dict->Rec_Frames_filename);
    }

#endif
