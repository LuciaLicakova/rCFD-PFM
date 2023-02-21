#ifndef RCFD_POST
#define RCFD_POST

#include <time.h>

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

	void post_update_clock(int _clock_type)
	{
		if((_clock_type < 0) || (_clock_type >= _number_of_solver_clocks)){
			
			Message("\nWARNING post_update_clock (myid %d): _clock_type %d out of range", myid, _clock_type); 
			
			return;
		}
		
		double 		elapsed_time;
		
		clock_t		current_time = clock();
			
		elapsed_time = (double)(current_time - Solver.clock[_clock_type])/(double)CLOCKS_PER_SEC;	// (s)
		
		Solver.CPU_time[_clock_type] += elapsed_time;

		Solver.clock[_clock_type] = clock();
		
		Message0("\npost_update_clock: _clock_type %d elapsed_time %e", _clock_type, elapsed_time);
	}
	
	void post_init_all(void)
	{
#if RP_NODE
		
		post_update_clock(_clock_init);
		
		Message0("\n\n...post_init_all\n");	
	
#endif
	}

	void post_read(void)
	{
#if RP_NODE
		
		post_update_clock(_clock_read);
		
#endif
	}

	void post_read_shift(void)
	{
#if RP_NODE
		
		post_update_clock(_clock_read_shift);
		
		// Message & transcript
		if(myid == 0){

			FILE    *f_trn = fopen(File_Dict.Run_Transscript_filename, "a");

			if(f_trn){

				fprintf(f_trn,"\n\nrCFD_read_C2Cs");

				fprintf(f_trn,"\n\n   Read %d C2Cs from %s in %f seconds",

					Solver.total_number_of_C2Cs_read, File_Dict.C2C_filename,

					Solver.CPU_time[_clock_read_shift]);

				fclose(f_trn);
			}

			Message0("\n...post_shift_read ->  Read %d C2Cs from %s in %f seconds",

				Solver.total_number_of_C2Cs_read, File_Dict.C2C_filename, Solver.CPU_time[_clock_read_shift]);
		}
	
#endif
	}
	
	void post_run(void)
	{
#if RP_NODE

		post_update_clock(_clock_run);
		
        // Message & transcript
		if(myid == 0){

            FILE    *f_trn = fopen(File_Dict.Run_Transscript_filename, "a");

            if(f_trn){

                fprintf(f_trn,"\n\nrCFD_run");

                fprintf(f_trn,"\n\n   %d Runs @ global run counter %d",

                    Solver_Dict.number_of_runs, Solver.global_run_counter);

                fprintf(f_trn,"\n\n   ... global real world time %e and global compute time %e ...\n",

                    Solver_Dict.global_time_step * (double)Solver.global_run_counter, Solver.CPU_time[_clock_run]);

                fclose(f_trn);
            }

            Message("\n...rCFD_run -> global run counter %d, global time %e and global compute time %e\n",

                Solver.global_run_counter, Solver.global_time, Solver.CPU_time[_clock_run]);
        }

#endif
	}

	void post_run_shift(const int i_phase)
	{
#if RP_NODE
		
		post_update_clock(_clock_run_shift);

	    if(Solver_Dict.verbose){

			Message0("\n\npost_run_shift: global_run_counter %d, i_phase %d", Solver.global_run_counter, i_phase);
		}
#endif		
	}

	void post_run_swap(const int i_phase)
	{
#if RP_NODE
		
		post_update_clock(_clock_run_swap);
		
	    if(Solver_Dict.verbose){

			Message0("\n\npost_run_swap: global_run_counter %d, i_phase %d\n", Solver.global_run_counter, i_phase);	
		}
#endif
	}
	
	void post_run_balance(const int i_phase)
	{
#if RP_NODE
		
		post_update_clock(_clock_run_balance);

#if 1   // local vars

		int     i_data;
		
		FILE	*f_balance = NULL;

#endif
		
		if(myid == 0){

			loop_data{

				if( (Balance_Dict[i_phase][i_data].write_balance_to_file) &&
				
					((Solver.global_run_counter % Balance_Dict[i_phase][i_data].write_balance_to_file_interval) == 0)){

					// open file
					{
						if(Solver.balance_file_opened == 0){

							f_balance = fopen(File_Dict.Balance_filename, "w");

							Solver.balance_file_opened = 1;
						}
						else{
							f_balance = fopen(File_Dict.Balance_filename, "a");
						}
					}
					
					// write balance and close file
					if(f_balance){

						fprintf(f_balance, "%d, %d, %d, %e, %e\n", Solver.global_run_counter, i_phase, i_data,

							Balance[_i_balance].mass_integral_global, Balance[_i_balance].mass_integral_target_global);

						fclose(f_balance);
					}
				}
			}
		}
		
	    if(Solver_Dict.verbose){

			Message0("\n\npost_run_balance: global_run_counter %d, i_phase %d\n", Solver.global_run_counter, i_phase);	
		}
#endif
	}
	
	void post_free(void)
	{
#if RP_NODE

		post_update_clock(_clock_overall);

		/* Transcript and Message */
		if(myid == 0){
	
			FILE 	*f_trn = NULL;
			
			if(Solver_Dict.mode == preparation_mode){
				
				f_trn = fopen(File_Dict.Prep_Transscript_filename, "a" );
			}
			else{

				f_trn = fopen(File_Dict.Run_Transscript_filename, "a" );
			}

			if(f_trn){

				time_t      current_time = time(NULL);
				
				char        *c_time_string =  ctime(&current_time);
				
				if(Solver_Dict.mode == preparation_mode){
					
					fprintf(f_trn,"\n\nrCFD_prep ends @ %s", c_time_string);
				}
				else{

					fprintf(f_trn,"\n\nrCFD_run ends @ %s", c_time_string);
				}

				// write wall clock times
				if(Solver_Dict.profiling_on){
					
					fprintf(f_trn,"\n\nrCFD wall-clock time summary:");
					fprintf(f_trn,"\n");
					fprintf(f_trn,"\n    _clock_overall:    %e", Solver.CPU_time[_clock_overall]);
					fprintf(f_trn,"\n    _clock_init:           %e", Solver.CPU_time[_clock_init]);
					fprintf(f_trn,"\n    _clock_read:           %e", Solver.CPU_time[_clock_read]);
					fprintf(f_trn,"\n    _clock_read_shift:         %e", Solver.CPU_time[_clock_read_shift]);					
					fprintf(f_trn,"\n    _clock_run:            %e", Solver.CPU_time[_clock_run]);
					fprintf(f_trn,"\n    _clock_run_shift:          %e", Solver.CPU_time[_clock_run_shift]);
					fprintf(f_trn,"\n    _clock_run_swap:           %e", Solver.CPU_time[_clock_run_shift]);
					fprintf(f_trn,"\n    _clock_run_balance:        %e", Solver.CPU_time[_clock_run_shift]);
				}	

				fclose(f_trn);
			}

			Message0("\n\n...rCFD_free_all");
			
		}

#endif
	}
	
#endif