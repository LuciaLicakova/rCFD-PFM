#ifndef RCFD_RUN
#define RCFD_RUN

#include "rCFD_layer.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

	void run_update_state(void)
	{
#if RP_NODE
		Solver.current_state = 0;
		
		Solver.upcoming_state = 0;
#endif
	}
	
	void run_update_layer(void)
	{
#if RP_NODE
		int		prev_layer;
		
		prev_layer = Solver.current_layer;

		Solver.current_layer = rCFD_UDF._rCFD_user_set_layer(Solver.current_layer);

		if(Solver.current_layer != prev_layer){

			rCFD_map_from_to_layer(prev_layer, Solver.current_layer);
			
			// layer_map_from_to(prev_layer, Solver.current_layer);
		}
#endif
	}

	void run_update_frame(void)
	{
		Solver.clock[_clock_run_update_frame] = clock();
	
		int i_state, i_state2;
		
		i_state = Solver.current_state;
		
		i_state2 = Solver.upcoming_state;
		
		Rec.jumped_at_last_frame = 0;

		loop_islands{

			Rec.prev_global_frame[i_island] = Rec.global_frame[i_island];

			if (Rec.global_frame[i_island] == (Solver_Dict.number_of_frames - 1)){

				Rec.jumped_at_last_frame = 1;
			}
		}

		if(Solver_Dict.recurrence_process_on){

#if RP_HOST     // init rand. generator

			if(Solver.global_run_counter == 0){

				unsigned int seed = (unsigned int)time(0);
				
				srand(seed);
			}
#endif

			i_rec_max = 1;

			for(i_rec = 0; i_rec < i_layer; i_rec++){

				i_rec_max *= 2;
			}

			for(i_rec = 0; i_rec < i_rec_max; i_rec++){

				if(Rec.frame_in_sequence < Rec.sequence_length){

					Rec.frame_in_sequence++;

					/* set next frame (within sequence) */
					loop_islands{

						if(Rec.global_frame[i_island] < (Solver_Dict.number_of_frames - 1)){

							Rec.global_frame[i_island]++;
						}
						else{

							Rec.global_frame[i_island] = Rec.jumps[i_state][i_state2][i_island][(Solver_Dict.number_of_frames-1)];
						}
					}
				}
				else{ /* new rCFD_seq */

					Rec.frame_in_sequence = 0;
#if RP_HOST
					rand_real = (double)rand()/(double)RAND_MAX;

					Rec.sequence_length = Rec_Dict.min_seq_length + (int)(rand_real*(double)(Rec_Dict.max_seq_length - Rec_Dict.min_seq_length));
#endif
					host_to_node_int_1(Rec.sequence_length);

					/* set next frame (new sequence) */
					loop_islands{

						Rec.global_frame[i_island] = Rec.jumps[i_state][i_state2][i_island][Rec.global_frame[i_island]];
					}
				}
			}
		}
		else{

			loop_islands{

				Rec.global_frame[i_island] = 0;
			}
		}

		/* eventually, redistribute data on stitched vof fields */
		if(Rec_Dict.adapt_vof_stitching_on){

#if RP_NODE
			if((Solver.global_run_counter > 0) && ((Rec.frame_in_sequence == 0) || (Rec.jumped_at_last_frame))){

				loop_phases{

					/* calc. _C.vof_changed */
					{
						loop_cells{     // all cells, because of subsequent face loop

							i_frame = Rec.global_frame[_C.island_id[i_cell]];

							i_frame_prev = Rec.prev_global_frame[_C.island_id[i_cell]];

							_C.vof_changed[i_phase][i_cell] = _C.vof[i_frame][i_cell][i_phase] - _C.vof[i_frame_prev][i_cell][i_phase];
						}
					}

					loop_data{

						/* sum up data before/after stitching */
						{
							data_before_stitching = 0.0;

							data_after_stitching = 0.0;

							loop_int_cells{

								i_frame_prev = Rec.prev_global_frame[_C.island_id[i_cell]];

								i_frame = Rec.global_frame[_C.island_id[i_cell]];

								data_before_stitching += _C.data[i_phase][i_cell][i_data] *

									_C.vof[i_frame_prev][i_cell][i_phase] * _C.volume[i_cell] * Phase_Dict[i_phase].density;

								data_after_stitching += _C.data[i_phase][i_cell][i_data] *

									_C.vof[i_frame][i_cell][i_phase] * _C.volume[i_cell] * Phase_Dict[i_phase].density;
							}

							data_before_stitching = PRF_GRSUM1(data_before_stitching);

							data_after_stitching = PRF_GRSUM1(data_after_stitching);

							Message0("\nDEBUG sequence stitching data before/after initial vof patch: %e/%e\n", data_before_stitching, data_after_stitching);
						}

						/* if data gain, reduce data in vof_gaining cells */
						if(data_after_stitching > data_before_stitching){

							/* calc available data change */
							{
								available_data_change = 0.0;

								loop_int_cells{

									if(_C.vof_changed[i_phase][i_cell] > 0.0){

										available_data_change += _C.data[_i_data] *

											_C.vof_changed[i_phase][i_cell] * _C.volume[i_cell] * Phase_Dict[i_phase].density;
									}
								}

								available_data_change = PRF_GRSUM1(available_data_change);

								//Message0("\nDEBUG sequence stitching available change for mass GAIN %e\n", available_data_change);
							}

							/* adapt data */
							{
								if(available_data_change > 0.0){

									relax_adaption =  (data_after_stitching - data_before_stitching) / available_data_change;

									if(relax_adaption > 1.0){

										relax_adaption = 1.0;
									}

									loop_int_cells{

										i_frame = Rec.global_frame[_C.island_id[i_cell]];

										if(_C.vof_changed[i_phase][i_cell] > 0.0){

											_C.data[_i_data] *= 1.0 + relax_adaption *((_C.vof[_i_vof] - _C.vof_changed[i_phase][i_cell]) / _C.vof[_i_vof] - 1.0);
										}
									}
								}
							}

							/* calc. mixing_after_adaption */
							{
								data_after_stitching = 0.0;

								i_frame = Rec.global_frame[_C.island_id[i_cell]];

								loop_int_cells{

									data_after_stitching += _C.data[i_phase][i_cell][i_data] *

										_C.vof[i_frame][i_cell][i_phase] * _C.volume[i_cell] * Phase_Dict[i_phase].density;
								}

								data_after_stitching = PRF_GRSUM1(data_after_stitching);

								//Message0("\nDEBUG sequence stitching GAIN mixing mass corrected %e/%e\n", data_before_stitching, data_after_stitching);
							}
						}

						/* if data loss, increase data in vof_gaining cells by neighboring data values */
						else if(data_after_stitching < (1.0 - Balance_Dict[i_phase][i_data].accuracy_level) * data_before_stitching){

							/* allocate  min/max of neighbors */
							{

								data_min_of_neighbors = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));

								data_max_of_neighbors = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));
							}

							i_adapt = 0;

							while((i_adapt < Rec_Dict.number_of_adapt_vof_loops) &&

									(fabs(data_after_stitching - data_before_stitching) >

									Balance_Dict[i_phase][i_data].accuracy_level * data_before_stitching)){

								/* calc. min/max of neighbors */
								{
									loop_cells{

										data_min_of_neighbors[i_cell] = 1.0e10;

										data_max_of_neighbors[i_cell] = -1.0e10;
									}

									loop_faces{

										c0 = _F.c0[i_face];

										c1 = _F.c1[i_face];

										if(_C.data[_c1_data] > _C.data[_c0_data]){

											if(_C.data[_c1_data] > data_max_of_neighbors[c0]){

												data_max_of_neighbors[c0] = _C.data[_c1_data];
											}

											if(_C.data[_c0_data] < data_min_of_neighbors[c1]){

												data_min_of_neighbors[c1] = _C.data[_c0_data];
											}
										}
										else if(_C.data[_c1_data] < _C.data[_c0_data]){

											if(_C.data[_c0_data] > data_max_of_neighbors[c1]){

												data_max_of_neighbors[c1] = _C.data[_c0_data];
											}

											if(_C.data[_c1_data] < data_min_of_neighbors[c0]){

												data_min_of_neighbors[c0] = _C.data[_c1_data];
											}
										}
										else{

											if(_C.data[_c0_data] > data_max_of_neighbors[c1]){

												data_max_of_neighbors[c1] = _C.data[_c0_data];
											}
											else if(_C.data[_c0_data] < data_min_of_neighbors[c1]){

												data_min_of_neighbors[c1] = _C.data[_c0_data];
											}

											if(_C.data[_c1_data] > data_max_of_neighbors[c0]){

												data_max_of_neighbors[c0] = _C.data[_c1_data];
											}
											else if(_C.data[_c1_data] < data_min_of_neighbors[c0]){

												data_min_of_neighbors[c0] = _C.data[_c1_data];
											}
										}
									}
								}

								/* calc available change */
								{
									available_data_change = 0.0;

									loop_int_cells{

										i_frame = Rec.global_frame[_C.island_id[i_cell]];

										if(_C.vof_changed[i_phase][i_cell] > 0.0){

											if(data_after_stitching < data_before_stitching){

												available_data_change += (data_max_of_neighbors[i_cell] - _C.data[_i_data]) *

													_C.vof[_i_vof] * _C.volume[i_cell] * Phase_Dict[i_phase].density;
											}
										}
									}

									available_data_change = PRF_GRSUM1(available_data_change);

									//Message0("\nDEBUG sequence stitching available change %e\n", available_data_change);
								}

								/* adapt data */
								{
									if(available_data_change > 0.0){

										relax_adaption =  fabs(data_before_stitching - data_after_stitching) / available_data_change;

										if(relax_adaption > 1.0){

											relax_adaption = 1.0;
										}

										loop_int_cells{

											if(_C.vof_changed[i_phase][i_cell] > 0.0){

												if(data_after_stitching < data_before_stitching){

													_C.data[_i_data] = _C.data[_i_data] + relax_adaption * (data_max_of_neighbors[i_cell] - _C.data[_i_data]);
												}
											}
										}

									}
								}

								/* calc. mixing_after_stitching */
								{
									data_after_stitching = 0.0;

									i_frame = Rec.global_frame[_C.island_id[i_cell]];

									loop_int_cells{

										data_after_stitching += _C.data[i_phase][i_cell][i_data] *

											_C.vof[i_frame][i_cell][i_phase] * _C.volume[i_cell] * Phase_Dict[i_phase].density;
									}

									data_after_stitching = PRF_GRSUM1(data_after_stitching);

									//Message0("\nDEBUG sequence stitching mixing mass before/after corrected %e/%e\n", data_before_stitching, data_after_stitching);
								}

								i_adapt ++;
							}

							/* free local vars */
							{

								free(data_min_of_neighbors);

								free(data_max_of_neighbors);
							}
						}

						/* node-0 checks for warnings & message */
						if(myid == 0){

							if( fabs(data_after_stitching - data_before_stitching) >

								Balance_Dict[i_phase][i_data].accuracy_level * data_before_stitching){

								i_warn_next_frame_1 ++;

								if(Solver_Dict.verbose){

									Message0("\n\nWARNING Next Frame: vof patch beyond accuracy level !");
								}
							}
							else if(Solver_Dict.verbose){

								Message0("\n\nNext Frame: vof patch within accuracy level");
							}
						}
					}
				}
			}
#endif
		}

		post_run_update_frame();

#if 0		
		
		/* eventually, node-0 writes current frames into rec_frames.out monitor file */
		if((Rec_Dict.monitor_rec_frames_on) && (myid == 0)){

#if RP_NODE
			if(Solver.rec_frames_monitor_file_opened == 0){

				f_out = fopen(File_Dict.Rec_Frames_filename, "w");

				Solver.rec_frames_monitor_file_opened = 1;
			}
			else{

				f_out = fopen(File_Dict.Rec_Frames_filename, "a");
			}

			if(f_out){

				loop_islands{

					fprintf(f_out, "%d ", Rec.global_frame[i_island]);
				}

				fprintf(f_out, "\n");

				fclose(f_out);
			}
#endif
		}

		if(Solver_Dict.verbose){

			Message0("\n\nNext Frame: i_run %d, i_frame[0] %d", i_run, Rec.global_frame[0]);
		}
		
#endif		
	}

	void run_init_loop_phases(void)
	{
	#if RP_NODE

	#if 1
		int		i_cell;
		
	#endif

		// init _C.weight_after_shift/swap and _C.data_shift/swap
		loop_cells{

			_C.weight_after_shift[i_cell] =  0.0;
			_C.weight_after_swap[i_cell] =   0.0;


			loop_data{

				_C.data_shift[_i_data] = 0.0;
				_C.data_swap[_i_data] =  0.0;
			}
		}

		// init balance sources/cross_part_fluxes
		{
			balance_init_source(i_layer, i_phase);
			
			if(Balance_Dict.type = per_partition_balancing){
				
				balance_init_cross_partition_fluxes(i_layer, i_phase);
			}
		}

	#endif
	}

#endif