#ifndef RCFD_FREE
#define RCFD_FREE

#include "rCFD_types.h"
#include "rCFD_macros.h"

/* (C)  2021
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void free_rcfd(rCFD_type *rcfd)
    {
        free(rcfd->Report);

        free(rcfd->Parallel);

        free(rcfd->Solver_Dict);

        free(rcfd->File_Dict);

        free(rcfd->Rec_Dict);

        free(rcfd->Topo_Dict);

        free(rcfd->Solver);

        free(rcfd->Rec);

        free(rcfd->rCFD_UDF);

#if RP_NODE
        free(rcfd->Tracer_Dict);

        free(rcfd->Norm_Dict);

        rcfd->Phase_Dict    = NULL;

        rcfd->Data_Dict     = NULL;

        rcfd->Balance_Dict  = NULL;

        free(rcfd->Topo);

        free(rcfd->Tracer);

        free(rcfd->Norms);

        rcfd->C2Cs          = NULL;

        rcfd->Balance       = NULL;
#endif
        free(rcfd);
    }


    void free_all(rCFD_type *rcfd)
    {
#ifdef RCFD_LIB_ISLANDS
        free(rcfd->Rec->global_frame_of_island);

        free(rcfd->Rec->prev_global_frame_of_island);
#endif

        free_i_4d(rcfd->Rec->jumps);

        free(rcfd->Solver->timestep_width);

        //free(Solver->stopwatch); // do NOT free here but in post_free()!

        //free(Solver->accumulated_time); // do NOT free here but in post_free()!

#if RP_NODE
        int     i_phase, i_frame, i_data, i_node, i_cell, i_layer;

        free(rcfd->Tracer_Dict->random_walk);

        free(rcfd->Tracer_Dict->random_walk_velocity_ratio);

        if(rcfd->Topo->Cell != NULL){

            //loop_layers
            for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                free_r_2d(_C(i_layer).x);

                free(_C(i_layer).volume);

                free_r_2d(_C(i_layer).average_velocity);

                free_r_2d(_C(i_layer).crossing_time);

                free(_C(i_layer).hit_by_other_cell);

                free(_C(i_layer).island_id);

                free(_C(i_layer).weight_after_shift);

                free(_C(i_layer).weight_after_swap);

                free_r_3d(_C(i_layer).vof);

                free_r_2d(_C(i_layer).vof_changed);

                if(_C(i_layer).data != NULL){

                    //loop_phases
                    for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                        free_r_2d(_C(i_layer).data[i_phase]);
                    }

                    free(_C(i_layer).data);
                }

                if(_C(i_layer).data_shift != NULL){

                    //loop_phases
                    for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                        free_r_2d(_C(i_layer).data_shift[i_phase]);
                    }

                    free(_C(i_layer).data_shift);
                }

                if(_C(i_layer).data_swap != NULL){

                    //loop_phases
                    for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                        free_r_2d(_C(i_layer).data_swap[i_phase]);
                    }

                    free(_C(i_layer).data_swap);
                }

                free_r_3d(_C(i_layer).local_diff);

                free(_C(i_layer).drift_exchange);

                free(_C(i_layer).tmp);

                free_r_2d(_C(i_layer).user);

                free_r_3d(_C(i_layer).rec_user);

                free(_C(i_layer).marked);

                free(_C(i_layer).parent_cell);

                free(_C(i_layer).number_of_children);

                if(_C(i_layer).child_index != NULL){

                    //loop_cells
                    for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

                        free(_C(i_layer).child_index[i_cell]);
                    }

                    free(_C(i_layer).child_index);
                }
            }

            free(rcfd->Topo->Cell);
        }

        if(rcfd->Topo->Face != NULL){

            //loop_layers
            for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                free(_F(i_layer).c0);

                free(_F(i_layer).c1);

                free_r_2d(_F(i_layer).area);

                if(rcfd->Solver_Dict->data_drifting_on){

                    free_r_2d(_F(i_layer).local_drift_adaption);
                }
            }

            free(rcfd->Topo->Face);
        }

        free(rcfd->Topo_Dict->Cell_Dict);

        free(rcfd->Topo_Dict->Face_Dict);


        free(rcfd->Tracer->monitor_counter);

        free(rcfd->Tracer->number_of_shifts);

        if(rcfd->Tracer->shifts != NULL){

            //loop_phases
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                free(rcfd->Tracer->shifts[i_phase]);
            }

            free(rcfd->Tracer->shifts);
        }

        free(rcfd->Norms->norm);

        if(rcfd->C2Cs != NULL){

            int i_state;

            //loop_states
            for(i_state = 0; i_state < rcfd->Solver_Dict->number_of_states; i_state++){

                if(rcfd->C2Cs[i_state] != NULL){

                    //loop_phases
                    for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                        if(rcfd->C2Cs[i_state][i_phase] != NULL){

                            //loop_frames
                            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                                free(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts);

                                free(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_in);

                                free(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_out);

                                if(rcfd->C2Cs[i_state][i_phase][i_frame].shifts != NULL){

                                    //loop_layers
                                    for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                                        free(rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer]);
                                    }

                                    free(rcfd->C2Cs[i_state][i_phase][i_frame].shifts);
                                }

                                if(rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in != NULL){

                                    //loop_layers
                                    for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                                        free(rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[i_layer]);
                                    }

                                    free(rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in);
                                }

                                if(rcfd->C2Cs[i_state][i_phase][i_frame].shifts_out != NULL){

                                    //loop_layers
                                    for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                                        free(rcfd->C2Cs[i_state][i_phase][i_frame].shifts_out[i_layer]);
                                    }

                                    free(rcfd->C2Cs[i_state][i_phase][i_frame].shifts_out);
                                }

                                free_i_2d(rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets);

                                free_i_2d(rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets_in);

                                if(myid == 0){

                                    if(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_to_node_zero != NULL){

                                        //loop_layers
                                        for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                                            free(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_to_node_zero[i_layer]);
                                        }

                                        free(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_to_node_zero);
                                    }

                                    if(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_from_node_zero != NULL){

                                        //loop_layers
                                        for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                                            free(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_from_node_zero[i_layer]);
                                        }

                                        free(rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_from_node_zero);
                                    }

                                    if(rcfd->C2Cs[i_state][i_phase][i_frame].in2out != NULL){

                                        //loop_layers
                                        for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                                            if(rcfd->C2Cs[i_state][i_phase][i_frame].in2out[i_layer] != NULL){

                                                for(i_node = 0; i_node < (node_last + 1); i_node++){

                                                    free(rcfd->C2Cs[i_state][i_phase][i_frame].in2out[i_layer][i_node]);
                                                }

                                                free(rcfd->C2Cs[i_state][i_phase][i_frame].in2out[i_layer]);
                                            }
                                        }

                                        free(rcfd->C2Cs[i_state][i_phase][i_frame].in2out);
                                    }
                                }
                            }

                            free(rcfd->C2Cs[i_state][i_phase]);
                        }
                    }

                    free(rcfd->C2Cs[i_state]);
                }
            }

            free(rcfd->C2Cs);
        }

        if(rcfd->Balance != NULL){

            //loop_phases
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                if(rcfd->Balance[i_phase] != NULL){

                    //loop_data
                    for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                        free_r_2d(rcfd->Balance[i_phase][i_data].node2node_flux);

                        free_r_2d(rcfd->Balance[i_phase][i_data].node2node_data_flux);
                    }

                    free(rcfd->Balance[i_phase]);
                }
            }

            free(rcfd->Balance);
        }

        if(rcfd->Balance_Dict != NULL){

            //loop_phases
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                free(rcfd->Balance_Dict[i_phase]);
            }

            free(rcfd->Balance_Dict);
        }

        if(rcfd->Data_Dict != NULL){

            //loop_phases
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                if(rcfd->Data_Dict[i_phase] != NULL){

                    //loop_data
                    for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                        free(rcfd->Data_Dict[i_phase][i_data].drift_velocity);

                        free(rcfd->Data_Dict[i_phase][i_data].user);
                    }

                    free(rcfd->Data_Dict[i_phase]);
                }
            }

            free(rcfd->Data_Dict);
        }

        /* free last, because previously loop_data was needed */
        if(rcfd->Phase_Dict != NULL){

            //loop_phases
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                free(rcfd->Phase_Dict[i_phase].user);
            }

            free(rcfd->Phase_Dict);
        }
#endif
    }

#endif
