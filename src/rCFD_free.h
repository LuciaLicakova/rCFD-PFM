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

            loop_layers{

                free_r_2d(_C.x);

                free(_C.volume);

                free(_C.grid_spacing);

                free(_C.x_min_node);
                free(_C.x_max_node);
                free(_C.x_min_global);
                free(_C.x_max_global);

                free(_C.number_of_nb_cells);
                free(_C.number_of_nnb_cells);

                loop_cells{

                    free(_C.nb_cell[i_cell]);
                    free(_C.nnb_cell[i_cell]);
                }

                free(_C.nb_cell);
                free(_C.nnb_cell);

                free_r_2d(_C.average_velocity);

                free_r_2d(_C.crossing_time);

                free(_C.hit_by_other_cell);

                free(_C.island_id);

                free(_C.weight_after_shift);

                free(_C.weight_after_swap);

                free_r_3d(_C.vof);

                free_r_2d(_C.vof_changed);

                if(_C.data != NULL){

                    loop_phases{

                        if(_C.data[i_phase] != NULL){

                            loop_cells{

                                free(_C.data[i_phase][i_cell]);
                            }

                            free(_C.data[i_phase]);
                        }
                    }

                    free(_C.data);
                }

                if(_C.data_shift != NULL){

                    loop_phases{

                        if(_C.data_shift[i_phase] != NULL){

                            loop_cells{

                                free(_C.data_shift[i_phase][i_cell]);
                            }

                            free(_C.data_shift[i_phase]);
                        }
                    }

                    free(_C.data_shift);
                }

                if(_C.data_swap != NULL){

                    loop_phases{

                        if(_C.data_swap[i_phase] != NULL){

                            loop_cells{

                                free(_C.data_swap[i_phase][i_cell]);
                            }

                            free(_C.data_swap[i_phase]);
                        }
                    }

                    free(_C.data_swap);
                }

                free_r_3d(_C.local_diff);

                free(_C.drift_exchange);

                free_r_3d(_C.cal_cfd);

                free(_C.tmp);

                free_r_2d(_C.user);

                free_r_3d(_C.rec_user);

                free(_C.marked);

                free(_C.parent_cell);

                free(_C.number_of_children);

                if(_C.child_index != NULL){

                    loop_cells{

                        free(_C.child_index[i_cell]);
                    }

                    free(_C.child_index);
                }
            }

            free(rcfd->Topo->Cell);
        }

        if(rcfd->Topo->Face != NULL){

            loop_layers{

                free(_F.c0);

                free(_F.c1);

                free_r_2d(_F.area);

                if(rcfd->Solver_Dict->data_drifting_on){

                    free_r_2d(_F.local_drift_adaption);
                }
            }

            free(rcfd->Topo->Face);
        }

        free(rcfd->Topo_Dict->Cell_Dict);

        free(rcfd->Topo_Dict->Face_Dict);


        free(rcfd->Tracer->monitor_counter);

        free(rcfd->Tracer->number_of_shifts);

        if(rcfd->Tracer->shifts != NULL){

            loop_phases{

                free(rcfd->Tracer->shifts[i_phase]);
            }

            free(rcfd->Tracer->shifts);
        }

        free(rcfd->Norms->norm);

        if(rcfd->C2Cs != NULL){

            int i_state;

            loop_states{

                if(rcfd->C2Cs[i_state] != NULL){

                    loop_phases{

                        if(rcfd->C2Cs[i_state][i_phase] != NULL){

                            loop_frames{

                                free(rcfd->C2Cs[_i_C2C].number_of_shifts);

                                free(rcfd->C2Cs[_i_C2C].number_of_shifts_in);

                                free(rcfd->C2Cs[_i_C2C].number_of_shifts_out);

                                if(rcfd->C2Cs[_i_C2C].shifts != NULL){

                                    loop_layers{

                                        free(rcfd->C2Cs[_i_C2C].shifts[i_layer]);
                                    }

                                    free(rcfd->C2Cs[_i_C2C].shifts);
                                }

                                if(rcfd->C2Cs[_i_C2C].shifts_in != NULL){

                                    loop_layers{

                                        free(rcfd->C2Cs[_i_C2C].shifts_in[i_layer]);
                                    }

                                    free(rcfd->C2Cs[_i_C2C].shifts_in);
                                }

                                if(rcfd->C2Cs[_i_C2C].shifts_out != NULL){

                                    loop_layers{

                                        free(rcfd->C2Cs[_i_C2C].shifts_out[i_layer]);
                                    }

                                    free(rcfd->C2Cs[_i_C2C].shifts_out);
                                }

                                free_i_2d(rcfd->C2Cs[_i_C2C].island_offsets);

                                free_i_2d(rcfd->C2Cs[_i_C2C].island_offsets_in);

                                if(myid == 0){

                                    if(rcfd->C2Cs[_i_C2C].number_of_shifts_to_node_zero != NULL){

                                        loop_layers{

                                            free(rcfd->C2Cs[_i_C2C].number_of_shifts_to_node_zero[i_layer]);
                                        }

                                        free(rcfd->C2Cs[_i_C2C].number_of_shifts_to_node_zero);
                                    }

                                    if(rcfd->C2Cs[_i_C2C].number_of_shifts_from_node_zero != NULL){

                                        loop_layers{

                                            free(rcfd->C2Cs[_i_C2C].number_of_shifts_from_node_zero[i_layer]);
                                        }

                                        free(rcfd->C2Cs[_i_C2C].number_of_shifts_from_node_zero);
                                    }

                                    if(rcfd->C2Cs[_i_C2C].in2out != NULL){

                                        loop_layers{

                                            if(rcfd->C2Cs[_i_C2C].in2out[i_layer] != NULL){

                                                for(i_node = 0; i_node < (node_last + 1); i_node++){

                                                    free(rcfd->C2Cs[_i_C2C].in2out[i_layer][i_node]);
                                                }

                                                free(rcfd->C2Cs[_i_C2C].in2out[i_layer]);
                                            }
                                        }

                                        free(rcfd->C2Cs[_i_C2C].in2out);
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

            loop_phases{

                if(rcfd->Balance[i_phase] != NULL){

                    loop_data{

                        free_r_2d(rcfd->Balance[i_phase][i_data].node2node_flux);

                        free_r_2d(rcfd->Balance[i_phase][i_data].node2node_data_flux);
                    }

                    free(rcfd->Balance[i_phase]);
                }
            }

            free(rcfd->Balance);
        }

        if(rcfd->Balance_Dict != NULL){

            loop_phases{

                free(rcfd->Balance_Dict[i_phase]);
            }

            free(rcfd->Balance_Dict);
        }

        if(rcfd->Data_Dict != NULL){

            loop_phases{

                if(rcfd->Data_Dict[i_phase] != NULL){

                    loop_data{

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

            loop_phases{

                free(rcfd->Phase_Dict[i_phase].user);
            }

            free(rcfd->Phase_Dict);
        }
#endif
    }

#endif
