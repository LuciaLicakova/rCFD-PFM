#ifndef RCFD_RUN
#define RCFD_RUN

#include "rCFD_layer.h"
#include "rCFD_post.h"
#include "rCFD_balance.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void run_update_state(rCFD_type* rcfd)
    {
#if RP_NODE
        rcfd->Solver->current_state = 0;

        rcfd->Solver->upcoming_state = 0;
#endif // RP_NODE
    }

    void run_update_layer(rCFD_type* rcfd)
    {
        int     prev_layer;

        prev_layer = rcfd->Solver->current_layer;

        rcfd->Solver->current_layer = rcfd->rCFD_UDF->_user_set_layer(rcfd, rcfd->Solver->current_layer);

        if(rcfd->Solver->current_layer != prev_layer){

            layer_map_from_to(rcfd, prev_layer, rcfd->Solver->current_layer);
        }
    }

    void run_update_frame(rCFD_type* rcfd)
    {
        rcfd->Solver->stopwatch[code_run_update_frame] = clock();

#if 1   // local vars

        int     i_state, i_state2, i_layer, i_island, i_rec;

        int     i_rec_max;

#if RP_HOST

        double  rand_real;
#endif // RP_HOST

#endif

        i_state = rcfd->Solver->current_state;

        i_state2 = rcfd->Solver->upcoming_state;

        i_layer = rcfd->Solver->current_layer;

        rcfd->Rec->jumped_at_last_frame = 0;

        if(rcfd->Solver_Dict->number_of_islands == 1){
                        
            rcfd->Rec->prev_global_frame = rcfd->Rec->global_frame;
            
            if (rcfd->Rec->global_frame == (rcfd->Solver_Dict->number_of_frames - 1)){

                rcfd->Rec->jumped_at_last_frame = 1;
            }           
        }
        else{
            
            loop_islands{

                rcfd->Rec->prev_global_frame_of_island[i_island] = rcfd->Rec->global_frame_of_island[i_island];

                if (rcfd->Rec->global_frame_of_island[i_island] == (rcfd->Solver_Dict->number_of_frames - 1)){

                    rcfd->Rec->jumped_at_last_frame = 1;
                }
            }
        }    
        
        if(rcfd->Solver_Dict->recurrence_process_on){

#if RP_HOST
            // init rand. generator
#ifdef RCFD_STANDALONE
            if(myid == 0)
#endif
            {
                if(rcfd->Solver->global_run_counter == 0){

                    unsigned int seed = (unsigned int)time(0);

                    srand(seed);

                    Message("\n\nInitialized random generator with seed %u", seed);
                }
            }
#endif // RP_HOST

            i_rec_max = 1;

            for(i_rec = 0; i_rec < i_layer; i_rec++){

                i_rec_max *= 2;
            }

            for(i_rec = 0; i_rec < i_rec_max; i_rec++){

                if(rcfd->Rec->frame_in_sequence < rcfd->Rec->sequence_length){

                    rcfd->Rec->frame_in_sequence++;

                    /* set next frame (within sequence) */
                    if(rcfd->Solver_Dict->number_of_islands == 1){
                        
                        if(rcfd->Rec->global_frame < (rcfd->Solver_Dict->number_of_frames - 1)){

                            rcfd->Rec->global_frame++;
                        }
                        else{

                            rcfd->Rec->global_frame = rcfd->Rec->jumps[i_state][i_state2][0][(rcfd->Solver_Dict->number_of_frames-1)];
                        }
                    }
                    else{
                        
                        loop_islands{
                            
                            if(rcfd->Rec->global_frame_of_island[i_island] < (rcfd->Solver_Dict->number_of_frames - 1)){

                                rcfd->Rec->global_frame_of_island[i_island]++;
                            }
                            else{

                                rcfd->Rec->global_frame_of_island[i_island] = rcfd->Rec->jumps[i_state][i_state2][i_island][(rcfd->Solver_Dict->number_of_frames-1)];
                            }
                        }
                    }
                }
                else{ /* new rCFD_seq */

                    rcfd->Rec->frame_in_sequence = 0;
#if RP_HOST
#ifdef RCFD_STANDALONE
                    if(myid == 0)
#endif // RCFD_STANDALONE
                    {
                        rand_real = (double)rand()/(double)RAND_MAX;

                        rcfd->Rec->sequence_length = rcfd->Rec_Dict->min_seq_length + (int)(rand_real*(double)(rcfd->Rec_Dict->max_seq_length - rcfd->Rec_Dict->min_seq_length));
                    }
#endif // RP_HOST
                    host_to_node_int_1(rcfd->Rec->sequence_length);


                    /* set next frame (new sequence) */
                    if(rcfd->Solver_Dict->number_of_islands == 1){

                        rcfd->Rec->global_frame = rcfd->Rec->jumps[i_state][i_state2][0][rcfd->Rec->global_frame];
                    }
                    else{
                        loop_islands{

                            rcfd->Rec->global_frame_of_island[i_island] = rcfd->Rec->jumps[i_state][i_state2][i_island][rcfd->Rec->global_frame_of_island[i_island]];
                        }
                    }
                }
            }
        }
        else{

            if(rcfd->Solver_Dict->number_of_islands == 1){

                rcfd->Rec->global_frame = 0;
            }
            else{

                loop_islands{

                    rcfd->Rec->global_frame_of_island[i_island] = 0;
                }
            }
        }

        /* eventually, redistribute data on stitched vof fields */
        if(rcfd->Rec_Dict->adapt_vof_stitching_on){
#if RP_NODE
            layer_map_data_to_new_vof(rcfd);
#endif // RP_NODE
        }

        post_run_update_frame(rcfd);
    }

    void run_update_balance(rCFD_type* rcfd)
    {
#if RP_NODE
        int     i_layer, i_phase;

        i_layer = rcfd->Solver->current_layer;

        loop_phases{

            balance_init_source(rcfd, i_layer, i_phase);
        }
#endif
    }

    void run_init_loop_phases(rCFD_type* rcfd, const int i_phase)
    {
    #if RP_NODE

    #if 1   // local vars

        int     i_layer, i_cell, i_data;

    #endif

        i_layer = rcfd->Solver->current_layer;

        // init _C.weight_after_shift/swap and _C.data_shift/swap
        loop_cells{

            _C.weight_after_shift[i_cell] =  0.0;
            _C.weight_after_swap[i_cell] =   0.0;


            loop_data{

                _C.data_shift[_i_data] = 0.0;
                _C.data_swap[_i_data] =  0.0;
            }
        }

        // init balance terms
        {
            balance_init_cross_partition_fluxes(rcfd, i_layer, i_phase);
        }

    #endif
    }

#endif
