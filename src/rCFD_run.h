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

    void run_update_state(void)
    {
#if RP_NODE
        Solver.current_state = 0;

        Solver.upcoming_state = 0;
#endif
    }

    void run_update_layer(void)
    {
        int     prev_layer;

        prev_layer = Solver.current_layer;

        Solver.current_layer = rCFD_UDF._user_set_layer(Solver.current_layer);

        if(Solver.current_layer != prev_layer){

            layer_map_from_to(prev_layer, Solver.current_layer);
        }
    }

    void run_update_frame(void)
    {
        Solver.stopwatch[code_run_update_frame] = clock();

#if 1   // local vars

        int     i_state, i_state2, i_layer, i_island, i_rec;

        int     i_rec_max;

#if RP_HOST

        double  rand_real;
#endif

#endif

        i_state = Solver.current_state;

        i_state2 = Solver.upcoming_state;

        i_layer = Solver.current_layer;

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

                Message("\n\nInitialized random generator with seed %u", seed);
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
            layer_map_data_to_new_vof();
#endif
        }

        post_run_update_frame();
    }

    void run_update_balance(void)
    {
#if RP_NODE
        int     i_layer, i_phase;

        i_layer = Solver.current_layer;

        loop_phases{

            balance_init_source(i_layer, i_phase);
        }
#endif
    }

    void run_init_loop_phases(const int i_phase)
    {
    #if RP_NODE

    #if 1   // local vars

        int     i_layer, i_cell, i_data;

    #endif

        i_layer = Solver.current_layer;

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
            balance_init_cross_partition_fluxes(i_layer, i_phase);
        }

    #endif
    }

#endif
