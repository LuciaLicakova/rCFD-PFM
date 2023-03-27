/* (C) 2023
    Daniel Queteschiner
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

#ifndef RCFD_FLUENT_H
#define RCFD_FLUENT_H

#include "udf.h"
#include "rCFD_globals.h"

    typedef struct  Fluent_Topo_struct
    {
        int     *global_cell_thread_id;

        int     **global_cell_id;

    } Fluent_Topo_type;


    void fluent_init_topo()
    {
#if RP_NODE

#if 1   // local vars

        int     i_thread, i_fluent_cell, i_cell_int, i_cell_ext;

        int     max_fluent_cell_threads_id, number_of_fluent_cell_threads, max_fluent_cell_id, number_of_int_cells;

        Domain  *d = Get_Domain(1);

        Thread  *fluent_cell_thread = NULL;

#endif
        Fluent_Topo = (Fluent_Topo_type*)malloc(sizeof(Fluent_Topo_type));

        // get max_fluent_cell_threads_id, set Fluent_Topo->global_cell_thread_id
        {
            max_fluent_cell_threads_id = -1;

            number_of_fluent_cell_threads = 0;

            thread_loop_c(fluent_cell_thread, d){if(FLUID_CELL_THREAD_P(fluent_cell_thread)){

                if(max_fluent_cell_threads_id < THREAD_ID(fluent_cell_thread)){

                    max_fluent_cell_threads_id = THREAD_ID(fluent_cell_thread);
                }

                number_of_fluent_cell_threads ++;

            }}

            Fluent_Topo->global_cell_thread_id = (int*)malloc((max_fluent_cell_threads_id + 1) * sizeof(int));

            i_thread = 0;

            thread_loop_c(fluent_cell_thread, d){if(FLUID_CELL_THREAD_P(fluent_cell_thread)){

                Fluent_Topo->global_cell_thread_id[THREAD_ID(fluent_cell_thread)] = i_thread;

                i_thread ++;

            }}
        }

        // get number of int. cells and max. of i_fluent_cell, set Fluent_Topo->global_cell_id
        {
            number_of_int_cells = 0;

            max_fluent_cell_id = -1;

            thread_loop_c(fluent_cell_thread, d){if(FLUID_CELL_THREAD_P(fluent_cell_thread)){

                begin_c_loop_all(i_fluent_cell, fluent_cell_thread){

                    if(C_PART(i_fluent_cell, fluent_cell_thread) == myid){

                        number_of_int_cells ++;
                    }

                    if(max_fluent_cell_id < i_fluent_cell){

                        max_fluent_cell_id = i_fluent_cell;
                    }

                }end_c_loop_all(i_fluent_cell, fluent_cell_thread)

            }}

            {
#if 0
                Fluent_Topo->global_cell_id = malloc_i_2d(number_of_fluent_cell_threads, (max_fluent_cell_id + 1));
#else
                int n = 0;

                int *data = (int*)malloc(sizeof(int) * number_of_fluent_cell_threads * (max_fluent_cell_id + 1));

                Fluent_Topo->global_cell_id = (int**)malloc(sizeof(int*) * number_of_fluent_cell_threads);

                for(i_thread = 0; i_thread < number_of_fluent_cell_threads; ++i_thread){

                    Fluent_Topo->global_cell_id[i_thread] = &data[n];

                    n += (max_fluent_cell_id + 1);
                }
#endif
            }

            i_cell_int = 0;

            i_cell_ext = 0;

            thread_loop_c(fluent_cell_thread, d){if(FLUID_CELL_THREAD_P(fluent_cell_thread)){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(fluent_cell_thread)];

                begin_c_loop_all(i_fluent_cell, fluent_cell_thread){

                    if(C_PART(i_fluent_cell, fluent_cell_thread) == myid){

                        Fluent_Topo->global_cell_id[i_thread][i_fluent_cell] = i_cell_int;

                        i_cell_int++;
                    }
                    else{

                        Fluent_Topo->global_cell_id[i_thread][i_fluent_cell] = number_of_int_cells + i_cell_ext;

                        i_cell_ext++;
                    }

                }end_c_loop_all(i_fluent_cell, fluent_cell_thread)

            }}

        }
#endif // RP_NODE
    }


    void fluent_free_topo()
    {
#if RP_NODE
        if(Fluent_Topo){

            free(Fluent_Topo->global_cell_thread_id);

            if(Fluent_Topo->global_cell_id){

                free(Fluent_Topo->global_cell_id[0]);

                free(Fluent_Topo->global_cell_id);
            }

            free(Fluent_Topo);
        }
#endif
    }

#endif // RCFD_FLUENT_H
