#ifndef RCFD_SHIFT
#define RCFD_SHIFT

#include "rCFD_post.h"
#include "rCFD_parallel.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void shift_read(rCFD_type* rcfd)
    {
#if RP_NODE

#if 1   // local vars

        int     i_state, i_phase, i_frame, i_shift, i_read, i_read_int, i_read_incoming, i_island, i_layer;

        int     C2C_index;

        int     *i_island_int, *i_island_incoming;

        int     total_number_of_C2Cs_read = 0;

        tmp_C2C_type    tmp_C2Cs;

#endif

        /* A. Allocate C2C's and local indices */
        {
#if RP_NODE

            /* global C2Cs [state, phase, frame] */
            {
                rcfd->C2Cs = (C2C_type***)malloc(rcfd->Solver_Dict->number_of_states * sizeof(C2C_type**));

                //loop_states
                for(i_state = 0; i_state < rcfd->Solver_Dict->number_of_states; i_state++){

                    rcfd->C2Cs[i_state] = (C2C_type**)malloc(rcfd->Solver_Dict->number_of_phases * sizeof(C2C_type*));

                    //loop_phases
                    for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                        rcfd->C2Cs[i_state][i_phase] = (C2C_type*)malloc(rcfd->Solver_Dict->number_of_frames * sizeof(C2C_type));

                        //loop_frames
                        for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                            /* init C2Cs structs */
                            rcfd->C2Cs[i_state][i_phase][i_frame].format = c0_n0_c1_n1_w0;

                            rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts =       (int*)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(int));
                            rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_in =    (int*)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(int));
                            rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_out =   (int*)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(int));

                            //loop_layers
                            for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                                rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts[i_layer] =        0;
                                rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_in[i_layer] =     0;
                                rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_out[i_layer] =    0;
                            }

                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts =       (C2C_shift_type**)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(C2C_shift_type*));
                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in =    (C2C_shift_type**)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(C2C_shift_type*));
                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts_out =   (C2C_shift_type**)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(C2C_shift_type*));

                            //loop_layers
                            for(i_layer = 0; i_layer < rcfd->Solver_Dict->number_of_layers; i_layer++){

                                rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer] =      NULL;
                                rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[i_layer] =   NULL;
                                rcfd->C2Cs[i_state][i_phase][i_frame].shifts_out[i_layer] =  NULL;
                            }

                            rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets    = malloc_i_2d(rcfd->Solver_Dict->number_of_layers, rcfd->Solver_Dict->number_of_islands+1);
                            rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets_in = malloc_i_2d(rcfd->Solver_Dict->number_of_layers, rcfd->Solver_Dict->number_of_islands+1);

                            memset(rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets[0],    0, rcfd->Solver_Dict->number_of_layers * (rcfd->Solver_Dict->number_of_islands+1) * sizeof(int));
                            memset(rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets_in[0], 0, rcfd->Solver_Dict->number_of_layers * (rcfd->Solver_Dict->number_of_islands+1) * sizeof(int));


                            /* following vars will be allocated in rCFD_parallel.h */

                            rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_to_node_zero = NULL;
                            rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_from_node_zero = NULL;
                            rcfd->C2Cs[i_state][i_phase][i_frame].in2out = NULL;
                        }
                    }
                }
            }

            /* local island counters */
            {
                i_island_int = (int*)malloc(rcfd->Solver_Dict->number_of_islands*sizeof(int));
                i_island_incoming = (int*)malloc(rcfd->Solver_Dict->number_of_islands*sizeof(int));
            }

#endif
        }

        /* B. Read files into tmp_shifts; on the fly analysis of number_of_shifts and island_offsets, write tmp_C2Cs into C2Cs */
        {
#if RP_NODE
            char    filename[40];
            FILE    *fi = NULL;
            int     i_tmp, c0, node0, c1, node1, my_island_id, i_layer;
            double  tmp, w0;

            i_layer = 0;

            //loop_states
            for(i_state = 0; i_state < rcfd->Solver_Dict->number_of_states; i_state++){

                //loop_phases
                for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                    /* try to open file[state][phase] */
                    {
                        sprintf(filename,"%s_%d_%d_%d", rcfd->File_Dict->C2C_filename, i_state, i_phase, myid);

                        fi = fopen(filename,"r");
                    }

                    /* read C2Cs per [state, phase, frame] */
                    if(fi){

                        //loop_frames
                        for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                            /* B.1. initializations per frame */
                            {
                                i_read = 0; i_read_int = 0; i_read_incoming = 0;

                                //loop_islands
                                for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

                                    i_island_int[i_island] = 0;
                                    i_island_incoming[i_island] = 0;
                                }
                            }

                            /* B.2. allocate tmp_C2Cs, read tmp_C2Cs, count indices */
                            {
                                fscanf(fi,"%d \n",&tmp_C2Cs.number_of_shifts);

                                /* in future, we might read this from file */
                                tmp_C2Cs.format = c0_n0_c1_n1_w0;

                                /* allocate tmp_C2Cs.shifts */
                                {
                                    tmp_C2Cs.shifts = (C2C_shift_type*)malloc(tmp_C2Cs.number_of_shifts * sizeof(C2C_shift_type));

                                    for(i_shift = 0; i_shift < tmp_C2Cs.number_of_shifts; i_shift++){

                                        tmp_C2Cs.shifts[i_shift].c0 =     -1;
                                        tmp_C2Cs.shifts[i_shift].node0 =  -1;
                                        tmp_C2Cs.shifts[i_shift].c1 =     -1;
                                        tmp_C2Cs.shifts[i_shift].node1 =  -1;
                                        tmp_C2Cs.shifts[i_shift].w0 =     0.0;
                                    }

                                    tmp_C2Cs.island_offsets =       (int*)malloc((rcfd->Solver_Dict->number_of_islands+1) * sizeof(int));
                                    tmp_C2Cs.island_offsets_in =    (int*)malloc((rcfd->Solver_Dict->number_of_islands+1) * sizeof(int));

                                    //loop_islands
                                    for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

                                        tmp_C2Cs.island_offsets[i_island] =     0;
                                        tmp_C2Cs.island_offsets_in[i_island] =  0;
                                    }

                                }

                                /* fill tmp_C2Cs and monitor indices */
                                for(i_shift = 0; i_shift < tmp_C2Cs.number_of_shifts; i_shift++){

                                    if((i_shift % rcfd->Solver_Dict->C2C_loading_reduction) == 0){

                                        if(tmp_C2Cs.format == c0_n0_c1_n1_w0){

                                            fscanf(fi,"%d %d %d %d %le\n", &c0, &node0, &c1, &node1, &w0);
                                        }

                                        tmp_C2Cs.shifts[i_read].c0 = c0;
                                        tmp_C2Cs.shifts[i_read].node0 = node0;
                                        tmp_C2Cs.shifts[i_read].c1 = c1;
                                        tmp_C2Cs.shifts[i_read].node1 = node1;
                                        tmp_C2Cs.shifts[i_read].w0 = w0;

                                        i_read++;

                                        my_island_id = _C(i_layer).island_id[c1];

                                        if(node0 == node1){

                                            i_read_int++;
                                            i_island_int[my_island_id]++;
                                        }
                                        else{

                                            i_read_incoming++;
                                            i_island_incoming[my_island_id]++;
                                        }
                                    }
                                    else{

                                        if(tmp_C2Cs.format == c0_n0_c1_n1_w0){

                                            fscanf(fi,"%d %d %d %d %le\n", &i_tmp, &i_tmp, &i_tmp, &i_tmp, &tmp);
                                        }
                                    }
                                }
                            }

                            /* B.3 set i_read_outgoing, set island indices */
                            {
                                tmp_C2Cs.island_offsets[0] =        0;
                                tmp_C2Cs.island_offsets_in[0] =     0;

                                //loop_islands
                                for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

                                    tmp_C2Cs.island_offsets[(i_island + 1)] =
                                        tmp_C2Cs.island_offsets[i_island] + i_island_int[i_island];

                                    tmp_C2Cs.island_offsets_in[(i_island + 1)] =
                                        tmp_C2Cs.island_offsets_in[i_island] + i_island_incoming[i_island];
                                }
                            }

                            /* B.4 fill tmp_C2Cs into C2Cs.shifts ... */
                            {
                                /* B.4.1. initializations per frame */
                                {
                                    //loop_islands
                                    for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

                                        i_island_int[i_island] = 0;
                                        i_island_incoming[i_island] = 0;
                                    }
                                }

                                /* B.4.2. C2C.numbers, allocate and init C2Cs.shifts/shifts_in */
                                {
                                    rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts[0] = i_read_int;

                                    rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0] = (C2C_shift_type*)malloc(i_read_int * sizeof(C2C_shift_type));

                                    for(i_shift = 0; i_shift < rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts[0]; i_shift++){

                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][i_shift].c0 =        -1;
                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][i_shift].node0 =     -1;
                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][i_shift].c1 =        -1;
                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][i_shift].node1 =     -1;
                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][i_shift].w0 =        0.0;
                                    }

                                    rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_in[0] = i_read_incoming;

                                    rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0] = (C2C_shift_type*)malloc(i_read_incoming * sizeof(C2C_shift_type));

                                    for(i_shift = 0; i_shift < rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_in[0]; i_shift++){

                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][i_shift].c0 =     -1;
                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][i_shift].node0 =  -1;
                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][i_shift].c1 =     -1;
                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][i_shift].node1 =  -1;
                                        rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][i_shift].w0 =     0.0;
                                    }

                                    total_number_of_C2Cs_read +=

                                        rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts[0] + rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_in[0];
                                }

                                /* B.4.3. fill C2Cs.shifts/shifts_in by tmp_C2Cs*/
                                {
                                    for(i_shift = 0; i_shift < tmp_C2Cs.number_of_shifts; i_shift++){

                                        c1 = tmp_C2Cs.shifts[i_shift].c1;

                                        my_island_id = _C(i_layer).island_id[c1];

                                        node0 = tmp_C2Cs.shifts[i_shift].node0;
                                        node1 = tmp_C2Cs.shifts[i_shift].node1;


                                        if(node0 == node1){

                                            C2C_index = tmp_C2Cs.island_offsets[my_island_id] + i_island_int[my_island_id];

                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][C2C_index].c0 =    tmp_C2Cs.shifts[i_shift].c0;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][C2C_index].node0 = tmp_C2Cs.shifts[i_shift].node0;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][C2C_index].c1 =    tmp_C2Cs.shifts[i_shift].c1;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][C2C_index].node1 = tmp_C2Cs.shifts[i_shift].node1;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[0][C2C_index].w0 =    tmp_C2Cs.shifts[i_shift].w0;

                                            i_island_int[my_island_id]++;
                                        }
                                        else{

                                            C2C_index = tmp_C2Cs.island_offsets_in[my_island_id] + i_island_incoming[my_island_id];

                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][C2C_index].c0 =     tmp_C2Cs.shifts[i_shift].c0;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][C2C_index].node0 =  tmp_C2Cs.shifts[i_shift].node0;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][C2C_index].c1 =     tmp_C2Cs.shifts[i_shift].c1;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][C2C_index].node1 =  tmp_C2Cs.shifts[i_shift].node1;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts_in[0][C2C_index].w0 =     tmp_C2Cs.shifts[i_shift].w0;

                                            i_island_incoming[my_island_id]++;
                                        }
                                    }

                                    rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets[0][0] = 0;
                                    rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets_in[0][0] = 0;

                                    //loop_islands
                                    for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

                                        rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets[0][(i_island + 1)] = tmp_C2Cs.island_offsets[(i_island + 1)];
                                        rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets_in[0][(i_island + 1)] = tmp_C2Cs.island_offsets_in[(i_island + 1)];
                                    }
                                }
                            }

                            /* B.5 free tmp_C2Cs stuff */
                            {
                                free(tmp_C2Cs.shifts);

                                free(tmp_C2Cs.island_offsets);
                                free(tmp_C2Cs.island_offsets_in);
                            }
                        }

                        fclose(fi);
                    }
                }
            }

#endif
        }

        /* C. Free locally vars */
        {
#if RP_NODE
            free(i_island_int);
            free(i_island_incoming);
#endif
        }

        /* D. Set-up C2Cs for upper layers */
        {
#if RP_NODE

            short   debug_this_code = 0;

            if(rcfd->Solver_Dict->number_of_layers > 1){

#if 1       /* local vars */

                int     i_layer, i_upper_shift;

                int     number_of_shifts, number_of_shifts_in_upper_layer, c0, c1, upper_c0, upper_c1;

                double  w0;
#endif

                //loop_states
                for(i_state = 0; i_state < rcfd->Solver_Dict->number_of_states; i_state++){

                    //loop_phases
                    for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                        //loop_frames
                        for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                            i_layer = 0;

                            while((i_layer + 1) < rcfd->Solver_Dict->number_of_layers){

                                /* D.1 fill shifts of (i_layer + 1) */
                                {
                                    /* TODO remove doublets */

                                    number_of_shifts = rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts[i_layer];

                                    number_of_shifts_in_upper_layer = 0;

                                    //loop_shifts
                                    for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                                        c0 = rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer][i_shift].c0;
                                        c1 = rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer][i_shift].c1;

                                        upper_c0 = _C(i_layer).parent_cell[c0];
                                        upper_c1 = _C(i_layer).parent_cell[c1];

                                        if(upper_c0 != upper_c1){

                                            number_of_shifts_in_upper_layer++;
                                        }
                                    }

                                    rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts[(i_layer + 1)] = number_of_shifts_in_upper_layer;

                                    /* TODO account for multiple islands */
                                    rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets[(i_layer + 1)][0] = 0;
                                    rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets[(i_layer + 1)][1] = number_of_shifts_in_upper_layer;

                                    rcfd->C2Cs[i_state][i_phase][i_frame].shifts[(i_layer + 1)] = (C2C_shift_type*)malloc(number_of_shifts_in_upper_layer * sizeof(C2C_shift_type));

                                    i_upper_shift = 0;

                                    //loop_shifts
                                    for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                                        c0 = rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer][i_shift].c0;
                                        c1 = rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer][i_shift].c1;

                                        upper_c0 = _C(i_layer).parent_cell[c0];
                                        upper_c1 = _C(i_layer).parent_cell[c1];

                                        w0 = rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer][i_shift].w0;

                                        if(upper_c0 != upper_c1){

                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[(i_layer + 1)][i_upper_shift].node0 = myid;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[(i_layer + 1)][i_upper_shift].c0 =    upper_c0;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[(i_layer + 1)][i_upper_shift].node1 = myid;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[(i_layer + 1)][i_upper_shift].c1 =    upper_c1;
                                            rcfd->C2Cs[i_state][i_phase][i_frame].shifts[(i_layer + 1)][i_upper_shift].w0 =    w0;

                                            i_upper_shift++;
                                        }
                                    }

                                    if((debug_this_code)&&(i_frame == 0)){

                                        report_debug(rcfd, RC_READ_DB, "[%d] D.2: i_layer %d, number_of_shifts %d/%d", myid, i_layer, number_of_shifts, number_of_shifts_in_upper_layer);
                                    }
                                }

                                i_layer++;
                            }
                        }
                    }
                }
            }
#endif
        }

        /* E. set up parallel C2C communication */
        {
#if RP_NODE
            if(rcfd->Solver_Dict->number_of_layers > 1){

                init_upper_layer_parallel_C2Cs(rcfd);
            }

            init_parallel_C2Cs(rcfd);
#endif
        }

        rcfd->Solver->total_number_of_C2Cs_read = PRF_GISUM1(total_number_of_C2Cs_read);
#endif
    }

    void shift_local_data(rCFD_type* rcfd, const int i_state, const int i_layer, const int i_phase, const int i_island, const int i_frame)
    {
#if RP_NODE

#if 1   // local vars

        int     i_shift, i_data;

        int     loop_offset0, loop_offset1, c0, c1;

        double  w0, data0;
#endif

        loop_offset0    = rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets[i_layer][i_island];
        loop_offset1    = rcfd->C2Cs[i_state][i_phase][i_frame].island_offsets[i_layer][(i_island + 1)];

        for(i_shift = loop_offset0; i_shift < loop_offset1; i_shift++){

            c0 = rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer][i_shift].c0;
            c1 = rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer][i_shift].c1;
            w0 = rcfd->C2Cs[i_state][i_phase][i_frame].shifts[i_layer][i_shift].w0;

            if(w0 > 0.0){

                //loop_data
                for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                    data0 = _C(i_layer).data[i_phase][c0][i_data];

                    _C(i_layer).data_shift[i_phase][c1][i_data] =

                        (w0 * data0 + _C(i_layer).weight_after_shift[c1] * _C(i_layer).data_shift[i_phase][c1][i_data])/

                        (w0 +  _C(i_layer).weight_after_shift[c1]);
                }

                _C(i_layer).weight_after_shift[c1] += w0;
            }
        }
#endif
    }

    void shift_data(rCFD_type* rcfd, const int i_phase)
    {
#if RP_NODE

        int i_state, i_layer, i_island, i_frame;

        i_state = rcfd->Solver->current_state;

        i_layer = rcfd->Solver->current_layer;

        i_frame = rcfd->Rec->global_frame;

        //loop_islands
        for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

#ifdef RCFD_LIB_ISLANDS

            i_frame = rcfd->Rec->global_frame_of_island[i_island];
#endif

            shift_local_data(rcfd, i_state, i_layer, i_phase, i_island, i_frame);

            parallel_shift_data(rcfd, i_state, i_layer, i_phase, i_island, i_frame);

            parallel_monitor_data_fluxes(rcfd, i_state, i_layer, i_phase, i_island, i_frame);
        }
#endif
    }

    void shift_fill(rCFD_type* rcfd, const int i_phase)
    {
#if RP_NODE

#if 1   // local vars
        int     i_layer, i_frame, i_face, i_data, i_cell;

        int     number_of_unhit_cells, number_of_fill_loops, c0, c1, c;
#endif

        i_layer = rcfd->Solver->current_layer;

        i_frame = rcfd->Rec->global_frame;

        number_of_unhit_cells = 1;

        number_of_fill_loops = 0;

        // fill holes with data_shift
        while((number_of_unhit_cells > 0) && (number_of_fill_loops < rcfd->Solver_Dict->max_fill_loops)){

            number_of_fill_loops++;

            /* fill holes by face swaps */
            //loop_int_faces
            for(i_face = 0; i_face < _FACE_DICT(i_layer).number_of_int_faces; i_face++){

                c0 = _F(i_layer).c0[i_face];

                c1 = _F(i_layer).c1[i_face];

                // swap c0, c1
                if((_C(i_layer).weight_after_shift[c0] > 0.)&&(_C(i_layer).weight_after_shift[c1] == 0.0)){

                    c = c0; c0 = c1; c1 = c;
                }

                if((_C(i_layer).weight_after_shift[c1] > 0.)&&(_C(i_layer).weight_after_shift[c0] == 0.0)){

                    // fill c0 with c1 data
                    //loop_data
                    for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                        _C(i_layer).data_swap[i_phase][c0][i_data] =

                            (_C(i_layer).weight_after_shift[c1] * _C(i_layer).data_shift[i_phase][c1][i_data] + _C(i_layer).weight_after_swap[c0] * _C(i_layer).data_swap[i_phase][c0][i_data]) /

                            (_C(i_layer).weight_after_shift[c1] + _C(i_layer).weight_after_swap[c0]);
                    }

                    _C(i_layer).weight_after_swap[c0] += _C(i_layer).weight_after_shift[c1];
                }
            }

            number_of_unhit_cells = 0;

            //loop_int_cells
            for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                if(_C(i_layer).weight_after_swap[i_cell] > 0.0){

                    //loop_data
                    for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                        _C(i_layer).data_shift[i_phase][i_cell][i_data] = _C(i_layer).data_swap[i_phase][i_cell][i_data];
                    }

                    _C(i_layer).weight_after_shift[i_cell] = _C(i_layer).weight_after_swap[i_cell];

                    _C(i_layer).weight_after_swap[i_cell] = 0.0;
                }

#ifdef RCFD_LIB_ISLANDS

                i_frame = rcfd->Rec->global_frame_of_island[_C(i_layer).island_id[i_cell]];
#endif

                if((_C(i_layer).weight_after_shift[i_cell] == 0.0) && (_C(i_layer).vof[i_frame][i_cell][i_phase] > 0.0)){

                    number_of_unhit_cells++;
                }

            }

        }

        // data = data_shift
        //loop_int_cells
        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

            //loop_data
            for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                _C(i_layer).data[i_phase][i_cell][i_data] = _C(i_layer).data_shift[i_phase][i_cell][i_data];
            }
        }

#endif
    }

#endif
