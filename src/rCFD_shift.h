#ifndef RCFD_SHIFT
#define RCFD_SHIFT

#include "rCFD_post.h"
#include "rCFD_parallel.h"
#include "rCFD_utilities.h"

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

        int     i_state, i_phase, i_frame, i_shift, i_read, i_read_int, i_read_incoming, i_island;

        int     C2C_index;

        int     *i_island_int, *i_island_incoming;

        int     total_number_of_C2Cs_read = 0;

        tmp_C2C_type    tmp_C2Cs;

#endif

        /* A. Allocate local indices */
        {
#if RP_NODE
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

        // parallel mapping to corona
        //loop_data
        for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

            parallel_communicate_data(rcfd, i_layer, i_phase, i_data, map_host_format);
        }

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

        if(rcfd->Solver_Dict->shifts_from_displacement_fields_on)   // waterproof C2C patterns
            number_of_unhit_cells = 0;
        else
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
#endif // RCFD_LIB_ISLANDS

                if((_C(i_layer).weight_after_shift[i_cell] == 0.0) && (_C(i_layer).vof[i_frame][i_cell][i_phase] > 0.0)){

                    number_of_unhit_cells++;
                }

            }

        }

        // data = data_shift
        //loop_int_cells
        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

            if((rcfd->Solver_Dict->shifts_from_displacement_fields_on) || (_C(i_layer).weight_after_shift[i_cell] > 0.0)){

                //loop_data
                for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                    _C(i_layer).data[i_phase][i_cell][i_data] = _C(i_layer).data_shift[i_phase][i_cell][i_data];
                }
            }
        }

        // parallel mapping to corona
        for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

            parallel_communicate_data(rcfd, i_layer, i_phase, i_data, map_host_format);
        }

#endif // RP_NODE
    }

    void shift_add_to_list(rCFD_type* rcfd, const int i_layer, const int i_phase, int c0, int node0, double w0, int c1, int node1)
    {
#if RP_NODE

#if 1

        int     shift_count, max_number_of_shifts;
#endif

        shift_count = rcfd->Tracer->monitor_counter[i_phase];

        max_number_of_shifts = _CELL_DICT(i_layer).number_of_int_cells;

        if((shift_count >= 0) && (shift_count < max_number_of_shifts)){

            rcfd->Tracer->shifts[i_phase][shift_count].c0 =       c0;
            rcfd->Tracer->shifts[i_phase][shift_count].node0 =    node0;
            rcfd->Tracer->shifts[i_phase][shift_count].w0 =       w0;
            rcfd->Tracer->shifts[i_phase][shift_count].c1 =       c1;
            rcfd->Tracer->shifts[i_phase][shift_count].node1 =    node1;

            rcfd->Tracer->monitor_counter[i_phase] ++;
        }
        else{

            report_warning(rcfd, RC_CALIBRATION, "WARNING shift_add_to_list[%d] shift_count %d out of range", myid, shift_count);
        }
#endif
    }

    int shift_from_displacement_fields(rCFD_type* rcfd, int i_layer, int i_phase, double **cal_coord)
    {
#if RP_NODE

#define local_debug 0

#if 1
        int     i_dim, i_cell, i_cell2, i_nnb, i_node, i_shift;

        int     cal_1st_cell_count, cal_nnb_cell_count, cal_all_cell_count, uncal_cell_count, cal_node_cell_count, tmp_count, global_uncal_cell_count;

        int     cal_cell_found, c0, node0, c1, node1, c0_nnb_min_dist, c0_nnb, c0_min_dist, index_in_global_list;

        int     *uncal_cell_c0 = NULL, *uncal_cell_node0 = NULL, *uncal_cell_c1 = NULL, *uncal_cell_node1 = NULL, *list_of_int = NULL;

        int     *global_uncal_cell_c0 = NULL, *global_uncal_cell_node0 = NULL, *global_uncal_cell_c1 = NULL, *global_uncal_cell_node1 = NULL;

        double  dist, min_dist, w0;

        double  x_cal[3];

        double  *uncal_cell_dist = NULL, *uncal_cell_w0 = NULL, *cell_length = NULL, *list_of_double = NULL, *list_of_dist = NULL;

        double  *global_uncal_cell_w0 = NULL, *uncal_cell_displacement = NULL, *global_uncal_cell_displacement = NULL, *global_uncal_cell_dist = NULL;

#endif

        // allocate and init local vars
        {
            uncal_cell_c0 =    (int*)malloc(_CELL_DICT(i_layer).number_of_int_cells * sizeof(int));
            uncal_cell_node0 = (int*)malloc(_CELL_DICT(i_layer).number_of_int_cells * sizeof(int));
            uncal_cell_c1 =    (int*)malloc(_CELL_DICT(i_layer).number_of_int_cells * sizeof(int));
            uncal_cell_node1 = (int*)malloc(_CELL_DICT(i_layer).number_of_int_cells * sizeof(int));

            uncal_cell_w0 =   (double*)malloc(_CELL_DICT(i_layer).number_of_int_cells * sizeof(double));
            uncal_cell_dist = (double*)malloc(_CELL_DICT(i_layer).number_of_int_cells * sizeof(double));

            uncal_cell_displacement = (double*)malloc((3 * _CELL_DICT(i_layer).number_of_int_cells) * sizeof(double));

            cal_1st_cell_count = 0;
            cal_nnb_cell_count = 0;
            cal_all_cell_count =  0;
            uncal_cell_count =   0;

            rcfd->Tracer->monitor_counter[i_phase] = 0;

            cell_length = (double*)malloc(_CELL_DICT(i_layer).number_of_int_cells * sizeof(double));

            for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                cell_length[i_cell] = pow((3.0 / (4.0 * 3.14) * _C(i_layer).volume[i_cell]), (1./3.));   // radius of equivalent sphere
            }
        }

        // look for nearest {c0 <> x_cal(c1)} pairing on myid
        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

            if(_C(i_layer).vof[0][i_cell][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                // init loop vars
                {
                    cal_cell_found = 0;

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        x_cal[i_dim] = cal_coord[i_cell][i_dim];    // real-world coord.
                    }

                    c1 = i_cell;
                }

                // check nnb cells of _C(i_layer).cal_cell_id
                if(!cal_cell_found){

                    c0_nnb_min_dist = c1;

                    min_dist = cell2point_distance(rcfd, i_layer, c0_nnb_min_dist, x_cal);

                    for(i_nnb = 0; i_nnb < _C(i_layer).number_of_nnb_cells[c1]; i_nnb++){

                        c0_nnb = _C(i_layer).nnb_cell[c1][i_nnb];

                        if(_C(i_layer).vof[0][c0_nnb][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                            dist = cell2point_distance(rcfd, i_layer, c0_nnb, x_cal);

                            if(c0_nnb < _CELL_DICT(i_layer).number_of_int_cells){    // interior cell

                                if(dist < min_dist){

                                    c0_nnb_min_dist = c0_nnb;

                                    min_dist = dist;
                                }
                            }
                        }
                    }

                    if(min_dist < cell_length[c0_nnb_min_dist]){

                        w0 = 1.0;
                        //w0 = _C(i_layer).volume[c0_nnb_min_dist];

                        shift_add_to_list(rcfd, i_layer, i_phase, c0_nnb_min_dist, myid, w0, c1, myid);

                        cal_cell_found = 1;

                        cal_nnb_cell_count++;
                    }
                }

                // check all cells of myid
                if(!cal_cell_found){

                    min_dist = 1.0e10;

                    c0_min_dist = -1;

                    for(i_cell2 = 0; i_cell2 < _CELL_DICT(i_layer).number_of_int_cells; i_cell2++){

                        if(_C(i_layer).vof[0][i_cell2][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                            dist = cell2point_distance(rcfd, i_layer, i_cell2, x_cal);

                            if(dist < min_dist){

                                min_dist = dist;

                                c0_min_dist = i_cell2;
                            }
                        }
                    }

                    w0 = 1.0;
                    //w0 = _C(i_layer).volume[c0_min_dist];

                    if((c0_min_dist != -1) && (min_dist < cell_length[c0_min_dist])){

                        shift_add_to_list(rcfd, i_layer, i_phase, c0_min_dist, myid, w0, c1, myid);

                        cal_cell_found = 1;

                        cal_all_cell_count++;
                    }
                    else{

                        uncal_cell_c0[uncal_cell_count] =     c0_min_dist;
                        uncal_cell_node0[uncal_cell_count] =  myid;
                        uncal_cell_w0[uncal_cell_count] =     w0;
                        uncal_cell_c1[uncal_cell_count] =     c1;
                        uncal_cell_node1[uncal_cell_count] =  myid;

                        uncal_cell_dist[uncal_cell_count] =   min_dist;

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            uncal_cell_displacement[(3 * uncal_cell_count + i_dim)] = x_cal[i_dim];
                        }

                        uncal_cell_count ++;
                    }
                }

            }
            
        }

        // look for nearest {c0 <> x_cal(c1)} pairing on other nodes
        {
            // provide global list for all nodes
            {
                if(myid > 0){

                    PRF_CSEND_INT(node_zero, &uncal_cell_count, 1, myid);
                }

                if(myid == 0){

                    global_uncal_cell_count = uncal_cell_count;

                    for(i_node = 1; i_node < (node_last + 1); i_node++){

                        PRF_CRECV_INT(i_node, &tmp_count, 1, i_node);

                        global_uncal_cell_count += tmp_count;
                    }

                    for(i_node = 1; i_node < (node_last + 1); i_node++){

                        PRF_CSEND_INT(i_node, &global_uncal_cell_count, 1, myid);
                    }
                }

                if(myid > 0){

                    PRF_CRECV_INT(node_zero, &global_uncal_cell_count, 1, node_zero);
                }

                global_uncal_cell_c0 =    (int*)malloc(global_uncal_cell_count * sizeof(int));
                global_uncal_cell_node0 = (int*)malloc(global_uncal_cell_count * sizeof(int));
                global_uncal_cell_c1 =    (int*)malloc(global_uncal_cell_count * sizeof(int));
                global_uncal_cell_node1 = (int*)malloc(global_uncal_cell_count * sizeof(int));

                global_uncal_cell_w0 =   (double*)malloc(global_uncal_cell_count * sizeof(double));
                global_uncal_cell_dist = (double*)malloc(global_uncal_cell_count * sizeof(double));

                global_uncal_cell_displacement =   (double*)malloc((3 * global_uncal_cell_count) * sizeof(double));

                if(myid > 0){

                    PRF_CSEND_INT(node_zero, &uncal_cell_count, 1, myid);

                    PRF_CSEND_INT(node_zero, uncal_cell_c0, uncal_cell_count, myid);
                    PRF_CSEND_INT(node_zero, uncal_cell_node0, uncal_cell_count, myid);
                    PRF_CSEND_REAL(node_zero, uncal_cell_w0, uncal_cell_count, myid);
                    PRF_CSEND_INT(node_zero, uncal_cell_c1, uncal_cell_count, myid);
                    PRF_CSEND_INT(node_zero, uncal_cell_node1, uncal_cell_count, myid);

                    PRF_CSEND_REAL(node_zero, uncal_cell_dist, uncal_cell_count, myid);

                    PRF_CSEND_REAL(node_zero, uncal_cell_displacement, (3 * uncal_cell_count), myid);
                }

                if(myid == 0){

                    for(i_shift = 0; i_shift < uncal_cell_count; i_shift++){

                        global_uncal_cell_c0[i_shift] =    uncal_cell_c0[i_shift];
                        global_uncal_cell_node0[i_shift] = uncal_cell_node0[i_shift];
                        global_uncal_cell_w0[i_shift] =    uncal_cell_w0[i_shift];
                        global_uncal_cell_c1[i_shift] =    uncal_cell_c1[i_shift];
                        global_uncal_cell_node1[i_shift] = uncal_cell_node1[i_shift];

                        global_uncal_cell_dist[i_shift] =  uncal_cell_dist[i_shift];

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            global_uncal_cell_displacement[(3 * i_shift + i_dim)] = uncal_cell_displacement[(3 * i_shift + i_dim)];
                        }
                    }

                    index_in_global_list = i_shift;

                    for(i_node = 1; i_node < (node_last + 1); i_node++){

                        PRF_CRECV_INT(i_node, &tmp_count, 1, i_node);

                        if(tmp_count > 0){

                            list_of_int =    (int*)malloc(tmp_count * sizeof(int));
                            list_of_double = (double*)malloc(tmp_count * sizeof(double));

                            PRF_CRECV_INT(i_node, list_of_int, tmp_count, i_node);

                            for(i_shift = 0; i_shift < tmp_count; i_shift++){

                                global_uncal_cell_c0[(index_in_global_list + i_shift)] = list_of_int[i_shift];
                            }

                            PRF_CRECV_INT(i_node, list_of_int, tmp_count, i_node);

                            for(i_shift = 0; i_shift < tmp_count; i_shift++){

                                global_uncal_cell_node0[(index_in_global_list + i_shift)] = list_of_int[i_shift];
                            }

                            PRF_CRECV_REAL(i_node, list_of_double, tmp_count, i_node);

                            for(i_shift = 0; i_shift < tmp_count; i_shift++){

                                global_uncal_cell_w0[(index_in_global_list + i_shift)] = list_of_double[i_shift];
                            }

                            PRF_CRECV_INT(i_node, list_of_int, tmp_count, i_node);

                            for(i_shift = 0; i_shift < tmp_count; i_shift++){

                                global_uncal_cell_c1[(index_in_global_list + i_shift)] = list_of_int[i_shift];
                            }

                            PRF_CRECV_INT(i_node, list_of_int, tmp_count, i_node);

                            for(i_shift = 0; i_shift < tmp_count; i_shift++){

                                global_uncal_cell_node1[(index_in_global_list + i_shift)] = list_of_int[i_shift];
                            }

                            PRF_CRECV_REAL(i_node, list_of_double, tmp_count, i_node);

                            for(i_shift = 0; i_shift < tmp_count; i_shift++){

                                global_uncal_cell_dist[(index_in_global_list + i_shift)] = list_of_double[i_shift];
                            }

                            free(list_of_int);
                            free(list_of_double);

                            list_of_double = (double*)malloc((3 * tmp_count) * sizeof(double));

                            PRF_CRECV_REAL(i_node, list_of_double, (3 * tmp_count), i_node);

                            for(i_shift = 0; i_shift < tmp_count; i_shift++){

                                for(i_dim = 0; i_dim < 3; i_dim++){

                                    global_uncal_cell_displacement[(3 * (index_in_global_list + i_shift) + i_dim)] = list_of_double[(3 * i_shift + i_dim)];
                                }
                            }

                            free(list_of_double);

                            index_in_global_list += tmp_count;
                        }
                    }

                    for(i_node = 1; i_node < (node_last + 1); i_node++){

                        PRF_CSEND_INT(i_node, global_uncal_cell_c0, global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node, global_uncal_cell_node0, global_uncal_cell_count, myid);
                        PRF_CSEND_REAL(i_node, global_uncal_cell_w0, global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node, global_uncal_cell_c1, global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node, global_uncal_cell_node1, global_uncal_cell_count, myid);

                        PRF_CSEND_REAL(i_node, global_uncal_cell_dist, global_uncal_cell_count, myid);
                        PRF_CSEND_REAL(i_node, global_uncal_cell_displacement, (3 * global_uncal_cell_count), myid);
                    }
                }

                if(myid > 0){

                    PRF_CRECV_INT(node_zero, global_uncal_cell_c0, global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero, global_uncal_cell_node0, global_uncal_cell_count, node_zero);
                    PRF_CRECV_REAL(node_zero, global_uncal_cell_w0, global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero, global_uncal_cell_c1, global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero, global_uncal_cell_node1, global_uncal_cell_count, node_zero);

                    PRF_CRECV_REAL(node_zero, global_uncal_cell_dist, global_uncal_cell_count, node_zero);
                    PRF_CRECV_REAL(node_zero, global_uncal_cell_displacement, (3 * global_uncal_cell_count), node_zero);
                }

            }

            // loop all cells and try to find min_dist
            {
                cal_node_cell_count = 0;

                for(i_shift = 0; i_shift < global_uncal_cell_count; i_shift++){

                    if(global_uncal_cell_node1[i_shift] != myid){   // inter-node shift

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            x_cal[i_dim] = global_uncal_cell_displacement[(3 * i_shift + i_dim)];
                        }

                        if((x_cal[0] > _C(i_layer).x_min_node[0]) && (x_cal[0] < _C(i_layer).x_max_node[0]) &&
                           (x_cal[1] > _C(i_layer).x_min_node[1]) && (x_cal[1] < _C(i_layer).x_max_node[1]) &&
                           (x_cal[2] > _C(i_layer).x_min_node[2]) && (x_cal[2] < _C(i_layer).x_max_node[2])){

                            min_dist = global_uncal_cell_dist[i_shift];

                            c0_min_dist = -1;

                            for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                                if(_C(i_layer).vof[0][i_cell][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){
                        
                                    dist = cell2point_distance(rcfd, i_layer, i_cell, x_cal);

                                    if(dist < min_dist){

                                        min_dist = dist;

                                        c0_min_dist = i_cell;
                                    }
                                }
                            }

                            if(c0_min_dist != -1){

                                global_uncal_cell_dist[i_shift] =  min_dist;

                                global_uncal_cell_c0[i_shift] =    c0_min_dist;
                                global_uncal_cell_node0[i_shift] = myid;
                                //global_uncal_cell_w0[i_shift] =    _C(i_layer).volume[c0_min_dist];
                                global_uncal_cell_w0[i_shift] = 1.0;

                                cal_node_cell_count++;
                            }
                        }
                    }
                }
            }

            // provide adapted list to all nodes
            {
                if(myid == 0){

                    list_of_dist =   (double*)malloc(global_uncal_cell_count * sizeof(double));
                    list_of_double = (double*)malloc(global_uncal_cell_count * sizeof(double)); // w0
                    list_of_int =    (int*)malloc(global_uncal_cell_count * sizeof(int));       // c0

                    for(i_node = 1; i_node < (node_last + 1); i_node++){

                        PRF_CRECV_REAL(i_node, list_of_dist, global_uncal_cell_count, i_node);

                        PRF_CRECV_INT(i_node, list_of_int, global_uncal_cell_count, i_node);

                        PRF_CRECV_REAL(i_node, list_of_double, global_uncal_cell_count, i_node);

                        for(i_shift = 0; i_shift < global_uncal_cell_count; i_shift++){

                            if(list_of_dist[i_shift] < global_uncal_cell_dist[i_shift]){

                                global_uncal_cell_c0[i_shift] = list_of_int[i_shift];

                                global_uncal_cell_node0[i_shift] = i_node;

                                global_uncal_cell_w0[i_shift] = list_of_double[i_shift];

                                global_uncal_cell_dist[i_shift] = list_of_dist[i_shift];
                            }
                        }
                    }

                    free(list_of_dist);
                    free(list_of_double);
                    free(list_of_int);

                    for(i_node = 1; i_node < (node_last + 1); i_node++){

                        PRF_CSEND_INT(i_node,  global_uncal_cell_c0,    global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node,  global_uncal_cell_node0, global_uncal_cell_count, myid);
                        PRF_CSEND_REAL(i_node, global_uncal_cell_w0,    global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node,  global_uncal_cell_c1,    global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node,  global_uncal_cell_node1, global_uncal_cell_count, myid);
                    }
                }

                if(myid> 0){

                    PRF_CSEND_REAL(node_zero, global_uncal_cell_dist, global_uncal_cell_count, myid);
                    PRF_CSEND_INT(node_zero,  global_uncal_cell_c0,   global_uncal_cell_count, myid);
                    PRF_CSEND_REAL(node_zero, global_uncal_cell_w0,   global_uncal_cell_count, myid);

                    PRF_CRECV_INT(node_zero,  global_uncal_cell_c0,    global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero,  global_uncal_cell_node0, global_uncal_cell_count, node_zero);
                    PRF_CRECV_REAL(node_zero, global_uncal_cell_w0,    global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero,  global_uncal_cell_c1,    global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero,  global_uncal_cell_node1, global_uncal_cell_count, node_zero);
                }
            }

            // add shifts
            {
                for(i_shift = 0; i_shift < global_uncal_cell_count; i_shift++){

                    if(global_uncal_cell_node1[i_shift] == myid){

                        c0 =    global_uncal_cell_c0[i_shift];
                        node0 = global_uncal_cell_node0[i_shift];
                        w0 =    global_uncal_cell_w0[i_shift];
                        c1 =    global_uncal_cell_c1[i_shift];
                        node1 = myid;

                        shift_add_to_list(rcfd, i_layer, i_phase, c0, node0, w0, c1, node1);
                    }
                }
            }

        }

        // free local vars
        {
            free(uncal_cell_c0);
            free(uncal_cell_node0);
            free(uncal_cell_w0);
            free(uncal_cell_c1);
            free(uncal_cell_node1);

            free(uncal_cell_dist);

            free(uncal_cell_displacement);

            free(cell_length);

            free(global_uncal_cell_c0);
            free(global_uncal_cell_node0);
            free(global_uncal_cell_w0);
            free(global_uncal_cell_c1);
            free(global_uncal_cell_node1);


            free(global_uncal_cell_dist);

            free(global_uncal_cell_displacement);

        }

        if(local_debug){

            report_info(rcfd, RC_CALIBRATION, "\n[%d] shift_from_displacement_fields: 1st_cell %d nnb_cell %d all_cell %d no_cell %d node_cell %d",

                myid, cal_1st_cell_count, cal_nnb_cell_count, cal_all_cell_count, uncal_cell_count, cal_node_cell_count);
        }

        return rcfd->Tracer->monitor_counter[i_phase];

#undef local_debug

#else

        return -1;
#endif
    }

    int shift_calibrate(rCFD_type *rcfd, int i_layer, int i_phase, C2C_shift_type *shift, double *cal_coord, int number_of_shifts)
    {
#if RP_NODE
        /* known limitations
            if format == nearest_aligned_nb_cells_format:
                in some cases three c0-nb cells are not enough to reach cal_x (we might need to use more nb cells)
        */

#define local_debug 1

#if 1   // local vars
        int     i_shift, i_shift_new, i_dim, i_nb, i_nnb, i_nb0, i_nb1, i_nb2;

        int     c0, c1, node0, node1, min_dist_id, c0_nb, c0_nb0, c0_nb1, c0_nb2, c0_old;

        int     success_nb0, success_nb1, unaligned_count, aligned_wo_success_count, aligned_w_success_count, n_align_nb_cells, pruning_count;

        int     *aligned_nb_list = NULL;

        short   format;

        double  min_dist, dist, dist_c0, c0_nb0_w0, c0_nb1_w0, c0_nb2_w0, vec_align, c0_w0, w0, sum_of_weights, pruning_fraction, det;

        double  x_cal[3], vec_c0_cal[3], vec_c0_nb[3], vec_c0_nb0[3], vec_c0_nb1[3], vec_c0_nb2[3];

        double  **M = NULL, **M_inv = NULL;
#endif

        format = rcfd->Calibration_Dict->format;

        switch (format){

            case nearest_aligned_nb_cells_format:
            {
                // init global counters, allocate aligned_nb_list
                {
                    i_shift_new = 0;

                    aligned_nb_list = (int*)malloc(rcfd->Calibration_Dict->max_number_of_aligned_nb_cells * sizeof(int));

                    unaligned_count = 0; aligned_wo_success_count = 0; aligned_w_success_count = 0;

                    pruning_count = 0;
                }

                // loop primary shifts and add new shifts by calibration
                {
                    for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                        // set loop vars
                        {
                            c0 =    shift[i_shift].c0;
                            node0 = shift[i_shift].node0;
                            w0 =    shift[i_shift].w0;
                            c1 =    shift[i_shift].c1;
                            node1 = shift[i_shift].node1;

                            for(i_dim = 0; i_dim < 3; i_dim++){

                                x_cal[i_dim] = cal_coord[(3 * i_shift + i_dim)];    // real-world coord.
                            }

                            c0_w0 = -1.0;

                            c0_nb0_w0 = -1.0;
                            c0_nb1_w0 = -1.0;
                            c0_nb2_w0 = -1.0;

                            c0_nb0 = -1;
                            c0_nb1 = -1;
                            c0_nb2 = -1;

                            success_nb0 = 1;
                            success_nb1 = 1;
                        }

                        // find nearest c0 cell, event. update c0
                        {

                            min_dist = cell2point_distance(rcfd, i_layer, c0, x_cal);

                            min_dist_id = c0;

                            c0_old = -1;

                            while(c0 != c0_old){

                                c0_old = c0;

                                for(i_nnb = 0; i_nnb < _C(i_layer).number_of_nnb_cells[c0]; i_nnb++){
                                    
                                    c0_nb0 = _C(i_layer).nnb_cell[c0][i_nnb];
                                    
                                    if(_C(i_layer).vof[0][c0_nb0][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                                        dist = cell2point_distance(rcfd, i_layer, c0_nb0, x_cal);

                                        if(dist < min_dist){

                                            min_dist = dist;

                                            min_dist_id = c0_nb0;
                                        }
                                    }
                                }

                                // if interior cell, adapt c0
                                if(min_dist_id < _CELL_DICT(i_layer).number_of_int_cells){

                                    c0 = min_dist_id;

                                    shift[i_shift].c0 = min_dist_id;
                                }
                            }

                            // vec x_c0 to x_cal
                            for(i_dim = 0; i_dim < 3; i_dim++){

                                vec_c0_cal[i_dim] = x_cal[i_dim] - _C(i_layer).x[c0][i_dim];
                            }

                        }

                        // create list of aligned nb cells
                        {

                            n_align_nb_cells = 0;

                            for(i_nb = 0; i_nb < rcfd->Calibration_Dict->max_number_of_aligned_nb_cells; i_nb++){

                                aligned_nb_list[i_nb] = -1;
                            }

                            for(i_nnb = 0; i_nnb < _C(i_layer).number_of_nnb_cells[c0]; i_nnb++){

                                c0_nb = _C(i_layer).nnb_cell[c0][i_nnb];
                                
                                if(_C(i_layer).vof[0][c0_nb][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                                    for(i_dim = 0; i_dim < 3; i_dim++){

                                        vec_c0_nb[i_dim] = _C(i_layer).x[c0_nb][i_dim] - _C(i_layer).x[c0][i_dim];
                                    }

                                    vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                                    if(vec_align > 0.0){

                                        if(n_align_nb_cells  < rcfd->Calibration_Dict->max_number_of_aligned_nb_cells){

                                            aligned_nb_list[n_align_nb_cells] = c0_nb;

                                            n_align_nb_cells ++;
                                        }
                                        else{

                                            report_info(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: c0 = %d has more than %d aligned neighbours",
                                                myid, c0, rcfd->Calibration_Dict->max_number_of_aligned_nb_cells);
                                        }
                                    }
                                    
                                }
                            
                            }

                            if(n_align_nb_cells >= 3){

                                success_nb0 = 1;
                            }
                            else{ // average with nearest nnb cell

                                // average with nearest nnb cell, however, this doesn't prevent information lock ...
                                {
                                    dist_c0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

                                    if(dist_c0 > 0.0){

                                        sum_of_weights = dist_c0;

                                        min_dist = rcfd->Calibration_Dict->great;

                                        c0_nb = -1;

                                        for(i_nnb = 0; i_nnb < _C(i_layer).number_of_nnb_cells[c0]; i_nnb++){

                                            c0_nb = _C(i_layer).nnb_cell[c0][i_nnb];
                                            
                                            if(_C(i_layer).vof[0][c0_nb][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                                                dist = cell2point_distance(rcfd, i_layer, c0_nb, x_cal);

                                                if(dist < min_dist){

                                                min_dist = dist;
                                                min_dist_id = c0_nb;
                                            }
                                            
                                            }
                                        }

                                        sum_of_weights += min_dist;

                                        if(sum_of_weights > 0.0){

                                            c0_w0 = min_dist / sum_of_weights;
                                            c0_nb0 = min_dist_id;
                                            c0_nb0_w0 = dist_c0 / sum_of_weights;
                                            c0_nb1_w0 = -1.0;
                                            c0_nb2_w0 = -1.0;
                                        }
                                        else{

                                            c0_w0 = 1.0;
                                            c0_nb0_w0 = -1.0;
                                            c0_nb1_w0 = -1.0;
                                            c0_nb2_w0 = -1.0;
                                        }
                                    }
                                    else{

                                        c0_w0 = 1.0;
                                        c0_nb0_w0 = -1.0;
                                        c0_nb1_w0 = -1.0;
                                        c0_nb2_w0 = -1.0;
                                    }
                                }

                                success_nb0 = 0;
                                unaligned_count ++;
                            }
                        }

                        // calculate c0_nb_weights
                        if(success_nb0){

                            // allocate and init M, M_inv
                            {
                                int nbytes = 3 * 3 * sizeof(double);

                                M       = malloc_r_2d(3, 3);
                                M_inv   = malloc_r_2d(3, 3);

                                memset(M[0],    0, nbytes);
                                memset(M_inv[0],0, nbytes);
                            }

                            success_nb1 = 0;

                            i_nb0 = 0; i_nb1 = 1; i_nb2 = 2;

                            //loop over indices of aligned nb cells
                            while((success_nb1 == 0) && (i_nb0 < (n_align_nb_cells - 3))){

                                // set vectors to triple nb cells
                                {
                                    c0_nb0 = aligned_nb_list[i_nb0];
                                    c0_nb1 = aligned_nb_list[i_nb1];
                                    c0_nb2 = aligned_nb_list[i_nb2];

                                    for(i_dim = 0; i_dim < 3; i_dim++){

                                        vec_c0_nb0[i_dim] = _C(i_layer).x[c0_nb0][i_dim] - _C(i_layer).x[c0][i_dim];
                                        vec_c0_nb1[i_dim] = _C(i_layer).x[c0_nb1][i_dim] - _C(i_layer).x[c0][i_dim];
                                        vec_c0_nb2[i_dim] = _C(i_layer).x[c0_nb2][i_dim] - _C(i_layer).x[c0][i_dim];
                                    }
                                }

                                // calculate individual weights
                                {
                                    M[0][0] = vec_c0_nb0[0]; M[0][1] = vec_c0_nb1[0]; M[0][2] = vec_c0_nb2[0];
                                    M[1][0] = vec_c0_nb0[1]; M[1][1] = vec_c0_nb1[1]; M[1][2] = vec_c0_nb2[1];
                                    M[2][0] = vec_c0_nb0[2]; M[2][1] = vec_c0_nb1[2]; M[2][2] = vec_c0_nb2[2];

                                    det = inverse_3x3(M, M_inv);

                                    if (det != 0.0){

                                        c0_nb0_w0 = M_inv[0][0]*vec_c0_cal[0] + M_inv[0][1]*vec_c0_cal[1] + M_inv[0][2]*vec_c0_cal[2];
                                        c0_nb1_w0 = M_inv[1][0]*vec_c0_cal[0] + M_inv[1][1]*vec_c0_cal[1] + M_inv[1][2]*vec_c0_cal[2];
                                        c0_nb2_w0 = M_inv[2][0]*vec_c0_cal[0] + M_inv[2][1]*vec_c0_cal[1] + M_inv[2][2]*vec_c0_cal[2];

                                        c0_w0 = 1.0 - (c0_nb0_w0 + c0_nb1_w0 + c0_nb2_w0);
                                    }
                                    else{

                                        c0_nb0_w0 = -1.0;
                                        c0_nb1_w0 = -1.0;
                                        c0_nb2_w0 = -1.0;

                                        c0_w0 = -1.0;
                                    }
                                }

                                // check if all pos ?
                                {
                                    if((c0_nb0_w0 > 0.0) && (c0_nb1_w0 > 0.0) && (c0_nb2_w0 > 0.0) && (c0_w0 > 0.0)){

                                        success_nb1 = 1;
                                    }
                                }

                                // event. advance indices
                                if(!success_nb1){

                                    if(i_nb2 < (n_align_nb_cells - 2)){

                                        i_nb2++;
                                    }
                                    else if(i_nb1 < (n_align_nb_cells - 3)){

                                        i_nb1++;
                                        i_nb2 = i_nb1 + 1;
                                    }
                                    else{

                                        i_nb0++;
                                        i_nb1 = i_nb0 + 1;
                                        i_nb2 = i_nb0 + 2;
                                    }
                                }
                            }

                            // free M, M_inv
                            {
                                free_r_2d(M);
                                free_r_2d(M_inv);
                            }
                            
                            // check success
                            {
                                if(success_nb1){

                                    aligned_w_success_count++;
                                }
                                else{   // average with cal-nearest nnb_cell ...

                                    dist_c0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

                                    if(dist_c0 > 0.0){

                                        sum_of_weights = dist_c0;

                                        min_dist = rcfd->Calibration_Dict->great;

                                        c0_nb = -1;

                                        for(i_nnb = 0; i_nnb < _C(i_layer).number_of_nnb_cells[c0]; i_nnb++){
                                            
                                            c0_nb = _C(i_layer).nnb_cell[c0][i_nnb];
                                            
                                            if(_C(i_layer).vof[0][c0_nb][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                                                dist = cell2point_distance(rcfd, i_layer, c0_nb, x_cal);

                                                if(dist < min_dist){

                                                    min_dist = dist;
                                                    min_dist_id = c0_nb;
                                                }
                                            }
                                        }

                                        sum_of_weights += min_dist;

                                        if(sum_of_weights > 0.0){

                                            c0_w0 = min_dist / sum_of_weights;
                                            c0_nb0 = min_dist_id;
                                            c0_nb0_w0 = dist_c0 / sum_of_weights;
                                            c0_nb1_w0 = -1.0;
                                            c0_nb2_w0 = -1.0;
                                        }
                                        else{

                                            c0_w0 = 1.0;
                                            c0_nb0_w0 = -1.0;
                                            c0_nb1_w0 = -1.0;
                                            c0_nb2_w0 = -1.0;
                                        }
                                    }
                                    else{

                                        c0_w0 = 1.0;
                                        c0_nb0_w0 = -1.0;
                                        c0_nb1_w0 = -1.0;
                                        c0_nb2_w0 = -1.0;
                                    }

                                    aligned_wo_success_count++;
                                }
                            }

                            // eventually, adapt weights by sending vof's
                            {

                                if((rcfd->Solver_Dict->number_of_phases > 1) && (rcfd->Calibration_Dict->adapt_weights_by_vof_on)){
                                    
                                    if(success_nb1){
                                        
                                        c0_w0 *= _C(i_layer).vof[0][c0][i_phase];

                                        c0_nb0_w0 *= _C(i_layer).vof[0][c0_nb0][i_phase];
                                        c0_nb1_w0 *= _C(i_layer).vof[0][c0_nb1][i_phase];
                                        c0_nb2_w0 *= _C(i_layer).vof[0][c0_nb2][i_phase];
                                        
                                        sum_of_weights = c0_w0 + c0_nb0_w0 + c0_nb1_w0 + c0_nb2_w0;
                                        
                                        if(sum_of_weights > 0.0){
                                            
                                            c0_w0 = c0_w0 / sum_of_weights;
                                            
                                            c0_nb0_w0 = c0_nb0_w0 / sum_of_weights;
                                            c0_nb1_w0 = c0_nb1_w0 / sum_of_weights;
                                            c0_nb2_w0 = c0_nb2_w0 / sum_of_weights;
                                        }
                                    }
                                    else if ((c0_w0 > 0.0)&&(c0_nb0_w0 > 0.0)){
                                        
                                        c0_w0 *= _C(i_layer).vof[0][c0][i_phase];
                                        
                                        c0_nb0_w0 *= _C(i_layer).vof[0][c0_nb0][i_phase];
                                        
                                        sum_of_weights = c0_w0 + c0_nb0_w0;
                                        
                                        if(sum_of_weights > 0.0){
                                            
                                            c0_w0 = c0_w0 / sum_of_weights;
                                            
                                            c0_nb0_w0 = c0_nb0_w0 / sum_of_weights;
                                        }
                                        
                                    }
                                }
                            }

                        }

                        // prune shifts
                        if(success_nb1 && rcfd->Calibration_Dict->calibration_pruning_on){

                            sum_of_weights = c0_w0 + c0_nb0_w0 + c0_nb1_w0 + c0_nb2_w0;

                            pruning_fraction = rcfd->Calibration_Dict->calibration_pruning_fraction;

                            if(sum_of_weights > 0.0){

                                if((c0_nb0_w0 / sum_of_weights) < pruning_fraction){

                                    c0_nb0_w0 = -1.0;

                                    pruning_count++;

                                    if(rcfd->Calibration_Dict->calibration_2nd_pruning_on){

                                        if ((c0_nb1_w0 / sum_of_weights) < pruning_fraction){

                                            c0_nb1_w0 = -1.0;

                                            pruning_count++;
                                        }
                                        else if ((c0_nb2_w0 / sum_of_weights) < pruning_fraction){

                                            c0_nb2_w0 = -1.0;

                                            pruning_count++;
                                        }
                                        else if ((c0_w0 / sum_of_weights) < pruning_fraction){

                                            // replace c0 by c0_nb1 and then set c0_nb1_w0 = -1

                                            c0 =    c0_nb1;
                                            c0_w0 = c0_nb1_w0;

                                            c0_nb1_w0 = -1;

                                            pruning_count++;
                                        }
                                    }
                                }
                                else if((c0_nb1_w0 / sum_of_weights) < pruning_fraction){

                                    c0_nb1_w0 = -1.0;

                                    pruning_count++;

                                    if(rcfd->Calibration_Dict->calibration_2nd_pruning_on){

                                        if ((c0_nb2_w0 / sum_of_weights) < pruning_fraction){

                                            c0_nb2_w0 = -1.0;

                                            pruning_count++;
                                        }
                                        else if ((c0_w0 / sum_of_weights) < pruning_fraction){

                                            // replace c0 by c0_nb2 and then set c0_nb2_w0 = -1

                                            c0 =    c0_nb2;
                                            c0_w0 = c0_nb2_w0;

                                            c0_nb2_w0 = -1;

                                            pruning_count++;
                                        }
                                    }
                                }
                                else if((c0_nb2_w0 / sum_of_weights) < pruning_fraction){

                                    c0_nb2_w0 = -1.0;

                                    pruning_count++;

                                    if(rcfd->Calibration_Dict->calibration_2nd_pruning_on){

                                        if ((c0_w0 / sum_of_weights) < pruning_fraction){

                                            // replace c0 by c0_nb0 and then set c0_nb0_w0 = -1

                                            c0 =    c0_nb0;
                                            c0_w0 = c0_nb0_w0;

                                            c0_nb0_w0 = -1;

                                            pruning_count++;
                                        }
                                    }
                                }
                                else if((c0_w0 / sum_of_weights) < pruning_fraction){

                                    // replace c0 by c0_nb0 and then set c0_nb0_w0 = -1

                                    c0 =    c0_nb0;
                                    c0_w0 = c0_nb0_w0;

                                    c0_nb0_w0 = -1;

                                    pruning_count++;

                                    // no calibration_2nd_pruning needed since nb0..2 are already checked
                                }
                            }
                        }

                        // event. add new shifts
                        {
                            if((number_of_shifts + i_shift_new + 3) <= rcfd->Tracer->number_of_shifts[i_phase]){

                                if(c0_w0 > 0.0){

                                    shift[i_shift].w0 = w0 * c0_w0;
                                }

                                if(c0_nb0_w0 > 0.0){

                                    shift[(number_of_shifts + i_shift_new)].c0      = c0_nb0;
                                    shift[(number_of_shifts + i_shift_new)].w0      = w0 * c0_nb0_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0   = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1      = c1;
                                    shift[(number_of_shifts + i_shift_new)].node1   = node1;

                                    i_shift_new++;
                                }

                                if(c0_nb1_w0 > 0.0){

                                    shift[(number_of_shifts + i_shift_new)].c0      = c0_nb1;
                                    shift[(number_of_shifts + i_shift_new)].w0      = w0 * c0_nb1_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0   = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1      = c1;
                                    shift[(number_of_shifts + i_shift_new)].node1   = node1;

                                    i_shift_new ++;
                                }

                                if(c0_nb2_w0 > 0.0){

                                    shift[(number_of_shifts + i_shift_new)].c0      = c0_nb2;
                                    shift[(number_of_shifts + i_shift_new)].w0      = w0 * c0_nb2_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0   = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1      = c1;
                                    shift[(number_of_shifts + i_shift_new)].node1   = node1;

                                    i_shift_new ++;
                                }
                            }
                            else{

                                report_warning(rcfd, RC_CALIBRATION, "[warning] calibrate_C2Cs[%d]: failed to add new shifts (list is full)", myid);
                            }

                        }

                    }
                }

                // free local vars
                {
                    free(aligned_nb_list);
                }

                if(local_debug){

                    report_print(rcfd, "\nDEBUG shift_calibrate[%d]: total new shifts %d ( = unaligned %d + aligned_w/o_sucess %d + 3 * aligned_success %d - pruning_count %d)",

                        myid, i_shift_new, unaligned_count, aligned_wo_success_count, aligned_w_success_count, pruning_count);
                }

                return i_shift_new;
            }

        }

#undef local_debug

#endif // RP_NODE

        return 0;
    }

    int shift_write(rCFD_type* rcfd, int i_state, int i_frame, int i_phase, int i_layer)
    {
#if RP_NODE

#define local_debug 0

#if 1   /* local vars */

        int     i_shift;

        int     total_number_of_stored_C2Cs;

        int     c0, c1, node0, node1;

        double  w0;

        FILE    *f_out = NULL;

        char    file_name[80];

#endif

        /* open f_out */
        {
            sprintf(file_name,"%s_%d_%d_%d", rcfd->File_Dict->C2C_filename, i_state, i_phase, myid);

            if(rcfd->Tracer->frame_counter == 0){

                f_out = fopen(file_name,"w");
            }
            else{

                f_out = fopen(file_name,"a");
            }

            if(f_out == NULL){

                rcfd_report0(rcfd, RC_WRITE_C2C, RP_ERROR, "shift_write: f_out == NULL");

                return -1;
            }
        }

        /* write C2C shifts */
        {
            if(rcfd->Tracer->monitor_counter[i_phase] > 0){

                /* write valid c2c shifts, update _C(i_layer).weight_after_shift */
                {
                    //fprintf(f_out,"%d \n", (rcfd->Tracer->monitor_counter[i_phase] - number_of_lock_cells));

                    fprintf(f_out,"%d \n", rcfd->Tracer->monitor_counter[i_phase]);

                    for(i_shift = 0; i_shift < rcfd->Tracer->monitor_counter[i_phase]; i_shift++){

                        c0 =    rcfd->Tracer->shifts[i_phase][i_shift].c0;
                        node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                        c1 =    rcfd->Tracer->shifts[i_phase][i_shift].c1;
                        node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;
                        w0 =    rcfd->Tracer->shifts[i_phase][i_shift].w0;

                        fprintf(f_out,"%d %d %d %d %e\n", c0, node0, c1, node1, w0);

#if 0   // old code

                        if(rcfd->Solver_Dict->calibration_on){

                            fprintf(f_out,"%d %d %d %d %e\n", c0, node0, c1, node1, w0);
                        }
                        else if(_C(i_layer).hit_by_other_cell[c1]){

                            fprintf(f_out,"%d %d %d %d %e\n", c0, node0, c1, node1, w0);

                            _C(i_layer).weight_after_shift[c1] += w0; // set per phase
                        }
#endif

                    }
                }

                total_number_of_stored_C2Cs = rcfd->Tracer->monitor_counter[i_phase];

                rcfd->Tracer->monitor_counter[i_phase] = 0;
            }
            else{

                fprintf(f_out,"%d \n", rcfd->Tracer->monitor_counter[i_phase]);

                total_number_of_stored_C2Cs = 0;
            }

            fclose(f_out);
        }

        return total_number_of_stored_C2Cs;

#undef local_debug

#else

        return -1;
#endif
    }

#endif // RCFD_SHIFT
