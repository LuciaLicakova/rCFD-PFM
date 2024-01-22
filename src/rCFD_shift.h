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
int i_cell, i_user;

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

                loop_states{

                    rcfd->C2Cs[i_state] = (C2C_type**)malloc(rcfd->Solver_Dict->number_of_phases * sizeof(C2C_type*));

                    loop_phases{

                        rcfd->C2Cs[i_state][i_phase] = (C2C_type*)malloc(rcfd->Solver_Dict->number_of_frames * sizeof(C2C_type));

                        loop_frames{

                            /* init C2Cs structs */
                            rcfd->C2Cs[_i_C2C].format = c0_n0_c1_n1_w0;

                            rcfd->C2Cs[_i_C2C].number_of_shifts =       (int*)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(int));
                            rcfd->C2Cs[_i_C2C].number_of_shifts_in =    (int*)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(int));
                            rcfd->C2Cs[_i_C2C].number_of_shifts_out =   (int*)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(int));

                            loop_layers{

                                rcfd->C2Cs[_i_C2C].number_of_shifts[i_layer] =        0;
                                rcfd->C2Cs[_i_C2C].number_of_shifts_in[i_layer] =     0;
                                rcfd->C2Cs[_i_C2C].number_of_shifts_out[i_layer] =    0;
                            }

                            rcfd->C2Cs[_i_C2C].shifts =       (C2C_shift_type**)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(C2C_shift_type*));
                            rcfd->C2Cs[_i_C2C].shifts_in =    (C2C_shift_type**)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(C2C_shift_type*));
                            rcfd->C2Cs[_i_C2C].shifts_out =   (C2C_shift_type**)malloc(rcfd->Solver_Dict->number_of_layers * sizeof(C2C_shift_type*));

                            loop_layers{

                                rcfd->C2Cs[_i_C2C].shifts[i_layer] =      NULL;
                                rcfd->C2Cs[_i_C2C].shifts_in[i_layer] =   NULL;
                                rcfd->C2Cs[_i_C2C].shifts_out[i_layer] =  NULL;
                            }

                            rcfd->C2Cs[_i_C2C].island_offsets    = malloc_i_2d(rcfd->Solver_Dict->number_of_layers, rcfd->Solver_Dict->number_of_islands+1);
                            rcfd->C2Cs[_i_C2C].island_offsets_in = malloc_i_2d(rcfd->Solver_Dict->number_of_layers, rcfd->Solver_Dict->number_of_islands+1);

                            memset(rcfd->C2Cs[_i_C2C].island_offsets[0],    0, rcfd->Solver_Dict->number_of_layers * (rcfd->Solver_Dict->number_of_islands+1) * sizeof(int));
                            memset(rcfd->C2Cs[_i_C2C].island_offsets_in[0], 0, rcfd->Solver_Dict->number_of_layers * (rcfd->Solver_Dict->number_of_islands+1) * sizeof(int));


                            /* following vars will be allocated in rCFD_parallel.h */

                            rcfd->C2Cs[_i_C2C].number_of_shifts_to_node_zero = NULL;
                            rcfd->C2Cs[_i_C2C].number_of_shifts_from_node_zero = NULL;
                            rcfd->C2Cs[_i_C2C].in2out = NULL;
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

            loop_states{

                loop_phases{

                    /* try to open file[state][phase] */
                    {
                        sprintf(filename,"%s_%d_%d_%d", rcfd->File_Dict->C2C_filename, i_state, i_phase, myid);

                        fi = fopen(filename,"r");
                    }

                    /* read C2Cs per [state, phase, frame] */
                    if(fi){

                        loop_frames{

                            /* B.1. initializations per frame */
                            {
                                i_read = 0; i_read_int = 0; i_read_incoming = 0;

                                loop_islands{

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

                                    loop_islands{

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

                                        my_island_id = _C.island_id[c1];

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

                                loop_islands{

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
                                    loop_islands{

                                        i_island_int[i_island] = 0;
                                        i_island_incoming[i_island] = 0;
                                    }
                                }

                                /* B.4.2. C2C.numbers, allocate and init C2Cs.shifts/shifts_in */
                                {
                                    rcfd->C2Cs[_i_C2C].number_of_shifts[0] = i_read_int;

                                    rcfd->C2Cs[_i_C2C].shifts[0] = (C2C_shift_type*)malloc(i_read_int * sizeof(C2C_shift_type));

                                    for(i_shift = 0; i_shift < rcfd->C2Cs[_i_C2C].number_of_shifts[0]; i_shift++){

                                        rcfd->C2Cs[_i_C2C].shifts[0][i_shift].c0 =        -1;
                                        rcfd->C2Cs[_i_C2C].shifts[0][i_shift].node0 =     -1;
                                        rcfd->C2Cs[_i_C2C].shifts[0][i_shift].c1 =        -1;
                                        rcfd->C2Cs[_i_C2C].shifts[0][i_shift].node1 =     -1;
                                        rcfd->C2Cs[_i_C2C].shifts[0][i_shift].w0 =        0.0;
                                    }

                                    rcfd->C2Cs[_i_C2C].number_of_shifts_in[0] = i_read_incoming;

                                    rcfd->C2Cs[_i_C2C].shifts_in[0] = (C2C_shift_type*)malloc(i_read_incoming * sizeof(C2C_shift_type));

                                    for(i_shift = 0; i_shift < rcfd->C2Cs[_i_C2C].number_of_shifts_in[0]; i_shift++){

                                        rcfd->C2Cs[_i_C2C].shifts_in[0][i_shift].c0 =     -1;
                                        rcfd->C2Cs[_i_C2C].shifts_in[0][i_shift].node0 =  -1;
                                        rcfd->C2Cs[_i_C2C].shifts_in[0][i_shift].c1 =     -1;
                                        rcfd->C2Cs[_i_C2C].shifts_in[0][i_shift].node1 =  -1;
                                        rcfd->C2Cs[_i_C2C].shifts_in[0][i_shift].w0 =     0.0;
                                    }

                                    total_number_of_C2Cs_read +=

                                        rcfd->C2Cs[_i_C2C].number_of_shifts[0] + rcfd->C2Cs[_i_C2C].number_of_shifts_in[0];
                                }

                                /* B.4.3. fill C2Cs.shifts/shifts_in by tmp_C2Cs*/
                                {

if(i_frame == 0){
	
	for(i_cell = 0; i_cell < _Cell_Dict.number_of_int_cells; i_cell++){
		
		for(i_user = 0; i_user < 4; i_user++){
			
			_C.user[i_cell][i_user] = -1.0;
		}
		
		_C.user[i_cell][4] = 0.0;
	}
}
									
                                    for(i_shift = 0; i_shift < tmp_C2Cs.number_of_shifts; i_shift++){

                                        c1 = tmp_C2Cs.shifts[i_shift].c1;

                                        my_island_id = _C.island_id[c1];

                                        node0 = tmp_C2Cs.shifts[i_shift].node0;
                                        node1 = tmp_C2Cs.shifts[i_shift].node1;

if(i_frame == 0){										

	if(_C.user[c1][0] < 0.0) 		_C.user[c1][0] = (double)node0;
	else if (_C.user[c1][1] < 0.0)	_C.user[c1][1] = (double)node0;
	else if (_C.user[c1][2] < 0.0)	_C.user[c1][2] = (double)node0;
	else if (_C.user[c1][3] < 0.0)	_C.user[c1][3] = (double)node0;
	
	_C.user[c1][4] += 1.0;
}

                                        if(node0 == node1){

                                            C2C_index = tmp_C2Cs.island_offsets[my_island_id] + i_island_int[my_island_id];

                                            rcfd->C2Cs[_i_C2C].shifts[0][C2C_index].c0 =    tmp_C2Cs.shifts[i_shift].c0;
                                            rcfd->C2Cs[_i_C2C].shifts[0][C2C_index].node0 = tmp_C2Cs.shifts[i_shift].node0;
                                            rcfd->C2Cs[_i_C2C].shifts[0][C2C_index].c1 =    tmp_C2Cs.shifts[i_shift].c1;
                                            rcfd->C2Cs[_i_C2C].shifts[0][C2C_index].node1 = tmp_C2Cs.shifts[i_shift].node1;
                                            rcfd->C2Cs[_i_C2C].shifts[0][C2C_index].w0 =    tmp_C2Cs.shifts[i_shift].w0;

                                            i_island_int[my_island_id]++;
                                        }
                                        else{

                                            C2C_index = tmp_C2Cs.island_offsets_in[my_island_id] + i_island_incoming[my_island_id];

                                            rcfd->C2Cs[_i_C2C].shifts_in[0][C2C_index].c0 =     tmp_C2Cs.shifts[i_shift].c0;
                                            rcfd->C2Cs[_i_C2C].shifts_in[0][C2C_index].node0 =  tmp_C2Cs.shifts[i_shift].node0;
                                            rcfd->C2Cs[_i_C2C].shifts_in[0][C2C_index].c1 =     tmp_C2Cs.shifts[i_shift].c1;
                                            rcfd->C2Cs[_i_C2C].shifts_in[0][C2C_index].node1 =  tmp_C2Cs.shifts[i_shift].node1;
                                            rcfd->C2Cs[_i_C2C].shifts_in[0][C2C_index].w0 =     tmp_C2Cs.shifts[i_shift].w0;

                                            i_island_incoming[my_island_id]++;
                                        }
                                    }

                                    rcfd->C2Cs[_i_C2C].island_offsets[0][0] = 0;
                                    rcfd->C2Cs[_i_C2C].island_offsets_in[0][0] = 0;

                                    loop_islands{

                                        rcfd->C2Cs[_i_C2C].island_offsets[0][(i_island + 1)] = tmp_C2Cs.island_offsets[(i_island + 1)];
                                        rcfd->C2Cs[_i_C2C].island_offsets_in[0][(i_island + 1)] = tmp_C2Cs.island_offsets_in[(i_island + 1)];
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

                loop_states{

                    loop_phases{

                        loop_frames{

                            i_layer = 0;

                            while(upper_layer < rcfd->Solver_Dict->number_of_layers){

                                /* D.1 fill shifts of upper_layer */
                                {
                                    /* TODO remove doublets */

                                    number_of_shifts = rcfd->C2Cs[_i_C2C].number_of_shifts[i_layer];

                                    number_of_shifts_in_upper_layer = 0;

                                    loop_shifts{

                                        c0 = rcfd->C2Cs[_i_C2C].shifts[_i_shift].c0;
                                        c1 = rcfd->C2Cs[_i_C2C].shifts[_i_shift].c1;

                                        upper_c0 = _C.parent_cell[c0];
                                        upper_c1 = _C.parent_cell[c1];

                                        if(upper_c0 != upper_c1){

                                            number_of_shifts_in_upper_layer++;
                                        }
                                    }

                                    rcfd->C2Cs[_i_C2C].number_of_shifts[upper_layer] = number_of_shifts_in_upper_layer;

                                    /* TODO account for multiple islands */
                                    rcfd->C2Cs[_i_C2C].island_offsets[upper_layer][0] = 0;
                                    rcfd->C2Cs[_i_C2C].island_offsets[upper_layer][1] = number_of_shifts_in_upper_layer;

                                    rcfd->C2Cs[_i_C2C].shifts[upper_layer] = (C2C_shift_type*)malloc(number_of_shifts_in_upper_layer * sizeof(C2C_shift_type));

                                    i_upper_shift = 0;

                                    loop_shifts{

                                        c0 = rcfd->C2Cs[_i_C2C].shifts[_i_shift].c0;
                                        c1 = rcfd->C2Cs[_i_C2C].shifts[_i_shift].c1;

                                        upper_c0 = _C.parent_cell[c0];
                                        upper_c1 = _C.parent_cell[c1];

                                        w0 = rcfd->C2Cs[_i_C2C].shifts[_i_shift].w0;

                                        if(upper_c0 != upper_c1){

                                            rcfd->C2Cs[_i_C2C].shifts[upper_layer][i_upper_shift].node0 = myid;
                                            rcfd->C2Cs[_i_C2C].shifts[upper_layer][i_upper_shift].c0 =    upper_c0;
                                            rcfd->C2Cs[_i_C2C].shifts[upper_layer][i_upper_shift].node1 = myid;
                                            rcfd->C2Cs[_i_C2C].shifts[upper_layer][i_upper_shift].c1 =    upper_c1;
                                            rcfd->C2Cs[_i_C2C].shifts[upper_layer][i_upper_shift].w0 =    w0;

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
        loop_data{

            parallel_communicate_data(rcfd, i_layer, i_phase, i_data, map_host_format);
        }

        loop_offset0    = rcfd->C2Cs[_i_C2C].island_offsets[i_layer][i_island];
        loop_offset1    = rcfd->C2Cs[_i_C2C].island_offsets[i_layer][(i_island + 1)];

        for(i_shift = loop_offset0; i_shift < loop_offset1; i_shift++){

            c0 = rcfd->C2Cs[_i_C2C].shifts[_i_shift].c0;
            c1 = rcfd->C2Cs[_i_C2C].shifts[_i_shift].c1;
            w0 = rcfd->C2Cs[_i_C2C].shifts[_i_shift].w0;

            if(w0 > 0.0){

                loop_data{

                    data0 = _C.data[i_phase][c0][i_data];

                    _C.data_shift[i_phase][c1][i_data] =

                        (w0 * data0 + _C.weight_after_shift[c1] * _C.data_shift[i_phase][c1][i_data])/

                        (w0 +  _C.weight_after_shift[c1]);
                }

                _C.weight_after_shift[c1] += w0;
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

        loop_islands{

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
            loop_int_faces{

                c0 = _F.c0[i_face];

                c1 = _F.c1[i_face];

                // swap c0, c1
                if((_C.weight_after_shift[c0] > 0.)&&(_C.weight_after_shift[c1] == 0.0)){

                    c = c0; c0 = c1; c1 = c;
                }

                if((_C.weight_after_shift[c1] > 0.)&&(_C.weight_after_shift[c0] == 0.0)){

                    // fill c0 with c1 data
                    loop_data{

                        _C.data_swap[_c0_data] =

                            (_C.weight_after_shift[c1] * _C.data_shift[_c1_data] + _C.weight_after_swap[c0] * _C.data_swap[_c0_data]) /

                            (_C.weight_after_shift[c1] + _C.weight_after_swap[c0]);
                    }

                    _C.weight_after_swap[c0] += _C.weight_after_shift[c1];
                }
            }

            number_of_unhit_cells = 0;

            loop_int_cells{

                if(_C.weight_after_swap[i_cell] > 0.0){

                    loop_data{

                        _C.data_shift[_i_data] = _C.data_swap[_i_data];
                    }

                    _C.weight_after_shift[i_cell] = _C.weight_after_swap[i_cell];

                    _C.weight_after_swap[i_cell] = 0.0;
                }

#ifdef RCFD_LIB_ISLANDS

                i_frame = rcfd->Rec->global_frame_of_island[_C.island_id[i_cell]];
#endif // RCFD_LIB_ISLANDS

                if((_C.weight_after_shift[i_cell] == 0.0) && (_C.vof[_i_vof] > 0.0)){

                    number_of_unhit_cells++;
                }

            }

        }

        // data = data_shift
        loop_int_cells{

            if(_C.weight_after_shift[i_cell] > 0.0){

                loop_data{

                    _C.data[_i_data] = _C.data_shift[_i_data];
                }
            }
        }

        // parallel mapping to corona
        loop_data{

            parallel_communicate_data(rcfd, i_layer, i_phase, i_data, map_host_format);
        }

#endif // RP_NODE
    }

	void shift_add_to_list(rCFD_type* rcfd, const int i_layer, const int i_phase, int c0, int node0, double w0, int c1, int node1)
	{
#if RP_NODE

#if 1

	int		shift_count, max_number_of_shifts;
#endif	
		
		shift_count = rcfd->Tracer->monitor_counter[i_phase];
		
		max_number_of_shifts = _Cell_Dict.number_of_int_cells;
		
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

#if 1
	int		i_dim, i_cell, i_cell2, i_nnb, i_node, i_shift;
	
	int		cal_1st_cell_count, cal_nnb_cell_count, cal_all_cell_count, uncal_cell_count, cal_node_cell_count, tmp_count, global_uncal_cell_count;
	
	int		cal_cell_found, c0, node0, c1, node1, c0_nnb_min_dist, c0_nnb, c0_min_dist, index_in_global_list;
	
	int		*uncal_cell_c0 = NULL, *uncal_cell_node0 = NULL, *uncal_cell_c1 = NULL, *uncal_cell_node1 = NULL, *list_of_int = NULL;

	int		*global_uncal_cell_c0 = NULL, *global_uncal_cell_node0 = NULL, *global_uncal_cell_c1 = NULL, *global_uncal_cell_node1 = NULL;
	
	double	dist, min_dist, w0; 
	
	double	x_cal[3];
	
	double	*uncal_cell_dist = NULL, *uncal_cell_w0 = NULL, *cell_length = NULL, *list_of_double = NULL, *list_of_dist = NULL;

	double	*global_uncal_cell_w0 = NULL, *uncal_cell_displacement = NULL, *global_uncal_cell_displacement = NULL, *global_uncal_cell_dist = NULL;

#endif
		
		// allocate and init local vars
		{
			uncal_cell_c0 =    (int*)malloc(_Cell_Dict.number_of_int_cells * sizeof(int));
			uncal_cell_node0 = (int*)malloc(_Cell_Dict.number_of_int_cells * sizeof(int));
			uncal_cell_c1 =    (int*)malloc(_Cell_Dict.number_of_int_cells * sizeof(int));
			uncal_cell_node1 = (int*)malloc(_Cell_Dict.number_of_int_cells * sizeof(int));
			  
			uncal_cell_w0 =   (double*)malloc(_Cell_Dict.number_of_int_cells * sizeof(double));
			uncal_cell_dist = (double*)malloc(_Cell_Dict.number_of_int_cells * sizeof(double));
			
			uncal_cell_displacement = (double*)malloc((3 * _Cell_Dict.number_of_int_cells) * sizeof(double));
			
			cal_1st_cell_count = 0;
			cal_nnb_cell_count = 0;
			cal_all_cell_count =  0;
			uncal_cell_count =   0;
			
			rcfd->Tracer->monitor_counter[i_phase] = 0;
			
			cell_length = (double*)malloc(_Cell_Dict.number_of_int_cells * sizeof(double));
			
			for(i_cell = 0; i_cell < _Cell_Dict.number_of_int_cells; i_cell++){
			
				cell_length[i_cell] = pow((3.0 / (4.0 * 3.14) * _C.volume[i_cell]), (1./3.));		// radius of equivalent sphere
			}
		}

		// look for nearest {c0 <> x_cal(c1)} pairing on myid
		for(i_cell = 0; i_cell < _Cell_Dict.number_of_int_cells; i_cell++){
			
			cal_cell_found = 0;

			loop_dim{

				x_cal[i_dim] = cal_coord[i_cell][i_dim];    // real-world coord.
			}

			c1 = i_cell;
			
			// check _C.cal_cell_id
			if(0==1){
				//c0 = _C.cal_cell_id[i_cell];
				
				c0 = c1;

				dist = cell2point_distance(rcfd, i_layer, c0, x_cal);

				if(dist < cell_length[c0]){
					
					w0 = _C.volume[c0];
					
					shift_add_to_list(rcfd, i_layer, i_phase, c0, myid, w0, c1, myid);
					
					cal_cell_found = 1;
					
					cal_1st_cell_count++;
				}
			}
			
			// check nnb cells of _C.cal_cell_id
			if(!cal_cell_found){
				
				c0_nnb_min_dist = c1;
				
				min_dist = cell2point_distance(rcfd, i_layer, c0_nnb_min_dist, x_cal);
				
				loop_nnb_cells(c1){
					
					c0_nnb = _C.nnb_cell[c1][i_nnb];
					
					dist = cell2point_distance(rcfd, i_layer, c0_nnb, x_cal);
					
					if(c0_nnb < _Cell_Dict.number_of_int_cells){	// interior cell
						
						if(dist < min_dist){
							
							c0_nnb_min_dist = c0_nnb;
							
							min_dist = dist;
						}
					}
				}

				if(min_dist < cell_length[c0_nnb_min_dist]){
					
					w0 = _C.volume[c0_nnb_min_dist];
					
					shift_add_to_list(rcfd, i_layer, i_phase, c0_nnb_min_dist, myid, w0, c1, myid);
					
					cal_cell_found = 1;
					
					cal_nnb_cell_count++;
				}
			}
			
			// check all cells of myid
			if(!cal_cell_found){

				min_dist = 1.0e10;
				
				c0_min_dist = -1;
				
				for(i_cell2 = 0; i_cell2 < _Cell_Dict.number_of_int_cells; i_cell2++){
					
					dist = cell2point_distance(rcfd, i_layer, i_cell2, x_cal);

					if(dist < min_dist){
						
						min_dist = dist;
						
						c0_min_dist = i_cell2;
					}	
				}
				
				w0 = _C.volume[c0_min_dist];
				
				if((c0_min_dist != -1) && (min_dist < cell_length[c0_min_dist])){
					
					shift_add_to_list(rcfd, i_layer, i_phase, c0_min_dist, myid, w0, c1, myid);
					
					cal_cell_found = 1;
					
					cal_all_cell_count++;
				}
				else{
					
					uncal_cell_c0[uncal_cell_count] =     c0_min_dist;
					uncal_cell_node0[uncal_cell_count] =  myid;
					uncal_cell_w0[uncal_cell_count] =     w0;
					uncal_cell_c1[uncal_cell_count] = 	  c1;
					uncal_cell_node1[uncal_cell_count] =  myid;
					
					uncal_cell_dist[uncal_cell_count] =   min_dist;
					
					for(i_dim = 0; i_dim < 3; i_dim++){
						
						uncal_cell_displacement[(3 * uncal_cell_count + i_dim)] = x_cal[i_dim];
					}
					
					uncal_cell_count ++;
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
				
				Message("\nglobal_uncal_cell_count %d id %d", global_uncal_cell_count, myid);

 				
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
					
					if(global_uncal_cell_node1[i_shift] != myid){ 	// inter-node shift
					
						for(i_dim = 0; i_dim < 3; i_dim++){
							
							x_cal[i_dim] = global_uncal_cell_displacement[(3 * i_shift + i_dim)];
						}
						
						if((x_cal[0] > _C.x_min_node[0]) && (x_cal[0] < _C.x_max_node[0]) && 
						   (x_cal[1] > _C.x_min_node[1]) && (x_cal[1] < _C.x_max_node[1]) && 
						   (x_cal[2] > _C.x_min_node[2]) && (x_cal[2] < _C.x_max_node[2])){

							min_dist = global_uncal_cell_dist[i_shift];
							
							c0_min_dist = -1;
							
							for(i_cell = 0; i_cell < _Cell_Dict.number_of_int_cells; i_cell++){
								
								dist = cell2point_distance(rcfd, i_layer, i_cell, x_cal);

								if(dist < min_dist){
									
									min_dist = dist;
									
									c0_min_dist = i_cell;
								}					
							}
							
							if(c0_min_dist != -1){
								
								global_uncal_cell_dist[i_shift] =  min_dist;
								
								global_uncal_cell_c0[i_shift] =    c0_min_dist;
								global_uncal_cell_node0[i_shift] = myid;
								global_uncal_cell_w0[i_shift] =    _C.volume[c0_min_dist];
								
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
					list_of_double = (double*)malloc(global_uncal_cell_count * sizeof(double));	// w0
					list_of_int =    (int*)malloc(global_uncal_cell_count * sizeof(int));		// c0
					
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

		report_info(rcfd, RC_CALIBRATION, "\n[%d] shift_from_displacement_fields: 1st_cell %d nnb_cell %d all_cell %d no_cell %d node_cell %d",

			myid, cal_1st_cell_count, cal_nnb_cell_count, cal_all_cell_count, uncal_cell_count, cal_node_cell_count);

		return rcfd->Tracer->monitor_counter[i_phase];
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

#if 1   // local vars
        int     i_cell, i_shift, i_shift_new, i_dim, i_nb, i_nnb, i_neg = 0, i_aligned, i_nb0, i_nb1, i_nb2;

        int     c0, c1, node0, node1, min_dist_id, c0_nb, c0_nnb, c0_nb0, c0_nb1, c0_nb2, c0_old;

        int     success_nb0, success_nb1, success_nb2, n_unalign, n_align_neg, n_align_pos, n_align_nb_cells, update_cell_count, pruning_count;

        int     *aligned_nb_list = NULL;

        short format = rcfd->Calibration_Dict->format;

        double  min_dist, dist, dist0, dist_c0, dist1, c0_nb0_w0, c0_nb1_w0, c0_nb2_w0, vec_align, c0_w0, w0, sum_of_weights, pruning_fraction;

        double  max_vec_align, max_ortho, vec_cross_mag, vec_align_cross, det, min_dist0, min_dist1, min_dist2;

        double  x_cal[3], vec_c0_cal[3], vec_c0_nb[3], vec_c0_nb0[3], vec_c0_nb1[3], vec_c0_nb2[3], vec_xyz[3], vec_cross[3], x_target[3];

        double  **M = NULL, **M_inv = NULL;
#endif

        switch (format){
			
			case nearest_aligned_nb_cells_format:
            {

                i_shift_new = 0;

                aligned_nb_list = (int*)malloc(rcfd->Calibration_Dict->max_number_of_aligned_nb_cells * sizeof(int));

                n_unalign = 0; n_align_neg = 0; n_align_pos = 0; update_cell_count = 0;

                for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                    // set loop vars
                    {
                        c0 =    shift[i_shift].c0;
                        node0 = shift[i_shift].node0;
                        w0 =    shift[i_shift].w0;
                        c1 =    shift[i_shift].c1;
                        node1 = shift[i_shift].node1;
						
                        loop_dim{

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

                            loop_nnb_cells(c0){

                                dist = cell2point_distance(rcfd, i_layer, _C.nnb_cell[c0][i_nnb], x_cal);

                                if(dist < min_dist){

                                    min_dist = dist;

                                    min_dist_id = _C.nnb_cell[c0][i_nnb];
                                }
                            }

                            // if interior cell, adapt c0
                            if(min_dist_id < _Cell_Dict.number_of_int_cells){

                                c0 = min_dist_id;

                                shift[i_shift].c0 = min_dist_id;
                            }
                        }

                        // vec x_c0 to x_cal
                        loop_dim{

                            vec_c0_cal[i_dim] = x_cal[i_dim] - _C.x[c0][i_dim];
                        }

                    }

                    // check if c0 == c0_min_dist
                    if(0==1){
						
						min_dist = 1.e10;
						
						min_dist_id = -1;
						
                        for(i_cell = 0; i_cell < _Cell_Dict.number_of_int_cells; i_cell++){

                            dist = cell2point_distance(rcfd, i_layer, i_cell, x_cal);

							if(dist < min_dist){

								min_dist = dist;

								min_dist_id = i_cell;
							}
						}
						
						if(min_dist_id != c0){

                            Message("\nWARNING min_dist_id != c0");
						}
                    }

                    // create list of nearest aligned cells
					if(0==1){
						
						// look for 2nd to 4th cell
						{
							loop_dim{
								
								x_target[i_dim] = _C.x[c0][i_dim] + 2.0 * vec_c0_cal[i_dim];
							}
							
							min_dist0 = 1.0e10;
							min_dist1 = 1.0e10;
							min_dist2 = 1.0e10;
							
							c0_nb0 = -1;
							c0_nb1 = -1;
							c0_nb2 = -1;
							
							loop_nnb_cells(c0){
								
								c0_nnb = _C.nnb_cell[c0][i_nnb];
								
								dist = cell2point_distance(rcfd, i_layer, c0_nnb, x_target);
								
								if(dist < min_dist0){
									
									min_dist2 = min_dist1;
									c0_nb2 = c0_nb1;

									min_dist1 = min_dist0;
									c0_nb1 = c0_nb0;
									
									min_dist0 = dist;
									c0_nb0 = c0_nnb;
								}
								else if (dist < min_dist1){
									
									min_dist2 = min_dist1;
									c0_nb2 = c0_nb1;

									min_dist1 = dist;
									c0_nb1 = c0_nnb;
								}
								else if (dist < min_dist2){
	
									min_dist2 = dist;
									c0_nb2 = c0_nnb;
								}
							}
						}
						
						// check if all cells are aligned
						{
                            if((c0_nb0 > -1) && (c0_nb1 > -1) && (c0_nb2 > -1)) 
							
								success_nb0 = 1;
						   
						    loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nb0][i_dim] - _C.x[c0][i_dim];
                            }							
							
							vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);
							
							if(vec_align <= 0.0) success_nb0 = 0;
							
						    loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nb1][i_dim] - _C.x[c0][i_dim];
                            }							
							
							vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);
							
							if(vec_align <= 0.0) success_nb0 = 0;
							
						    loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nb2][i_dim] - _C.x[c0][i_dim];
                            }							
							
							vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);
							
							if(vec_align <= 0.0) success_nb0 = 0;
							
							n_align_nb_cells = 3;
						}
					
					}
					
					// calc weights
					if(0==1){
						
                        // allocate and init M, M_inv
                        {
                            int nbytes = 3 * 3 * sizeof(double);

                            i_neg = 0;

                            M       = malloc_r_2d(3, 3);
                            M_inv   = malloc_r_2d(3, 3);

                            memset(M[0],    0, nbytes);
                            memset(M_inv[0],0, nbytes);
                        }

						loop_dim{

							vec_c0_nb0[i_dim] = _C.x[c0_nb0][i_dim] - _C.x[c0][i_dim];
							vec_c0_nb1[i_dim] = _C.x[c0_nb1][i_dim] - _C.x[c0][i_dim];
							vec_c0_nb2[i_dim] = _C.x[c0_nb2][i_dim] - _C.x[c0][i_dim];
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
								
								n_align_pos++;
							}
							else{
								
								n_align_neg++;
							}
						}

                        // free M, M_inv
                        {
                            free_r_2d(M);
                            free_r_2d(M_inv);
                        }

					}
					
					if(0==1){//if((!success_nb0) || (!success_nb1)){					

						dist_c0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

						if(dist_c0 > 0.0){

							sum_of_weights = dist_c0;

							min_dist = rcfd->Calibration_Dict->great;

							c0_nb = -1;

							loop_nnb_cells(c0){

								c0_nb = _C.nnb_cell[c0][i_nnb];

								dist = cell2point_distance(rcfd, i_layer, c0_nb, x_cal);

								if(dist < min_dist){

									min_dist = dist;
									min_dist_id = c0_nb;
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

						n_align_neg++;
					}
					
					// create list of aligned nb cells
                    {
						
                        n_align_nb_cells = 0;

                        for(i_nb = 0; i_nb < rcfd->Calibration_Dict->max_number_of_aligned_nb_cells; i_nb++){

                            aligned_nb_list[i_nb] = -1;
                        }

                        loop_nnb_cells(c0){

                            c0_nb = _C.nnb_cell[c0][i_nnb];

                            loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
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

                        if(n_align_nb_cells >= 3){

                            success_nb0 = 1;
                        }
                        else{ // average with nearest nnb cell

                            // average with nearest nnb cell, however, this doen't prevent information lock ...
                            {
                                dist_c0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

                                if(dist_c0 > 0.0){

                                    sum_of_weights = dist_c0;

                                    min_dist = rcfd->Calibration_Dict->great;

                                    c0_nb = -1;

                                    loop_nnb_cells(c0){

                                        c0_nb = _C.nnb_cell[c0][i_nnb];

                                        dist = cell2point_distance(rcfd, i_layer, c0_nb, x_cal);

                                        if(dist < min_dist){

                                            min_dist = dist;
                                            min_dist_id = c0_nb;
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
                            n_unalign ++;
                        }
                    }

                    // calculate c0_nb_weights
                    if(success_nb0){

                        // allocate and init M, M_inv
                        {
                            int nbytes = 3 * 3 * sizeof(double);

                            i_neg = 0;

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

                                loop_dim{

                                    vec_c0_nb0[i_dim] = _C.x[c0_nb0][i_dim] - _C.x[c0][i_dim];
                                    vec_c0_nb1[i_dim] = _C.x[c0_nb1][i_dim] - _C.x[c0][i_dim];
                                    vec_c0_nb2[i_dim] = _C.x[c0_nb2][i_dim] - _C.x[c0][i_dim];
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

                                n_align_pos++;
                            }
                            else{	// average with cal-nearest nnb_cell ...

                                dist_c0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

                                if(dist_c0 > 0.0){

                                    sum_of_weights = dist_c0;

                                    min_dist = rcfd->Calibration_Dict->great;

                                    c0_nb = -1;

                                    loop_nnb_cells(c0){

                                        c0_nb = _C.nnb_cell[c0][i_nnb];

                                        dist = cell2point_distance(rcfd, i_layer, c0_nb, x_cal);

                                        if(dist < min_dist){

                                            min_dist = dist;
                                            min_dist_id = c0_nb;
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

                                n_align_neg++;
								
if(myid ==1) Message("ERROR: c1 %d c0 %d x_cal %e %e %e dist_c0 %e", c1, c0, x_cal[0], x_cal[1], x_cal[2], dist_c0);								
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
                        if((number_of_shifts + i_shift_new + 3) < rcfd->Tracer->number_of_shifts[i_phase]){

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

                            report_warning(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: failed to add new shifts (list is full)", myid);

                            return i_shift_new;
                        }

                    }

                } // loop original shifts

                // free local vars
                {
                    free(aligned_nb_list);
                }

                report_print(rcfd, "\n[%d] calibrate_C2Cs: unalign %d align_neg %d align_pos %d update_cell_count %d i_new_shift %d pruning_count %d", 
				
					myid, n_unalign, n_align_neg, n_align_pos, update_cell_count, i_shift_new, pruning_count);

                return i_shift_new;
            }

#if 0
            case cartesian_cell_format: // OLD
            {
                i_shift_new = 0;

                for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                    // set loop vars
                    {
                        c0      = shift[i_shift].c0;
                        node0   = shift[i_shift].node0;
                        w0      = shift[i_shift].w0;
                        c1      = shift[i_shift].c1;
                        node1   = shift[i_shift].node1;

                        loop_dim{

                            x_cal[i_dim] = cal_coord[c1][i_dim];    // real-world coord.
                        }
                    }

                    // find nearest c0 cell, event. update c0
                    {
                        min_dist = cell2point_distance(rcfd, i_layer, c0, x_cal);

                        min_dist_id = c0;

                        loop_nb_cells(c0){

                            dist = cell2point_distance(rcfd, i_layer, _C.nb_cell[c0][i_nb], x_cal);

                            if(dist < min_dist){

                                min_dist = dist;

                                min_dist_id = _C.nb_cell[c0][i_nb];
                            }
                        }

                        // if interior cell, adapt c0
                        if(min_dist_id < _Cell_Dict.number_of_int_cells){

                            c0 = min_dist_id;

                            shift[i_shift].c0 = min_dist_id;
                        }
                    }

                    // Cartesian grid version: find most aligned c0_1, .., c0_3 cells
                    {
                        c0_nb0 = -1; c0_nb1 = -1; c0_nb2 = -1;

                        c0_nb0_w0 = -1.0; c0_nb1_w0 = -1.0; c0_nb2_w0 = -1.0;

                        loop_dim{

                            vec_c0_cal[i_dim] = x_cal[i_dim] - _C.x[c0][i_dim];
                        }

                        loop_nb_cells(c0){

                            c0_nb = _C.nb_cell[c0][i_nb];

                            loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];

                                if(fabs(vec_c0_nb[i_dim]) < rcfd->Calibration_Dict->small){

                                    vec_c0_nb[i_dim] = 0.0;
                                }
                            }

                            vec_align = vector_alignment(vec_c0_cal, vec_c0_nb);

                            if(vec_align > 0.0){

                                // x-aligned c0_nb0
                                {
                                    vec_xyz[0] = vec_c0_cal[0]; vec_xyz[1] = 0.0; vec_xyz[2] = 0.0;

                                    vec_align = vector_alignment(vec_c0_nb, vec_xyz);

                                    if(vec_align > 0.0){

                                        c0_nb0 = c0_nb;

                                        c0_nb0_w0 = fabs(vec_c0_cal[0]) / vector_magnitude(vec_c0_nb);
                                    }
                                }

                                // y-aligned c0_nb1
                                {
                                    vec_xyz[0] = 0.0; vec_xyz[1] = vec_c0_cal[1]; vec_xyz[2] = 0.0;

                                    vec_align = vector_alignment(vec_c0_nb, vec_xyz);

                                    if(vec_align > 0.0){

                                        c0_nb1 = c0_nb;

                                        c0_nb1_w0 = fabs(vec_c0_cal[1]) / vector_magnitude(vec_c0_nb);
                                    }
                                }

                                // z-aligned c0_nb2
                                {
                                    vec_xyz[0] = 0.0; vec_xyz[1] = 0.0; vec_xyz[2] = vec_c0_cal[2];

                                    vec_align = vector_alignment(vec_c0_nb, vec_xyz);

                                    if(vec_align > 0.0){

                                        c0_nb2 = c0_nb;

                                        c0_nb2_w0 = fabs(vec_c0_cal[2]) / vector_magnitude(vec_c0_nb);
                                    }
                                }
                            }
                        }

                        c0_w0 = 1.0 - (c0_nb0_w0 + c0_nb1_w0 +c0_nb2_w0);
                    }

                    // event. add new C2Cs
                    {
                        if((c0_nb0 > -1) && (c0_nb1 > -1) && (c0_nb2 > -1)){

                            if((c0_nb0_w0 > 0.0) && (c0_nb1_w0 > 0.0) && (c0_nb2_w0 > 0.0)){

                                if((number_of_shifts + i_shift_new + 3) < rcfd->Tracer->number_of_shifts[i_phase]){

                                    shift[i_shift].w0 = w0 * c0_w0;     // w0 could be negative ...

                                    shift[(number_of_shifts + i_shift_new)].c0      = c0_nb0;
                                    shift[(number_of_shifts + i_shift_new)].w0      = w0 * c0_nb0_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0   = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1      = c1;
                                    shift[(number_of_shifts + i_shift_new)].node1   = node1;

                                    i_shift_new ++;

                                    shift[(number_of_shifts + i_shift_new)].c0      = c0_nb1;
                                    shift[(number_of_shifts + i_shift_new)].w0      = w0 * c0_nb1_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0   = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1      = c1;
                                    shift[(number_of_shifts + i_shift_new)].node1   = node1;

                                    i_shift_new ++;

                                    shift[(number_of_shifts + i_shift_new)].c0      = c0_nb2;
                                    shift[(number_of_shifts + i_shift_new)].w0      = w0 * c0_nb2_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0   = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1      = c1;
                                    shift[(number_of_shifts + i_shift_new)].node1   = node1;

                                    i_shift_new ++;
                                }
                                else{

                                    report_warning(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: failed to add new shifts (list is full)", myid);
                                    return i_shift_new;
                                }
                            }
                            else{

                                report_info(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: failed to find weights for c0 = %d shifts", myid, c0);
                            }
                        }
                        else{

                            report_info(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: failed to find neighbors for c0 = %d shifts", myid, c0);
                        }
                    }
                }

                return i_shift_new;
            }

            case arbitrary_cell_format: // OLD
            {

                i_shift_new = 0;

                for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                    // set loop vars
                    {
                        c0      = shift[i_shift].c0;
                        node0   = shift[i_shift].node0;
                        w0      = shift[i_shift].w0;
                        c1      = shift[i_shift].c1;
                        node1   = shift[i_shift].node1;

                        loop_dim{

                            x_cal[i_dim] = cal_coord[c1][i_dim];    // real-world coord.
                        }

                        success_nb0 = 0;
                        success_nb1 = 0;
                        success_nb2 = 0;
                    }

                    // find nearest c0 cell, event. update c0
                    {
                        min_dist = cell2point_distance(rcfd, i_layer, c0, x_cal);

                        min_dist_id = c0;

                        c0_old = -1;

                        while(c0 != c0_old){

                            c0_old = c0;

                            loop_nnb_cells(c0){

                                dist = cell2point_distance(rcfd, i_layer, _C.nnb_cell[c0][i_nnb], x_cal);

                                if(dist < min_dist){

                                    min_dist = dist;

                                    min_dist_id = _C.nnb_cell[c0][i_nnb];
                                }
                            }

                            // if interior cell, adapt c0
                            if(min_dist_id < _Cell_Dict.number_of_int_cells){

                                c0 = min_dist_id;

                                shift[i_shift].c0 = min_dist_id;
                            }
                        }

                        // vec x_c0 to x_cal
                        loop_dim{

                            vec_c0_cal[i_dim] = x_cal[i_dim] - _C.x[c0][i_dim];
                        }

                    }

                    // find most aligned c0_nb0 cell
                    {
                        c0_nb0 = -1;

                        max_vec_align = 0.0;

                        i_aligned = 0;

                        loop_nnb_cells(c0){

                            c0_nb = _C.nnb_cell[c0][i_nnb];

                            loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                            }

                            vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                            if(vec_align > 0.0){

                                i_aligned ++;
                            }

                            if(vec_align > max_vec_align){

                                max_vec_align = vec_align;

                                c0_nb0 = c0_nb;
                            }
                        }

                        if(c0_nb0 > -1){

                            loop_dim{

                                vec_c0_nb0[i_dim] = _C.x[c0_nb0][i_dim] - _C.x[c0][i_dim];

                                if(fabs(vec_c0_nb0[i_dim]) < rcfd->Calibration_Dict->small){

                                    vec_c0_nb0[i_dim] = 0.0;
                                }

                                success_nb0 = 1;
                            }

                        }
                        else

                            report_info(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: c0 = %d doesn't have an aligned neighbour", myid, c0);
                    }

                    // find most ortogonal c0_nb1 cell
                    if(success_nb0){

                        max_ortho = 0.0;

                        c0_nb1 = -1;

                        loop_nnb_cells(c0){

                            c0_nb = _C.nnb_cell[c0][i_nnb];

                            if(c0_nb != c0_nb0){

                                loop_dim{

                                    vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                                }

                                vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                                vector_cross_product(vec_c0_nb0, vec_c0_nb, vec_cross);

                                vec_cross_mag = vector_magnitude(vec_cross);

                                if((vec_align > 0.0) && (vec_cross_mag > max_ortho)){

                                    max_ortho = vec_cross_mag;

                                    c0_nb1 = c0_nb;
                                }
                            }
                        }

                        if(c0_nb1 > -1){

                            loop_dim{

                                vec_c0_nb1[i_dim] = _C.x[c0_nb1][i_dim] - _C.x[c0][i_dim];

                                if(fabs(vec_c0_nb1[i_dim]) < rcfd->Calibration_Dict->small){

                                    vec_c0_nb1[i_dim] = 0.0;
                                }

                                success_nb1 = 1;
                            }
                        }
                        else

                            report_info(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: c0 = %d doesn't have an c0_nb1 neighbour", myid, c0);
                    }

                    // find most ortogonal c0_nb2 cell
                    if(success_nb1){

                        max_ortho = 0.0;

                        c0_nb2 = -1;

                        loop_nnb_cells(c0){

                            c0_nb = _C.nnb_cell[c0][i_nnb];

                            if((c0_nb != c0_nb0) && (c0_nb != c0_nb1)){

                                loop_dim{

                                    vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                                }

                                vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                                vector_cross_product(vec_c0_nb0, vec_c0_nb1, vec_cross);

                                vec_align_cross = fabs(vector_alignment(vec_c0_nb, vec_cross));

                                if((vec_align > 0.0) && (vec_align_cross > max_ortho)){

                                    max_ortho = vec_align_cross;

                                    c0_nb2 = c0_nb;
                                }
                            }
                        }

                        if(c0_nb2 > -1){

                            loop_dim{

                                vec_c0_nb2[i_dim] = _C.x[c0_nb2][i_dim] - _C.x[c0][i_dim];

                                if(fabs(vec_c0_nb2[i_dim]) < rcfd->Calibration_Dict->small){

                                    vec_c0_nb2[i_dim] = 0.0;
                                }

                                success_nb2 = 1;
                            }
                        }
                        else

                            report_info(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: c0 = %d doesn't have an c0_nb2 neighbour", myid, c0);
                    }

                    // calculate c0_nb_weights and add define new C2Cs
                    if(success_nb2){

                        // allocate and init M, M_inv
                        {
                            int nbytes = 3 * 3 * sizeof(double);

                            M       = malloc_r_2d(3, 3);
                            M_inv   = malloc_r_2d(3, 3);

                            memset(M[0],    0, nbytes);
                            memset(M_inv[0],0, nbytes);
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

                                c0_w0 = 1.0 - (c0_nb0_w0 + c0_nb1_w0 +c0_nb2_w0);
                            }
                            else{

                                c0_nb0_w0 = -1.0;
                                c0_nb1_w0 = -1.0;
                                c0_nb2_w0 = -1.0;

                                c0_w0 = -1.0;
                            }

                        }

                        // free M, M_inv
                        {
                            free_r_2d(M);
                            free_r_2d(M_inv);
                        }

                    }

                    // event. add new C2Cs
                    {

                        if(success_nb2){

                            if((c0_w0 < 0.0) || (c0_nb0_w0 < 0.0) || (c0_nb1_w0 < 0.0) || (c0_nb2_w0 < 0.0)){

                                i_neg++;
                            }

                            if(det != 0.0){

                                if((number_of_shifts + i_shift_new + 3) < rcfd->Tracer->number_of_shifts[i_phase]){

                                    if(c0_w0 < 0.0){

                                        c0_w0 = 0.0;
                                    }

                                    shift[i_shift].w0 = w0 * c0_w0;

                                    if(c0_nb0_w0 > 0.0){

                                        shift[(number_of_shifts + i_shift_new)].c0      = c0_nb0;
                                        shift[(number_of_shifts + i_shift_new)].w0      = w0 * c0_nb0_w0;
                                        shift[(number_of_shifts + i_shift_new)].node0   = node0;
                                        shift[(number_of_shifts + i_shift_new)].c1      = c1;
                                        shift[(number_of_shifts + i_shift_new)].node1   = node1;

                                        i_shift_new ++;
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

                                    report_warning(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: failed to add new shifts (list is full)", myid);
                                    return i_shift_new;
                                }
                            }
                            else{

                                report_info(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: failed to find weights for c0 = %d shifts", myid, c0);
                            }
                        }
                        else if (success_nb0){

                            // calc weights by averaging distances
                            {
                                dist0 = cell2point_distance(rcfd, i_layer, c0, x_cal);
                                dist1 = cell2point_distance(rcfd, i_layer, c0_nb0, x_cal);

                                if((dist0 + dist1) > rcfd->Calibration_Dict->small){

                                    c0_w0 = dist1 / (dist0 + dist1);

                                    c0_nb0_w0 = dist0 / (dist0 + dist1);
                                }
                                else{

                                    c0_w0 = 1.0;

                                    c0_nb0_w0 = 0.0;
                                }
                            }

                            // add new shift
                            {
                                if((c0_w0 < 0.0) || (c0_nb0_w0 < 0.0)){

                                    i_neg++;
                                }

                                if((number_of_shifts + i_shift_new + 1) < rcfd->Tracer->number_of_shifts[i_phase]){

                                    if(c0_nb0_w0 > 0.0){

                                        shift[i_shift].w0 = w0 * c0_w0;

                                        shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb0;
                                        shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb0_w0;
                                        shift[(number_of_shifts + i_shift_new)].node0 = node0;
                                        shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                                        shift[(number_of_shifts + i_shift_new)].node1 = node1;

                                        i_shift_new++;
                                    }
                                }
                                else{

                                    report_warning(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: failed to add new shifts (list is full)", myid);
                                    return i_shift_new;
                                }
                            }
                        }

                        else{

                            report_info(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: failed to find any neighbors for c0 = %d shifts", myid, c0);
                        }
                    }

                }

                report_debug(rcfd, RC_CALIBRATION, "[%d] calibrate_C2Cs: i_neg %d", myid, i_neg);

                return i_shift_new;
            }

            case weighted_distances_format:
            {
#if 0
                // loop over aligned nb cells and generate new C2Cs with averaged weights
                if(0==1){

                    loop_dim{

                        vec_c0_cal[i_dim] = x_cal[i_dim] - _C.x[c0][i_dim];
                    }

                    dist_c0_nbs = (double*)malloc(_C.number_of_nb_cells[c0] * sizeof(double));

                    w_c0_nbs = (double*)malloc(_C.number_of_nb_cells[c0] * sizeof(double));

                    c0_nbs = (int*)malloc(_C.number_of_nb_cells[c0] * sizeof(int));

                    loop_nb_cells(c0){

                        dist_c0_nbs[i_nb] = -1.0;

                        w_c0_nbs[i_nb] = -1.0;

                        c0_nbs[i_nb] = -1;
                    }

                    dist_c0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

                    w_c0 = 1.0;

                    if(dist_c0 > 0.0){

                        // alloc weigh_ratio, c0_nbs based on number_of_nb_cells

                        sum_of_weights = 1.0 / dist_c0;

                        loop_nb_cells(c0){

                            c0_nbs[i_nb] = _C.nb_cell[c0][i_nb];

                            loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nbs[i_nb]][i_dim] - _C.x[c0][i_dim];
                            }

                            vec_align = vector_alignment(vec_c0_cal, vec_c0_nb);

                            if(vec_align > 0.0){

                                dist_c0_nbs[i_nb] = cell2point_distance(rcfd, i_layer, c0_nbs[i_nb], x_cal);

                                if(dist_c0_nbs[i_nb] > 0.0){

                                    sum_of_weights += 1.0 / dist_c0_nbs[i_nb];
                                }

                                _C.user[c1][19] += 1.0;
                            }
                        }

                        w_c0 = (1.0 / dist_c0) / sum_of_weights;

                        loop_nb_cells(c0){

                            if(dist_c0_nbs[i_nb] > 0.0){

                                w_c0_nbs[i_nb] = (1.0 / dist_c0_nbs[i_nb]) / sum_of_weights;
                            }
                        }
                    }

                    // adapt existing tracer and add new one
                    if(1 == 1){

                        // change existing tracer
                        {
                            rcfd->Tracer->shifts[i_phase][i_tracer].w0 = w0 * w_c0;
                        }

                        // add new tracers
                        loop_nb_cells(c0){

                            if((c0_nbs[i_nb] > -1) && (w_c0_nbs[i_nb] > 0.0)){

                                i_tracer_new = rcfd->Tracer->monitor_counter[i_phase];

                                rcfd->Tracer->shifts[i_phase][i_tracer_new].c0 = c0_nbs[i_nb];
                                rcfd->Tracer->shifts[i_phase][i_tracer_new].w0 = w0 * w_c0_nbs[i_nb];
                                rcfd->Tracer->shifts[i_phase][i_tracer_new].node0 = node0;
                                rcfd->Tracer->shifts[i_phase][i_tracer_new].c1 = c1;
                                rcfd->Tracer->shifts[i_phase][i_tracer_new].node1 = node1;

                                rcfd->Tracer->monitor_counter[i_phase] ++;
                            }
                        }
                    }

                    free(c0_nbs);
                    free(w_c0_nbs);
                    free(dist_c0_nbs);
                }
#endif
            }

#endif      
		}
#endif // RP_NODE

        return 0;
    }
	
	void shift_write(rCFD_type* rcfd)
	{
		
	}

#endif // RCFD_SHIFT
