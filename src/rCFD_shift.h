/******************************************************************************
 * @internal
 * @file        rCFD_shift.h
 * @copyright   (C) 2023
 *              Particulate Flow Modelling,
 *              Johannes Kepler University, Linz, Austria
 * @website     www.particulate-flow.at
 * @authors     Stefan Pirker
 *****************************************************************************/

#ifndef RCFD_SHIFT
#define RCFD_SHIFT

#include "rCFD_post.h"
#include "rCFD_parallel.h"
#include "rCFD_utilities.h"

/**
 * @brief Allocates memory for member lists of a specific cell-to-cell shift struct
 *
 * @param rcfd           pointer to previously created rCFD instance 
 * @param shifts         pointer to C2C_type
 * @param shifts_count   length of list of shifts
 * @return 0 is success or -1 if error
 */
int shift_initialize_lists(rCFD_type* rcfd, C2C_Shift_type* shifts)
{
#if RP_NODE
    shifts->c0 =        NULL;
    shifts->node0 =     NULL;
    shifts->node0char = NULL;
    shifts->c1 =        NULL;
    shifts->node1 =     NULL;
    shifts->w0 =        NULL;
    shifts->w0char =    NULL;
    
    shifts->dist =      NULL;
    shifts->c0_coords = NULL;
    shifts->displ =     NULL;
    
    shifts->shifts_count = 0;
    shifts->valid_shifts_count = 0;
    
    return 0;
#endif

    return -1;
}

/**
 * @brief Allocates memory for member lists of a specific cell-to-cell shift struct
 *
 * @param rcfd           pointer to previously created rCFD instance 
 * @param shifts         pointer to C2C_type
 * @param shifts_count   length of list of shifts
 * @return 0 is success or -1 if error
 */
int shift_allocate_lists(rCFD_type* rcfd, C2C_Shift_type* shifts, int shifts_count, int shifts_type)
{
#if RP_NODE
 
    if(shifts_count < 0){

        return -1;
    }

    if(shifts_count == 0){
        
        shift_initialize_lists(rcfd, shifts);
        
        shifts->shifts_count =       0;
        shifts->valid_shifts_count = 0;

        return 0;
    }

    shift_initialize_lists(rcfd, shifts); // sets NULL ptrs

    shifts->shifts_count = shifts_count;

    int shift_format = rcfd->Solver_Dict->C2C_shift_format;
    
    if(shifts_type == RCFD_SHIFT_TYPE_PREPARATION){
        
        shifts->c0 =    malloc(shifts_count * sizeof(int));
        shifts->node0 = malloc(shifts_count * sizeof(int));
        shifts->c1 =    malloc(shifts_count * sizeof(int));
        shifts->node1 = malloc(shifts_count * sizeof(int));
        shifts->w0 =    malloc(shifts_count * sizeof(double));
        shifts->dist =  malloc(shifts_count * sizeof(double));
        
        shifts->c0_coords = malloc_r_2d(shifts_count, 3);
        shifts->displ =     malloc_r_2d(shifts_count, 3);

        return 0;
    }
    
    if((shifts_type == RCFD_SHIFT_TYPE_INSIDE ) ||
       (shifts_type == RCFD_SHIFT_TYPE_UNKNOWN)){
        
        shifts->c0 = malloc(shifts_count * sizeof(int));
        shifts->c1 = malloc(shifts_count * sizeof(int));        
        
        switch (shift_format){
            
            case RCFD_SHIFT_C0_N0_C1_N1_W0:
            {
                shifts->node0 = malloc(shifts_count * sizeof(int));
                shifts->node1 = malloc(shifts_count * sizeof(int));
                shifts->w0 =    malloc(shifts_count * sizeof(double));

                break;
            }
            case RCFD_SHIFT_C0_N0_C1_W0:
            {
                shifts->node0 = malloc(shifts_count * sizeof(int));
                shifts->w0 =    malloc(shifts_count * sizeof(double));
                
                break;
            }
            case RCFD_SHIFT_C0_N0_C1_W0CHAR:
            case RCFD_SHIFT_C0_N0CHAR_C1_W0CHAR:
            {
                shifts->w0char =    malloc(shifts_count * sizeof(unsigned char));
                
                break;
            }
        }
    }
    
    if((shifts_type == RCFD_SHIFT_TYPE_INCOMING) ||
       (shifts_type == RCFD_SHIFT_TYPE_OUTGOING)){
        
        shifts->c0 =    malloc(shifts_count * sizeof(int));
        shifts->c1 =    malloc(shifts_count * sizeof(int));     
        
        switch (shift_format){
            
            case RCFD_SHIFT_C0_N0_C1_N1_W0:
            {
                shifts->node0 = malloc(shifts_count * sizeof(int));
                shifts->node1 = malloc(shifts_count * sizeof(int));
                shifts->w0 =    malloc(shifts_count * sizeof(double));

                break;
            }
            case RCFD_SHIFT_C0_N0_C1_W0:
            {
                shifts->node0 = malloc(shifts_count * sizeof(int));
                shifts->w0 =    malloc(shifts_count * sizeof(double));
                
                break;
            }
            case RCFD_SHIFT_C0_N0_C1_W0CHAR:
            {
                shifts->node0 =  malloc(shifts_count * sizeof(int));
                shifts->w0char = malloc(shifts_count * sizeof(unsigned char));

                break;
            }
            case RCFD_SHIFT_C0_N0CHAR_C1_W0CHAR:
            {
                shifts->node0char = malloc(shifts_count * sizeof(unsigned char));
                shifts->w0char =    malloc(shifts_count * sizeof(unsigned char));

                break;
            }               
        }
    }   
    
#endif  
    return -1;
}

/**
 * @brief Allocates memory for cell-to-cell shifts for RCFD_MODE_RUN
 *
 * @param rcfd   pointer to previously created rCFD instance
 * @return 0 if success or -1 if error
 */
int shift_allocate_run(rCFD_type *rcfd)
{
#if RP_NODE
    rcfd->C2C = NULL;

    if (rcfd->Solver_Dict->mode == RCFD_MODE_RUN){
        
        int state_count =  rcfd->Solver_Dict->number_of_states;
        int phase_count =  rcfd->Solver_Dict->number_of_phases;
        int frame_count =  rcfd->Solver_Dict->number_of_frames;
        int layer_count =  rcfd->Solver_Dict->number_of_layers;

        if((state_count  <= 0) ||
           (phase_count  <= 0) ||
           (frame_count  <= 0) ||
           (layer_count  <= 0))     return -1;
        
        rcfd->C2C = malloc(state_count * sizeof(C2C_type***));
        
        int i_state, i_phase, i_frame, i_layer;
        
        for(i_state = 0; i_state < state_count; i_state++){
            
            rcfd->C2C[i_state] = malloc(phase_count * sizeof(C2C_type**));
        
            for(i_phase = 0; i_phase < phase_count; i_phase++){
                
                rcfd->C2C[i_state][i_phase] = malloc(frame_count * sizeof(C2C_type*));
                
                for(i_frame = 0; i_frame < frame_count; i_frame++){
                
                    rcfd->C2C[i_state][i_phase][i_frame] = malloc(layer_count * sizeof(C2C_type));
                
                    for(i_layer = 0; i_layer < layer_count; i_layer++){
                        
                        rcfd->C2C[i_state][i_phase][i_frame][i_layer].shifts_to_node_count = malloc(compute_node_count * sizeof(int));
                    }
                }
            }
        }
    }
    
    return 0;
#endif
    return -1;
}

/**
 * @brief Copies one cell-to-cell shift from source list to destination list
 *
 * @param rcfd          pointer to previously created rCFD instance 
 * @param destination   destination shift list
 * @param dest_index    index in destination shift list (privious entry will be overwritten)
 * @param source        source shift list
 * @param source_index  index in source shift list
 */
int shift_copy_one_in_list(rCFD_type* rcfd, C2C_Shift_type *dest, int dest_index, C2C_Shift_type *source, int source_index, int shift_type)
{
#if RP_NODE

    if(!dest) return -1;

    if( (dest_index   >= dest->   shifts_count) ||
        (source_index >= source-> shifts_count) ||
        (dest_index   <  0) ||
        (source_index <  0)){

        return -1;
    }

    if(shift_type == RCFD_SHIFT_TYPE_PREPARATION){

        int i_dim;
        
        dest->c0    [dest_index] = source->c0    [source_index];
        dest->node0 [dest_index] = source->node0 [source_index];        
        dest->c1    [dest_index] = source->c1    [source_index];
        dest->node1 [dest_index] = source->node1 [source_index];
        dest->w0    [dest_index] = source->w0    [source_index];
        dest->dist  [dest_index] = source->dist  [source_index];
        
        for(i_dim = 0; i_dim < 3; i_dim++){
            
            dest->c0_coords [dest_index][i_dim] = source->c0_coords [source_index][i_dim];
            dest->displ     [dest_index][i_dim] = source->displ     [source_index][i_dim];
        }
    }

    if((shift_type == RCFD_SHIFT_TYPE_INCOMING) ||
       (shift_type == RCFD_SHIFT_TYPE_OUTGOING)){
    
        int shift_format = rcfd->Solver_Dict->C2C_shift_format;
        
        dest->c0 [dest_index] = source->c0 [source_index];
        dest->c1 [dest_index] = source->c1 [source_index];
        
        if( (shift_format == RCFD_SHIFT_C0_N0_C1_N1_W0)  ||
            (shift_format == RCFD_SHIFT_C0_N0_C1_W0)     ||
            (shift_format == RCFD_SHIFT_C0_N0_C1_W0CHAR)){
            
            dest->node0 [dest_index] = source->node0 [source_index];
        }
        else{
            
            dest->node0char [dest_index] = source->node0char [source_index];    
        }

        if( (shift_format == RCFD_SHIFT_C0_N0_C1_W0CHAR)     ||
            (shift_format == RCFD_SHIFT_C0_N0CHAR_C1_W0CHAR)){
            
            dest->w0char [dest_index] = source->w0char [source_index];  
        }
        else{
            
            dest->w0 [dest_index] = source->w0 [source_index];  
        }
    }

    return 0;

#endif  
    return -1;
}

/**
 * @brief Copies sequence cell-to-cell shifts from source list to destination list
 *
 * @param rcfd          pointer to previously created rCFD instance 
 * @param destination   destination shift list
 * @param dest_index    start index in destination shift list
 * @param source        source shift list
 * @param source_index  start index in source shift list
 * @param sequence_len  length of sequence
 */
int shift_copy_sequence_in_list(rCFD_type* rcfd, 
                                C2C_Shift_type *dest, int dest_index, 
                                C2C_Shift_type *source, int source_index, int sequence_len, 
                                int shift_type)
{
#if RP_NODE

    if( ((dest_index   + sequence_len) >= dest->   shifts_count) ||
        ((source_index + sequence_len) >= source-> shifts_count) ||
        (dest_index   <  0) ||
        (source_index <  0) ||
        (sequence_len <  0)){
            
        return -1;
    }

    if(shift_type == RCFD_SHIFT_TYPE_PREPARATION){
        
        int i_shift, i_dim;
    
        for(i_shift = 0; i_shift < sequence_len; i_shift++){
                
            dest->c0       [dest_index+i_shift] = source->c0       [source_index+i_shift];
            dest->node0    [dest_index+i_shift] = source->node0    [source_index+i_shift];
            dest->c1       [dest_index+i_shift] = source->c1       [source_index+i_shift];
            dest->node1    [dest_index+i_shift] = source->node1    [source_index+i_shift];
            dest->w0       [dest_index+i_shift] = source->w0       [source_index+i_shift];
            dest->dist     [dest_index+i_shift] = source->dist     [source_index+i_shift];
            
            for(i_dim = 0; i_dim < 3; i_dim++){
                
                dest->c0_coords[dest_index+i_shift][i_dim] = source->c0_coords[source_index+i_shift][i_dim];
                dest->displ    [dest_index+i_shift][i_dim] = source->displ    [source_index+i_shift][i_dim];
            }
        }

    }
    
    return 0;

#endif
    return -1;
}

int shift_check_shift_index_error(rCFD_type* rcfd, C2C_Shift_type *shift, int i_shift, int shift_type)
{
#if RP_NODE

    if(!shift) return 1;
    
    if( (shift->shifts_count <= 0) ||
        (shift->valid_shifts_count < 0) ||
        (shift->shifts_count < shift->valid_shifts_count))  return 1;

    if( (i_shift < 0) ||
        (i_shift >= shift->valid_shifts_count)) return 1;
        
    if(shift_type == RCFD_SHIFT_TYPE_PREPARATION){
        
        int i_layer = rcfd_get_current_layer(rcfd);
        
        if((shift->c0   [i_shift] < 0) || (shift->c0   [i_shift] >= _CELL_DICT(i_layer).number_of_cells)) return 1;
        if((shift->node0[i_shift] < 0) || (shift->node0[i_shift] >= compute_node_count                 )) return 1;
        if((shift->c1   [i_shift] < 0) || (shift->c1   [i_shift] >= _CELL_DICT(i_layer).number_of_cells)) return 1;
        if((shift->node1[i_shift] < 0) || (shift->node1[i_shift] >= compute_node_count                 )) return 1;
        if((shift->c1   [i_shift] < 0) || (shift->c1   [i_shift] >= _CELL_DICT(i_layer).number_of_cells)) return 1;
        if (shift->w0   [i_shift] < 0.0) return 1;
        if (shift->dist [i_shift] < 0.0) return 1;
        
        // no checks for co_coords, displ
        
        return 0;
    }
#endif
    return 1;
}

int shift_check_shift_error(rCFD_type* rcfd, C2C_Shift_type *shift, int shift_type)
{
#if RP_NODE

    if(!shift) return -1;
    
    if( (shift->shifts_count <= 0) ||
        (shift->valid_shifts_count < 0) ||
        (shift->shifts_count < shift->valid_shifts_count))  return -1;

    if(shift_type == RCFD_SHIFT_TYPE_PREPARATION){
        
        if(!shift->c0   ) return -1;
        if(!shift->node0) return -1;
        if(!shift->c1   ) return -1;
        if(!shift->node1) return -1;
        if(!shift->w0   ) return -1;
        if(!shift->dist ) return -1;

        if(!shift->c0_coords    ) return -1;
        if(!shift->displ        ) return -1;
        if(!shift->c0_coords[0] ) return -1;
        if(!shift->displ[0]     ) return -1;

        int i_shift, error_count = 0;
        
        for(i_shift = 0; i_shift < shift->valid_shifts_count; i_shift++){
    
            error_count += shift_check_shift_index_error(rcfd, shift, i_shift, shift_type);
        }
    
        return error_count;
    }
#endif
    return -1;
}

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

            for(i_state = 0; i_state < rcfd->Solver_Dict->number_of_states; i_state++){

                for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                    /* try to open file[state][phase] */
                    {
                        sprintf(filename,"%s_%d_%d_%d", rcfd->File_Dict->C2C_filename, i_state, i_phase, myid);

                        fi = fopen(filename,"r");
                    }

                    /* read C2Cs per [state, phase, frame] */
                    if(fi){

                        for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                            /* B.1. initializations per frame */
                            {
                                i_read = 0; i_read_int = 0; i_read_incoming = 0;

                                for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

                                    i_island_int[i_island] = 0;
                                    i_island_incoming[i_island] = 0;
                                }
                            }

                            /* B.2. allocate tmp_C2Cs, read tmp_C2Cs, count indices */
                            {
                                fscanf(fi,"%d \n",&tmp_C2Cs.number_of_shifts);

                                /* in future, we might read this from file */
                                tmp_C2Cs.format = RCFD_SHIFT_C0_N0_C1_N1_W0;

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

                                    for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

                                        tmp_C2Cs.island_offsets[i_island] =     0;
                                        tmp_C2Cs.island_offsets_in[i_island] =  0;
                                    }
                                }

                                /* fill tmp_C2Cs and monitor indices */
                                for(i_shift = 0; i_shift < tmp_C2Cs.number_of_shifts; i_shift++){

                                    if((i_shift % rcfd->Solver_Dict->C2C_loading_reduction) == 0){

                                        if(tmp_C2Cs.format == RCFD_SHIFT_C0_N0_C1_N1_W0){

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

                                        if(tmp_C2Cs.format == RCFD_SHIFT_C0_N0_C1_N1_W0){

                                            fscanf(fi,"%d %d %d %d %le\n", &i_tmp, &i_tmp, &i_tmp, &i_tmp, &tmp);
                                        }
                                    }
                                }
                            }

                            /* B.3 set i_read_outgoing, set island indices */
                            {
                                tmp_C2Cs.island_offsets[0] =        0;
                                tmp_C2Cs.island_offsets_in[0] =     0;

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

                                    total_number_of_C2Cs_read +=  rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts[0]
                                                                + rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts_in[0];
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

                for(i_state = 0; i_state < rcfd->Solver_Dict->number_of_states; i_state++){

                    for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                        for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                            i_layer = 0;

                            while((i_layer + 1) < rcfd->Solver_Dict->number_of_layers){

                                /* D.1 fill shifts of (i_layer + 1) */
                                {
                                    /* TODO remove doublets */
                                    number_of_shifts = rcfd->C2Cs[i_state][i_phase][i_frame].number_of_shifts[i_layer];
                                    number_of_shifts_in_upper_layer = 0;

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

                                        report_debug(rcfd, RCFD_REPORT_CATEGORY_READ_DB,
                                                     "[%d] D.2: i_layer %d, number_of_shifts %d/%d",
                                                     myid, i_layer, number_of_shifts, number_of_shifts_in_upper_layer);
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

                for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                    data0 = _C(i_layer).data[i_phase][c0][i_data];

                    _C(i_layer).data_shift[i_phase][c1][i_data] =
                        (w0 * data0 + _C(i_layer).weight_after_shift[c1] * _C(i_layer).data_shift[i_phase][c1][i_data])/
                        (w0         + _C(i_layer).weight_after_shift[c1]);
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

        if(i_layer > 0)
            return; // TODO: implement for layer>0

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
        if(i_layer > 0)
            return; // TODO: implement for layer>0

        i_frame = rcfd->Rec->global_frame;

        if(rcfd->Solver_Dict->shifts_from_displacement_fields_on){   // waterproof C2C patterns

            number_of_unhit_cells = 0;
        }
        else{

            number_of_unhit_cells = 1;
        }

        number_of_fill_loops = 0;

        // fill holes with data_shift
        while((number_of_unhit_cells > 0) && (number_of_fill_loops < rcfd->Solver_Dict->max_fill_loops)){

            number_of_fill_loops++;

            /* fill holes by face swaps */
            for(i_face = 0; i_face < _FACE_DICT(i_layer).number_of_int_faces; i_face++){

                c0 = _F(i_layer).c0[i_face];
                c1 = _F(i_layer).c1[i_face];

                // swap c0, c1
                if((_C(i_layer).weight_after_shift[c0] > 0.)&&(_C(i_layer).weight_after_shift[c1] == 0.0)){

                    c = c0; c0 = c1; c1 = c;
                }

                if((_C(i_layer).weight_after_shift[c1] > 0.)&&(_C(i_layer).weight_after_shift[c0] == 0.0)){

                    // fill c0 with c1 data
                    for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++){

                        _C(i_layer).data_swap[i_phase][c0][i_data] =  (
                                                                          _C(i_layer).weight_after_shift[c1]
                                                                        * _C(i_layer).data_shift[i_phase][c1][i_data]
                                                                        + _C(i_layer).weight_after_swap[c0]
                                                                        * _C(i_layer).data_swap[i_phase][c0][i_data]
                                                                      )
                                                                      /
                                                                      (
                                                                          _C(i_layer).weight_after_shift[c1]
                                                                        + _C(i_layer).weight_after_swap[c0]
                                                                      );
                    }

                    _C(i_layer).weight_after_swap[c0] += _C(i_layer).weight_after_shift[c1];
                }
            }

            number_of_unhit_cells = 0;

            for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                if(_C(i_layer).weight_after_swap[i_cell] > 0.0){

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
        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

            if((rcfd->Solver_Dict->shifts_from_displacement_fields_on) || (_C(i_layer).weight_after_shift[i_cell] > 0.0)){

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

            rcfd->Tracer->monitor_counter[i_phase]++;
        }
        else{

            report_warning(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                           "[%d] shift_add_to_list: shift_count %d out of range",
                           myid, shift_count);
        }
#endif
    }

    int shift_from_displacement_fields(rCFD_type* rcfd, int i_layer, int i_phase)
    {
#if RP_NODE

#define LOCAL_DEBUG 0

#if 1
        int     i_dim, i_cell, i_cell2, i_nnb, i_node, i_shift;
        int     cal_1st_cell_count, cal_next_neigh_cell_count, cal_all_cell_count, uncal_cell_count, cal_node_cell_count, tmp_count = 0, global_uncal_cell_count;
        int     cal_cell_found, c0, node0, c1, node1, c0_nnb_min_dist, c0_nnb, c0_min_dist, index_in_global_list;
        int     *uncal_cell_c0 = NULL, *uncal_cell_node0 = NULL, *uncal_cell_c1 = NULL, *uncal_cell_node1 = NULL, *list_of_int = NULL;
        int     *global_uncal_cell_c0 = NULL, *global_uncal_cell_node0 = NULL, *global_uncal_cell_c1 = NULL, *global_uncal_cell_node1 = NULL;
        double  dist_sq, min_dist_sq, w0;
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
            cal_next_neigh_cell_count = 0;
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

                        x_cal[i_dim] = _C(i_layer).cfd_displ[i_phase][i_cell][i_dim];
                    }

                    c1 = i_cell;
                }

                // check nnb cells of _C(i_layer).cal_cell_id
                if(!cal_cell_found){

                    c0_nnb_min_dist = c1;

                    min_dist_sq = cell2point_distance_sq(rcfd, i_layer, c0_nnb_min_dist, x_cal);

                    for(i_nnb = 0; i_nnb < _C(i_layer).number_of_next_neigh_cells[c1]; i_nnb++){

                        c0_nnb = _C(i_layer).next_neigh_cell[c1][i_nnb];

                        if(_C(i_layer).vof[0][c0_nnb][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                            dist_sq = cell2point_distance_sq(rcfd, i_layer, c0_nnb, x_cal);

                            if(c0_nnb < _CELL_DICT(i_layer).number_of_int_cells){    // interior cell

                                if(dist_sq < min_dist_sq){

                                    c0_nnb_min_dist = c0_nnb;
                                    min_dist_sq = dist_sq;
                                }
                            }
                        }
                    }

                    if(min_dist_sq < cell_length[c0_nnb_min_dist] * cell_length[c0_nnb_min_dist]){

                        w0 = 1.0;

                        shift_add_to_list(rcfd, i_layer, i_phase, c0_nnb_min_dist, myid, w0, c1, myid);

                        cal_cell_found = 1;

                        cal_next_neigh_cell_count++;
                    }
                }

                // check all cells of myid
                if(!cal_cell_found){

                    min_dist_sq = rcfd->Calibration_Dict->great;

                    c0_min_dist = -1;

                    for(i_cell2 = 0; i_cell2 < _CELL_DICT(i_layer).number_of_int_cells; i_cell2++){

                        if(_C(i_layer).vof[0][i_cell2][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                            dist_sq = cell2point_distance_sq(rcfd, i_layer, i_cell2, x_cal);

                            if(dist_sq < min_dist_sq){

                                min_dist_sq = dist_sq;
                                c0_min_dist = i_cell2;
                            }
                        }
                    }

                    w0 = 1.0;

                    if((c0_min_dist != -1) && (min_dist_sq < cell_length[c0_min_dist] * cell_length[c0_min_dist])){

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

                        uncal_cell_dist[uncal_cell_count] =   sqrt(min_dist_sq);

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            uncal_cell_displacement[(3 * uncal_cell_count + i_dim)] = x_cal[i_dim];
                        }

                        uncal_cell_count++;
                    }
                }
            }
        }

        // look for nearest {c0 <> x_cal(c1)} pairing on other nodes
        global_uncal_cell_count = PRF_GISUM1(uncal_cell_count);

        if(global_uncal_cell_count > 0){

            // provide global list for all nodes
            {
                global_uncal_cell_c0 =    (int*)malloc(global_uncal_cell_count * sizeof(int));
                global_uncal_cell_node0 = (int*)malloc(global_uncal_cell_count * sizeof(int));
                global_uncal_cell_c1 =    (int*)malloc(global_uncal_cell_count * sizeof(int));
                global_uncal_cell_node1 = (int*)malloc(global_uncal_cell_count * sizeof(int));

                global_uncal_cell_w0 =   (double*)malloc(global_uncal_cell_count * sizeof(double));
                global_uncal_cell_dist = (double*)malloc(global_uncal_cell_count * sizeof(double));

                global_uncal_cell_displacement =   (double*)malloc((3 * global_uncal_cell_count) * sizeof(double));

                if(myid > 0){

                    PRF_CSEND_INT(node_zero, &uncal_cell_count, 1, myid);

                    if(uncal_cell_count > 0){

                        PRF_CSEND_INT(node_zero, uncal_cell_c0, uncal_cell_count, myid);
                        PRF_CSEND_INT(node_zero, uncal_cell_c1, uncal_cell_count, myid);
                        PRF_CSEND_INT(node_zero, uncal_cell_node0, uncal_cell_count, myid);
                        PRF_CSEND_INT(node_zero, uncal_cell_node1, uncal_cell_count, myid);
                        PRF_CSEND_REAL(node_zero, uncal_cell_w0, uncal_cell_count, myid);
                        PRF_CSEND_REAL(node_zero, uncal_cell_dist, uncal_cell_count, myid);

                        PRF_CSEND_REAL(node_zero, uncal_cell_displacement, (3 * uncal_cell_count), myid);
                    }

                    PRF_CRECV_INT(node_zero, global_uncal_cell_c0, global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero, global_uncal_cell_c1, global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero, global_uncal_cell_node0, global_uncal_cell_count, node_zero);
                    PRF_CRECV_INT(node_zero, global_uncal_cell_node1, global_uncal_cell_count, node_zero);
                    PRF_CRECV_REAL(node_zero, global_uncal_cell_w0, global_uncal_cell_count, node_zero);
                    PRF_CRECV_REAL(node_zero, global_uncal_cell_dist, global_uncal_cell_count, node_zero);

                    PRF_CRECV_REAL(node_zero, global_uncal_cell_displacement, (3 * global_uncal_cell_count), node_zero);
                }
                else if(myid == 0){

                    for(i_shift = 0; i_shift < uncal_cell_count; i_shift++){

                        global_uncal_cell_c0[i_shift] =    uncal_cell_c0[i_shift];
                        global_uncal_cell_c1[i_shift] =    uncal_cell_c1[i_shift];
                        global_uncal_cell_node0[i_shift] = uncal_cell_node0[i_shift];
                        global_uncal_cell_node1[i_shift] = uncal_cell_node1[i_shift];

                        global_uncal_cell_w0[i_shift] =    uncal_cell_w0[i_shift];
                        global_uncal_cell_dist[i_shift] =  uncal_cell_dist[i_shift];

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            global_uncal_cell_displacement[(3 * i_shift + i_dim)] = uncal_cell_displacement[(3 * i_shift + i_dim)];
                        }
                    }

                    index_in_global_list = i_shift;

                    for(i_node = 1; i_node < compute_node_count; i_node++){

                        PRF_CRECV_INT(i_node, &tmp_count, 1, i_node);

                        if(tmp_count > 0){

                            PRF_CRECV_INT(i_node, &global_uncal_cell_c0[index_in_global_list], tmp_count, i_node);
                            PRF_CRECV_INT(i_node, &global_uncal_cell_c1[index_in_global_list], tmp_count, i_node);
                            PRF_CRECV_INT(i_node, &global_uncal_cell_node0[index_in_global_list], tmp_count, i_node);
                            PRF_CRECV_INT(i_node, &global_uncal_cell_node1[index_in_global_list], tmp_count, i_node);
                            PRF_CRECV_REAL(i_node, &global_uncal_cell_w0[index_in_global_list], tmp_count, i_node);
                            PRF_CRECV_REAL(i_node, &global_uncal_cell_dist[index_in_global_list], tmp_count, i_node);

                            PRF_CRECV_REAL(i_node, &global_uncal_cell_displacement[3 * index_in_global_list], (3 * tmp_count), i_node);

                            index_in_global_list += tmp_count;
                        }
                    }

                    for(i_node = 1; i_node < compute_node_count; i_node++){

                        PRF_CSEND_INT(i_node, global_uncal_cell_c0, global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node, global_uncal_cell_c1, global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node, global_uncal_cell_node0, global_uncal_cell_count, myid);
                        PRF_CSEND_INT(i_node, global_uncal_cell_node1, global_uncal_cell_count, myid);
                        PRF_CSEND_REAL(i_node, global_uncal_cell_w0, global_uncal_cell_count, myid);
                        PRF_CSEND_REAL(i_node, global_uncal_cell_dist, global_uncal_cell_count, myid);

                        PRF_CSEND_REAL(i_node, global_uncal_cell_displacement, (3 * global_uncal_cell_count), myid);
                    }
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

                            min_dist_sq = global_uncal_cell_dist[i_shift] * global_uncal_cell_dist[i_shift];

                            c0_min_dist = -1;

                            for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                                if(_C(i_layer).vof[0][i_cell][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                                    dist_sq = cell2point_distance_sq(rcfd, i_layer, i_cell, x_cal);

                                    if(dist_sq < min_dist_sq){

                                        min_dist_sq = dist_sq;
                                        c0_min_dist = i_cell;
                                    }
                                }
                            }

                            if(c0_min_dist != -1){

                                global_uncal_cell_dist[i_shift] =  sqrt(min_dist_sq);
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

                    for(i_node = 1; i_node < compute_node_count; i_node++){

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

                    for(i_node = 1; i_node < compute_node_count; i_node++){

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

        if(LOCAL_DEBUG){

            report_debug(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                         "[%d] shift_from_displacement_fields: 1st_cell %d next_neigh_cell %d all_cell %d no_cell %d node_cell %d",
                         myid, cal_1st_cell_count, cal_next_neigh_cell_count, cal_all_cell_count, uncal_cell_count, cal_node_cell_count);
        }

        return rcfd->Tracer->monitor_counter[i_phase];

#undef LOCAL_DEBUG

#else

        return -1;
#endif
    }

/*****************************************************************************/
/************************** start shift_calibrate() **************************/
/*****************************************************************************/
#if RP_NODE
/**
 * @brief Find the closest neighbor of c0 to a point.
 *
 * @param rcfd          the rcfd struct
 * @param c0            the starting point of the search for the closest cell
 * @param x_cal         the point for which the closest cell should be found.
 * @param i_layer       the current layer
 * @param i_phase       the current phase (necessary for vof_cutoff_limit)
 * @param inclued_c0    flag sets if c0 should also be considered to obtain the closest cell to x_cal
 * @return the cell id of the closest neighbor to x_cal
 */
int find_closest_neighbor(rCFD_type *rcfd, int c0, const double *x_cal, int i_layer, int i_phase, int include_c0)
{
    double dist_sq, min_dist_sq;
    int i_nnb, c0_nnb, min_dist_id;

    // initialize the minimal distance with c0 or the first neighbor
    if(include_c0){

        min_dist_sq = cell2point_distance_sq(rcfd, i_layer, c0, x_cal);
        min_dist_id = c0;
        i_nnb = 0;
    }
    else{

        min_dist_sq = cell2point_distance_sq(rcfd, i_layer, _C(i_layer).next_neigh_cell[c0][0], x_cal);
        min_dist_id = _C(i_layer).next_neigh_cell[c0][0];
        i_nnb = 1;
    }

    // loop over all neighbors of c0 to find the one closest to x_cal
    for(; i_nnb < _C(i_layer).number_of_next_neigh_cells[c0]; i_nnb++){

        c0_nnb = _C(i_layer).next_neigh_cell[c0][i_nnb];

        if(_C(i_layer).vof[0][c0_nnb][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

            dist_sq = cell2point_distance_sq(rcfd, i_layer, c0_nnb, x_cal);

            if(dist_sq < min_dist_sq){

                min_dist_sq = dist_sq;
                min_dist_id = c0_nnb;
            }
        }
    }

    return min_dist_id;
}

/**
 * @brief Find the closest cell to a point by iteratively looking through
 *        c0 and its neighboring cells.
 *
 * @param rcfd      the rcfd struct
 * @param c0        the starting cell of the search for the closest cell
 * @param x_cal     the point for which the closest cell should be found.
 * @param i_layer   the current layer
 * @param i_phase   the current phase (necessary for vof_cutoff_limit)
 * @return the cell id of the closest cell to x_cal
 */
int find_closest_cell(rCFD_type *rcfd, int c0, const double *x_cal, int i_layer, int i_phase)
{
    int min_dist_id;
    int c0_old = -1;

    // as long as a a neighboring cell has been found that is closer, check the neighbors of the
    // new closest cell for even closer neighbors.
    while(c0 != c0_old){

        c0_old = c0;

        min_dist_id = find_closest_neighbor(rcfd, c0, x_cal, i_layer, i_phase, 1);

        // if interior cell, adapt c0
        if(min_dist_id < _CELL_DICT(i_layer).number_of_int_cells){

            c0 = min_dist_id;
        }
    }

    return c0;
}

/**
 * @brief Finds all neighbors that could possibly used for interpolation of vec_c0_cal.
 *        It does so by checking if the scalar product of vec_c0_cal and the calclulated
 *        C2C vectors is positive.
 *
 * @param c0                    origin cell from which the neighbors are iterated
 * @param vec_c0_cal            the vector that should be interpolated via C2C vectors
 * @param cell_centers          used to calculate C2C vectors
 * @param next_neigh_cells      The neighboring cells to be iterated.
 * @param len_next_neigh_cells  length of next_neigh_cells
 * @param aligned_neigh_list    list to be filled with aligned neighbors
 * @param len_aligned_neigh_list length of aligned_neigh_list
 * @param cell_vofs             contains vof of all cells (necessary for vof_cutoff)
 * @param vof_cutoff            used to ignore shifts from cells with too little vof's
 * @param i_phase               the current phase (necessary for vof_cutoff)
 * @return number of aligned neighbor cells or -1 if there were more than len_aligned_neigh_list
 */
int find_aligned_neighbors(int c0, const double *vec_c0_cal, double **cell_centers,
                           const int *next_neigh_cells, int len_next_neigh_cells,
                           int *aligned_neigh_list, int len_aligned_neigh_list,
                           double **cell_vofs, int vof_cutoff,
                           int i_phase)
{
    int n_align_neigh_cells = 0;
    int i_nb, i_nnb, i_dim, c0_nb;

    double vec_c0_nb[3];
    double vec_align;

    // init aligned_neigh_list with -1 == no aligned neighbors
    for(i_nb = 0; i_nb < len_aligned_neigh_list; i_nb++){

        aligned_neigh_list[i_nb] = -1;
    }

    // iterate through all neighbors of c0...
    for(i_nnb = 0; i_nnb < len_next_neigh_cells; i_nnb++){

        c0_nb = next_neigh_cells[i_nnb];

        if(cell_vofs[c0_nb][i_phase] > vof_cutoff){

            // ...calculate the C2C vector from c0 to c0_nb via the cell-centers...
            for(i_dim = 0; i_dim < 3; i_dim++){

                vec_c0_nb[i_dim] = cell_centers[c0_nb][i_dim] - cell_centers[c0][i_dim];
            }

            // ... and check if the scalar projection on vec_c0_cal is positive.
            // (if it is not, you immediately know that the neighbor cell can only
            // extrapolate vec_c0_cal and not interpolate as it is pointing away
            // from x_cal.)
            vec_align = scalar_projection(vec_c0_nb, vec_c0_cal);

            if(vec_align > 0.0){

                // if it is, add it to the list of possible aligned cells.
                if(n_align_neigh_cells < len_aligned_neigh_list){

                    aligned_neigh_list[n_align_neigh_cells] = c0_nb;

                    n_align_neigh_cells++;
                }
                else{

                    return -1;
                }
            }
        }
    }

    return n_align_neigh_cells;
}

/**
 * @brief Calculate the C2C shift vectors between new_shift[0] and
 *        new_shift[1,2,3] and writes them to M
 *
 * @param new_shifts    The list of shifts from which the C2C shift vectors are calculated.
 * @param M             The shift matrix to be set up.
 * @param cell_centers The cell positions for the calculation of the C2C shift vectors.
 */
void setup_shift_matrix_3d(const C2C_shift_type *new_shifts, double **M, double **cell_centers)
{
    int i_dim;

    for(i_dim = 0; i_dim < 3; i_dim++){

        M[i_dim][0] = cell_centers[new_shifts[1].c0][i_dim] - cell_centers[new_shifts[0].c0][i_dim];
        M[i_dim][1] = cell_centers[new_shifts[2].c0][i_dim] - cell_centers[new_shifts[0].c0][i_dim];
        M[i_dim][2] = cell_centers[new_shifts[3].c0][i_dim] - cell_centers[new_shifts[0].c0][i_dim];
    }
}

/**
 * @brief Calculate the C2C shift vectors between new_shift[0] and
 *        new_shift[1,2] and the cross product of new_shift[1,2] and writes them to M.
 *
 * @param new_shifts    The list of shifts from which the C2C shift vectors are calculated.
 * @param M             The shift matrix to be set up.
 * @param cell_centers The cell positions for the calculation of the C2C shift vectors.
 */
void setup_shift_matrix_2d(const C2C_shift_type *new_shifts, double **M, double **cell_centers)
{
    int i_dim;
    double a[3], b[3], axb[3];

    for(i_dim = 0; i_dim < 3; i_dim++){

        a[i_dim] = cell_centers[new_shifts[1].c0][i_dim] - cell_centers[new_shifts[0].c0][i_dim];
        b[i_dim] = cell_centers[new_shifts[2].c0][i_dim] - cell_centers[new_shifts[0].c0][i_dim];
    }
    vector_cross_product(a, b, axb);

    for(i_dim = 0; i_dim < 3; i_dim++){

        M[i_dim][0] =   a[i_dim];
        M[i_dim][1] =   b[i_dim];
        M[i_dim][2] = axb[i_dim];
    }
}

/**
 * @brief Advance a set of 3 indices so that all possible combinations of
 *        indices will be reached for a given length of a list.
 *
 * @param indices   the indices to be advanced.
 * @param len_list  the length of the list the indices point at.
 */
void advance_indices(int *indices, int len_list)
{
    if(indices[2] < (len_list - 2)){

        indices[2]++;
    }
    else if(indices[1] < (len_list - 3)){

        indices[1]++;
        indices[2] = indices[1] + 1;
    }
    else{

        indices[0]++;
        indices[1] = indices[0] + 1;
        indices[2] = indices[0] + 2;
    }
}

/**
 * @brief Try to interpolate the vector vec_c0_cal by using a combination of cell centers.
 *
 * @param vec_c0_cal             The vector to be interpolated.
 * @param new_shifts             The C2C shifts that should be filled with correct shifts and weights
 * @param aligned_neigh_list     The list of cells that can be used for the interpolation.
 * @param len_aligned_neigh_list The length of aligned_neigh_list.
 * @param cell_centers           The cell positions for the calculation of the C2C shift vectors.
 * @return 1 if interpolation is successfull and 0 if it fails.
 */
int interpolate_vec_c0_cal(const double *vec_c0_cal, C2C_shift_type *new_shifts,
                           const int *aligned_neigh_list, int len_aligned_neigh_list,
                           double **cell_centers)
{
    // allocate and init M, M_inv
    int nbytes = 3 * 3 * sizeof(double);

    int i_neighbors[3]= {0,1,2}; // indices to iterate through all combinations of neighbors
    double det;

    double **M       = malloc_r_2d(3, 3);
    double **M_inv   = malloc_r_2d(3, 3);

    memset(M[0],    0, nbytes);
    memset(M_inv[0],0, nbytes);

    // loop over indices of aligned nb cells
    while(i_neighbors[2] < (len_aligned_neigh_list - 3)){

        // set vectors to triple nb cells
        new_shifts[1].c0 = aligned_neigh_list[i_neighbors[0]];
        new_shifts[2].c0 = aligned_neigh_list[i_neighbors[1]];
        new_shifts[3].c0 = aligned_neigh_list[i_neighbors[2]];

        setup_shift_matrix_3d(new_shifts, M, cell_centers);

        // calculate individual weights
        det = inverse_3x3(M, M_inv);

        if(det != 0.0){

            new_shifts[1].w0 = M_inv[0][0]*vec_c0_cal[0] + M_inv[0][1]*vec_c0_cal[1] + M_inv[0][2]*vec_c0_cal[2];
            new_shifts[2].w0 = M_inv[1][0]*vec_c0_cal[0] + M_inv[1][1]*vec_c0_cal[1] + M_inv[1][2]*vec_c0_cal[2];
            new_shifts[3].w0 = M_inv[2][0]*vec_c0_cal[0] + M_inv[2][1]*vec_c0_cal[1] + M_inv[2][2]*vec_c0_cal[2];

            new_shifts[0].w0 = 1.0 - (new_shifts[1].w0 + new_shifts[2].w0 + new_shifts[3].w0);
        }
        else{

            new_shifts[0].w0 = -1.0;
            new_shifts[1].w0 = -1.0;
            new_shifts[2].w0 = -1.0;
            new_shifts[3].w0 = -1.0;
        }

        // check if all pos - return sucessfully if true
        if( (new_shifts[0].w0 > 0.0) &&
            (new_shifts[1].w0 > 0.0) &&
            (new_shifts[2].w0 > 0.0) &&
            (new_shifts[3].w0 > 0.0)){

            free_r_2d(M);
            free_r_2d(M_inv);

            return 1;
        }

        // advance indices i_neighbors
        advance_indices(i_neighbors, len_aligned_neigh_list);
    }

    // free M, M_inv and return fail
    free_r_2d(M);
    free_r_2d(M_inv);

    new_shifts[0].w0 = -1.0;
    new_shifts[1].w0 = -1.0;
    new_shifts[2].w0 = -1.0;
    new_shifts[3].w0 = -1.0;

    return 0;
}

double calc_projection_accuracy(const double *vec_c0_cal,
                                    const C2C_shift_type *new_shifts, int len_new_shifts,
                                    double **cell_centers)
{
    int i_dim, i_shift;
    double displ_pos[3] = {cell_centers[new_shifts[0].c0][0] + vec_c0_cal[0],
                           cell_centers[new_shifts[0].c0][1] + vec_c0_cal[1],
                           cell_centers[new_shifts[0].c0][2] + vec_c0_cal[2]};
    double proj_pos[3] = {0.0, 0.0, 0.0};
    double weight;

    //assume the weights sum up to 1, otherwise we would have to divide by weight
    for(i_shift = 0; i_shift < len_new_shifts; i_shift++){

        for(i_dim = 0; i_dim < 3; i_dim++){

            proj_pos[i_dim] += cell_centers[new_shifts[i_shift].c0][i_dim] * new_shifts[i_shift].w0;
        }
    }

    weight =  (displ_pos[0] - proj_pos[0])*(displ_pos[0] - proj_pos[0])
            + (displ_pos[1] - proj_pos[1])*(displ_pos[1] - proj_pos[1])
            + (displ_pos[2] - proj_pos[2])*(displ_pos[2] - proj_pos[2]);

    return weight;
}

/**
* @brief Projects vec_c0_cal onto a 2D plane, 1D line or 0D point - whichever
 *        gives the shortest projection distance. Never Fails, because you can
 *        always project onto a 0D point.
 *
 * @param vec_c0_cal             The vector to be interpolated.
 * @param min_new_shifts         The C2C shifts that should be filled with correct shifts and weights.
 * @param aligned_neigh_list     The list of cells that can be used for the interpolation.
 * @param len_aligned_neigh_list The length of aligned_neigh_list.
 * @param cell_centers           The cell positions for the calculation of the C2C shift vectors.
 */
void project_vec_c0_cal(const double *vec_c0_cal, C2C_shift_type *min_new_shifts,
                        const int *aligned_neigh_list, int len_aligned_neigh_list,
                        double **cell_centers)
{
    int nbytes = 3 * 3 * sizeof(double);

    int i_neighbors[3]= {0,1,len_aligned_neigh_list}; // indices to iterate through all tuple-combinations of neighbors
    double det;

    double **M       = malloc_r_2d(3, 3);
    double **M_inv   = malloc_r_2d(3, 3);

    memset(M[0],    0, nbytes);
    memset(M_inv[0],0, nbytes);

    double min_proj_dist = -1.0, current_proj_dist;

    C2C_shift_type new_shifts[3] = {min_new_shifts[0], min_new_shifts[1], min_new_shifts[2]};

    // FIRST: Try 2D-Interpolation (only use i_neighbors[0,1] and their cross-product for interpolation)
    // loop over indices of aligned nb cells

    while(i_neighbors[2] < (len_aligned_neigh_list + 1) && len_aligned_neigh_list > 1){

        // set vectors to tuple nb cells
        new_shifts[1].c0 = aligned_neigh_list[i_neighbors[0]];
        new_shifts[2].c0 = aligned_neigh_list[i_neighbors[1]];

        setup_shift_matrix_2d(new_shifts, M, cell_centers);

        // calculate individual weights
        det = inverse_3x3(M, M_inv);

        if(det != 0.0){

            new_shifts[1].w0 = M_inv[0][0]*vec_c0_cal[0] + M_inv[0][1]*vec_c0_cal[1] + M_inv[0][2]*vec_c0_cal[2];
            new_shifts[2].w0 = M_inv[1][0]*vec_c0_cal[0] + M_inv[1][1]*vec_c0_cal[1] + M_inv[1][2]*vec_c0_cal[2];

            new_shifts[0].w0 = 1.0 - (new_shifts[1].w0 + new_shifts[2].w0);
        }
        else{

            new_shifts[0].w0 = -1.0;
            new_shifts[1].w0 = -1.0;
            new_shifts[2].w0 = -1.0;
        }

        // check if all weights pos and if projection distance is smaller - if it is:
        // reset min_new_shifts to better projection
        if( (new_shifts[0].w0 > 0.0) &&
            (new_shifts[1].w0 > 0.0) &&
            (new_shifts[2].w0 > 0.0)){

            current_proj_dist = calc_projection_accuracy(vec_c0_cal, new_shifts, 3, cell_centers);

            if(current_proj_dist < min_proj_dist || min_proj_dist < 0.0){

                min_proj_dist = current_proj_dist;
                min_new_shifts[0] = new_shifts[0];
                min_new_shifts[1] = new_shifts[1];
                min_new_shifts[2] = new_shifts[2];
                //return;
            }
        }

        // advance indices i_neighbors
        advance_indices(i_neighbors, 0);
    }

    // SECOND: Try 1D Interpolation (by using the closest cell and i_neighbors[0])

    int i_dim;
    // vector between cell centers of closest cell and i_neighbors[0]
    double c2c_vector[3], c2c_vec_length;

    new_shifts[2].w0 = -1.0;

    for(i_neighbors[0] = 0; i_neighbors[0] < len_aligned_neigh_list; i_neighbors[0]++){

        new_shifts[1].c0 = aligned_neigh_list[i_neighbors[0]];
        c2c_vec_length = 0.0;

        //calc c2c_vector and it's length
        for(i_dim = 0; i_dim < 3; i_dim++){
            c2c_vector[i_dim] =   cell_centers[new_shifts[1].c0][i_dim]
                                - cell_centers[new_shifts[0].c0][i_dim];
            c2c_vec_length += c2c_vector[i_dim] * c2c_vector[i_dim];
        }
        c2c_vec_length = sqrt(c2c_vec_length);

        // weight is calculated by:
        // c2c_vector . vec_c0_cal / |c2c_vector|^2 = cos(theta) * |vec_c0_cal| / |c2c_vector|
        // which can be seen as the length of vec_c0_cal when you project it onto c2c_vector,
        // diviced by the length of c2c_vector itself.
        // In other words: It is the length ratio between the projected vec_c0_cal and c2c_vector.
        new_shifts[1].w0 = scalar_projection(vec_c0_cal, c2c_vector) / c2c_vec_length;

        // check if all weights pos and if projection distance is smaller - if it is:
        // reset min_new_shifts to better projection
        if(new_shifts[1].w0 <= 1.0 && new_shifts[1].w0 >= 0.0){

            new_shifts[0].w0 = 1.0 - new_shifts[1].w0;

            current_proj_dist = calc_projection_accuracy(vec_c0_cal, new_shifts, 2, cell_centers);

            if(current_proj_dist < min_proj_dist || min_proj_dist < 0.0){

                min_proj_dist = current_proj_dist;
                min_new_shifts[0] = new_shifts[0];
                min_new_shifts[1] = new_shifts[1];
                min_new_shifts[2] = new_shifts[2];
            }
        }
    }

    new_shifts[0].w0 = 1.0;
    current_proj_dist = calc_projection_accuracy(vec_c0_cal, new_shifts, 1, cell_centers);

    // if 2D and 1D interpolation failed, fall back to 0D interpolation
    // by using closest cell_center
    if(current_proj_dist < min_proj_dist || min_proj_dist < 0.0){

        min_new_shifts[0].w0 = 1.0;
        min_new_shifts[1].w0 = -1.0;
        min_new_shifts[2].w0 = -1.0;
    }

    // free M, M_inv
    free_r_2d(M);
    free_r_2d(M_inv);
}

/**
 * @brief Multiply the weights of the given shifts with the vof of the
 *        corresponding c0 cell and re-normalize the resulting weigths
 *
 * @param new_shifts        list of C2C shifts to be re-weighted
 * @param len_new_shifts    length of new_shifts
 * @param vofs              list of vofs to be used as factors for the new weight.
 * @param i_phase           the phase for which the vof should be used.
 */
void shift_multiply_weights_with_vof(C2C_shift_type *new_shifts, int len_new_shifts, double **vofs, int i_phase)
{
    int i_shift;
    double sum_of_weights = 0.0;

    for(i_shift=0; i_shift < len_new_shifts; i_shift++){

        if(new_shifts[i_shift].w0 > 0.0){

            new_shifts[i_shift].w0 *= vofs[new_shifts[i_shift].c0][i_phase];
            sum_of_weights += new_shifts[i_shift].w0;
        }
    }

    if(sum_of_weights > 0.0){

        double inv_sum_of_weights = 1.0/sum_of_weights;

        for(i_shift=0; i_shift < len_new_shifts; i_shift++){

            if(new_shifts[i_shift].w0 > 0.0){

                new_shifts[i_shift].w0 *= inv_sum_of_weights;
            }
        }
    }
}

/**
 * @brief Copy the content of one shift to another shift
 *
 * @param shift     C2C_shift_type to be overwritten
 * @param new_shift C2C_shift_type to be copied
 */
void shiftcpy(C2C_shift_type *destination, const C2C_shift_type *source)
{
    // shallow copy
    *destination = *source;
}

/**
 * @brief prune new_shifts and adds them to the list of shifts. Overwrites
 *        prim_shift and shifts.
 *
 * @param prim_shift        pointer to the primary shift to be replaced by a new shift
 * @param shifts            list of shifts where the new shifts should be added
 * @param new_shifts        list of new shifts that should be added
 * @param new_shifts_max    maximum number of shifts that should be added
 * @param new_shifts_len    length of new shifts
 * @param pruning_on        flag sets wether new shifts should be pruned
 * @param min_shifts_after_pruning sets how many shifts should remain at the very least
 * @param pruning_weight    sets the minimal weight fraction for pruning shifts
 * @return either returns the number of new shifts or the negative number of shifts that could not be added anymore
 */
int prune_add_shifts(C2C_shift_type *prim_shift, C2C_shift_type *shifts,
                     C2C_shift_type *new_shifts, int new_shifts_max, int new_shifts_len,
                     int pruning_on, int min_shifts_after_pruning, double pruning_weight)
{
    int new_shifts_count = 0;
    double sum_of_weights = 0.0;
    double *weights = (double*)malloc(new_shifts_len * sizeof(double));

    int *sorted_ids;
    int i;

    // calc sum_of_weights for comparison with pruning_weight and weights for argsort
    for(i = 0; i < new_shifts_len; i++){

        if(new_shifts[i].w0 > 0.0){

            sum_of_weights += new_shifts[i].w0;
        }

        weights[i] = new_shifts[i].w0;
    }

    //sort shifts with their weights.
    sorted_ids = selectionArgsort(weights, new_shifts_len, 0);

    free(weights);

    for(i = 0; i < new_shifts_len; i++){

        // break if all valid shifts have been added
        if(new_shifts[sorted_ids[i]].w0 < 0.0)
            break;

        // break if pruning is on and all desired shifts have been added
        if( pruning_on &&
            (i >= min_shifts_after_pruning) &&
            (new_shifts[sorted_ids[i]].w0 / sum_of_weights) < pruning_weight)
            break;

        // if no more shifts can be added, returns the negative number of missing shifts.
        if(new_shifts_count >= new_shifts_max){

            free(sorted_ids);

            if(i == 0)
                return new_shifts_count - new_shifts_len;
            else
                return new_shifts_count - new_shifts_len + 1;
        }

        // add new_shifts[sorted_ids[i]] either at the primary shift location or the new_shifts location
        if(i == 0){

            shiftcpy(prim_shift, &new_shifts[sorted_ids[i]]);
        }
        else{

            shiftcpy(&shifts[new_shifts_count], &new_shifts[sorted_ids[i]]);
            new_shifts_count++;
        }
    }

    free(sorted_ids);

    return new_shifts_count;
}

/**
 * @brief Count the number of valid shifts (with a weight larger than zero)
 *        contained in the given list of shifts.
 *
 * @param new_shifts list of C2C shifts
 * @param len_new_shifts length of new_shifts
 * @return Number of valid shifts (-1 as one shift is old)
 */
int valid_new_shifts(C2C_shift_type *new_shifts, int len_new_shifts)
{
    int i, valid_shifts = 0;

    for(i = 0; i < len_new_shifts; i++){

        if(new_shifts[i].w0 > 0.0){

            valid_shifts++;
        }
    }

    // one shift was old
    return valid_shifts - 1;
}
#endif

int shift_calibrate(rCFD_type *rcfd, int i_layer, int i_phase, C2C_shift_type *shifts, double **displ, int number_of_shifts)
{
#if RP_NODE
    /* known limitations
        if format == RCFD_INTERP_NEAREST_ALIGNED_NEIGHBOR_CELLS:
            in some cases three c0-nb cells are not enough to reach cal_x (we might need to use more nb cells)
    */
#define LOCAL_DEBUG 1

    int     i_shift, i_shift_new, i_dim, n_align_neigh_cells;
    int     success_interpolation, unaligned_count, aligned_wo_success_count, aligned_w_success_count, pruning_count;
    int     *aligned_neigh_list = NULL;
    double  vec_c0_cal[3];
    int     len_new_shifts;
    C2C_shift_type *new_shifts = NULL;

    switch(rcfd->Calibration_Dict->format){

        case RCFD_INTERP_NEAREST_ALIGNED_NEIGHBOR_CELLS:
        {
            // init global counters, allocate aligned_neigh_list
            i_shift_new = 0;

            aligned_neigh_list = (int*)malloc(rcfd->Calibration_Dict->max_number_of_aligned_neigh_cells * sizeof(int));

            unaligned_count = 0;
            aligned_wo_success_count = 0;
            aligned_w_success_count = 0;
            pruning_count = 0;

            // the interpolation method will take up to 4 shifts
            len_new_shifts = 4;
            new_shifts = (C2C_shift_type*)malloc(len_new_shifts * sizeof(C2C_shift_type));

            // loop primary shifts and add new shifts by calibration
            for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                // set loop vars
                {
                    int i;
                    C2C_shift_type init_shift = {.c0 = -1,
                                                 .c1 = shifts[i_shift].c1,
                                                 .node0 = shifts[i_shift].node0,
                                                 .node1 = shifts[i_shift].node1,
                                                 .w0 = -1};

                    // init new_shifts - first shift is primary shift
                    shiftcpy(&new_shifts[0], &shifts[i_shift]);

                    for(i = 1; i < len_new_shifts; i++){

                        shiftcpy(&new_shifts[i], &init_shift);
                    }

                    success_interpolation = 0;
                }

                new_shifts[0].c0 = find_closest_cell(rcfd, new_shifts[0].c0, displ[i_shift], i_layer, i_phase);

                // vec x_c0 to displ[i_shift]
                for(i_dim = 0; i_dim < 3; i_dim++){

                    vec_c0_cal[i_dim] = displ[i_shift][i_dim] - _C(i_layer).x[new_shifts[0].c0][i_dim];
                }

                // create list of aligned nb cells
                // aligned cells are cells that can be used to interpolate displ[i_shift],
                // unaligned cells can only extrapolate displ[i_shift].
                n_align_neigh_cells = find_aligned_neighbors(new_shifts[0].c0,
                                                             vec_c0_cal,
                                                             _C(i_layer).x,
                                                             _C(i_layer).next_neigh_cell[new_shifts[0].c0],
                                                             _C(i_layer).number_of_next_neigh_cells[new_shifts[0].c0],
                                                             aligned_neigh_list,
                                                             rcfd->Calibration_Dict->max_number_of_aligned_neigh_cells,
                                                             _C(i_layer).vof[0],
                                                             rcfd->Solver_Dict->vof_cutoff_limit,
                                                             i_phase);

                // if there were more aligned neighbor cells than what fit inside the list, send a warning...
                if(n_align_neigh_cells == -1){

                    report_warning(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                                   "[%d] shift_calibrate: new_shifts[0].c0 = %d has more than %d aligned neighbours",
                                   myid, new_shifts[0].c0, rcfd->Calibration_Dict->max_number_of_aligned_neigh_cells);

                    n_align_neigh_cells = rcfd->Calibration_Dict->max_number_of_aligned_neigh_cells;
                }

                // if three or more aligned cells have been found, try to interpolate.
                if(n_align_neigh_cells >= 3){

                    success_interpolation = interpolate_vec_c0_cal(vec_c0_cal, new_shifts, aligned_neigh_list, n_align_neigh_cells, _C(i_layer).x);

                    // update debug information:
                    if(success_interpolation)
                        aligned_w_success_count++;
                    else
                        aligned_wo_success_count++;
                }
                else{

                    unaligned_count++;
                }

                if(!success_interpolation){ // 2D or 1D projection - whichever gives the smallest projection error

                    project_vec_c0_cal(vec_c0_cal, new_shifts, aligned_neigh_list, n_align_neigh_cells, _C(i_layer).x);
                }

                // adapt the weights of all valid shifts with their vof's
                if((rcfd->Solver_Dict->number_of_phases > 1) && (rcfd->Calibration_Dict->multiply_shift_weights_with_vof_on)){

                    shift_multiply_weights_with_vof(new_shifts, len_new_shifts, _C(i_layer).vof[0], i_phase);
                }

                // prune and add shifts
                int added_shifts = prune_add_shifts(&shifts[i_shift],
                                                    &shifts[number_of_shifts + i_shift_new],
                                                    new_shifts,
                                                    (3 * number_of_shifts - i_shift_new),
                                                    len_new_shifts,
                                                    rcfd->Calibration_Dict->calibration_pruning_on,
                                                    rcfd->Calibration_Dict->calibration_min_shifts_after_pruning,
                                                    rcfd->Calibration_Dict->calibration_pruning_weight);

                pruning_count += valid_new_shifts(new_shifts, len_new_shifts) - added_shifts;

                if(added_shifts < 0){

                    i_shift_new = 3 * number_of_shifts; // set to max number of new shifts
                    report_warning(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                                   "[%d] shift_calibrate: failed to add new shifts (list is full)", myid);
                }
                else{

                    i_shift_new += added_shifts;
                }
            }

            // free local var
            free(new_shifts);
            free(aligned_neigh_list);

            if(LOCAL_DEBUG){

                report_debug(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                             "[%d] shift_calibrate: total new shifts %d "
                             "( = unaligned %d + aligned_w/o_sucess %d + 3 * aligned_success %d - pruning_count %d)",
                             myid, i_shift_new,
                             unaligned_count, aligned_wo_success_count, aligned_w_success_count, pruning_count);
            }

            return i_shift_new;
        }
    }
#undef LOCAL_DEBUG

#endif // RP_NODE

    return 0;
}

/**
 * @brief gets number of internal and external shifts (helper fct to shift_write) 
 *
 * @param handle          pointer to previously created rCFD instance
 * @param i_state         current state index
 * @param i_phase         current phase index
 * @param i_frame         current frame index
 * @param int_shift_count number of internal cell-to-cell shifts
 * @param ext_shift_count number of external cell-to-cell shifts
 * @retval void
 */
void shift_get_int_ext_count(rCFD_type *rcfd, int i_state, int i_phase, int *int_shifts_count, int *ext_shifts_count)
{
#if RP_NODE   
    int i_shift, i_int_shifts = 0, i_ext_shifts = 0;

    int shifts_count, node0, node1;

    if(rcfd->Solver_Dict->mode == RCFD_MODE_PREPARATION){

        shifts_count = rcfd->C2C_Prep[i_phase].valid_shifts_count;

        for(i_shift = 0; i_shift < shifts_count; i_shift++){

            node0 = rcfd->C2C_Prep[i_phase].node0[i_shift];
            node1 = rcfd->C2C_Prep[i_phase].node1[i_shift];

            if(node0 == node1){

                i_int_shifts++;
            }
            else{

                i_ext_shifts++;
            }
        }
    }
    
    *int_shifts_count = i_int_shifts;
    *ext_shifts_count = i_ext_shifts;
#endif
}

/**
 * @brief writes cell-to-cell shifts to file (first intra-node shifts then inter-node shifts)
 *        depending on their shift_format
 *
 * @param handle          pointer to previously created rCFD instance
 * @param i_state         current state index
 * @param i_phase         current phase index
 * @param i_frame         current frame index
 * @param i_layer         current layer index
 * @retval number of written shifts or -1 if error or called by host
 */
int shift_write(rCFD_type* rcfd, int i_state, int i_frame, int i_phase, int i_layer)
{
#if RP_NODE

#if 1   /* local vars */
    int     i_shift;
    int     stored_shifts_count = 0, shifts_count, int_shifts_count = 0, ext_shifts_count = 0;
    int     *c0 = NULL, *c1 = NULL, *node0 = NULL, *node1 = NULL;
    double  *w0 = NULL;
    FILE    *f_out = NULL;
    char    file_name[80];
#endif

    /* open f_out */
    {
        sprintf(file_name, "%s_%d_%d_%d", rcfd->File_Dict->C2C_filename, i_state, i_phase, myid);

        f_out = fopen(file_name, (i_frame == 0) ? "w" : "a");

        if(f_out == NULL){

            report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_SHIFT, 
                         "shift_write [%2d], could not open file %s", 
                         myid, file_name);

            return -1;
        }
    }

    /* write C2C shifts, close f_out */
    {
        c0 =    rcfd->C2C_Prep[i_phase].c0;     // c0 points to array of int
        node0 = rcfd->C2C_Prep[i_phase].node0;
        c1 =    rcfd->C2C_Prep[i_phase].c1;
        node1 = rcfd->C2C_Prep[i_phase].node1;
        w0 =    rcfd->C2C_Prep[i_phase].w0;
        
        shifts_count = rcfd->C2C_Prep[i_phase].valid_shifts_count;
        
        switch (rcfd->Solver_Dict->C2C_shift_format){

            case RCFD_SHIFT_C0_N0_C1_N1_W0:
            {
                fprintf(f_out,"%d \n", shifts_count);

                for(i_shift = 0; i_shift < shifts_count; i_shift++){
                    
                    if(node0[i_shift] == node1[i_shift]){
                        
                        fprintf(f_out, "%d %d %d %d %e\n", 
                                c0[i_shift], node0[i_shift], c1[i_shift], node1[i_shift], w0[i_shift]);
                    }
                }

                for(i_shift = 0; i_shift < shifts_count; i_shift++){
                    
                    if(node0[i_shift] != node1[i_shift]){
                        
                        fprintf(f_out, "%d %d %d %d %e\n", 
                                c0[i_shift], node0[i_shift], c1[i_shift], node1[i_shift], w0[i_shift]);
                    }
                }

                stored_shifts_count = shifts_count;

                break;
            }
            
            case RCFD_SHIFT_C0_N0_C1_W0:
            {
                shift_get_int_ext_count(rcfd, i_state, i_phase, &int_shifts_count, &ext_shifts_count);
                
                fprintf(f_out,"%d %d\n", int_shifts_count, ext_shifts_count);

                for(i_shift = 0; i_shift < shifts_count; i_shift++){
                    
                    if(node0[i_shift] == node1[i_shift]){
                        
                        fprintf(f_out, "%d %d %d %e\n", 
                                c0[i_shift], node0[i_shift], c1[i_shift], w0[i_shift]);
                    }
                }

                for(i_shift = 0; i_shift < shifts_count; i_shift++){
                    
                    if(node0[i_shift] != node1[i_shift]){
                        
                        fprintf(f_out, "%d %d %d %e\n", 
                                c0[i_shift], node0[i_shift], c1[i_shift], w0[i_shift]);
                    }
                }
                stored_shifts_count = shifts_count;

                break;
            }           
            
            case RCFD_SHIFT_C0_N0_C1_W0CHAR:
            case RCFD_SHIFT_C0_N0CHAR_C1_W0CHAR:
            {
                unsigned char w0_char =    0;
                
                shift_get_int_ext_count(rcfd, i_state, i_phase, &int_shifts_count, &ext_shifts_count);
                
                fprintf(f_out,"%d %d\n", int_shifts_count, ext_shifts_count);

                for(i_shift = 0; i_shift < shifts_count; i_shift++){
                    
                    if(node0[i_shift] == node1[i_shift]){

                        w0_char = (unsigned char)(w0[i_shift] * (256.0 - 1.0));

                        if(w0_char == 0) w0_char = 1;

                        fprintf(f_out,"%d %d %d\n", c0[i_shift], c1[i_shift], w0_char);
                    }
                }

                for(i_shift = 0; i_shift < shifts_count; i_shift++){

                    if(node0[i_shift] != node1[i_shift]){
                        
                        w0_char = (unsigned char)(w0[i_shift] * (256.0 - 1.0));

                        if(w0_char == 0) w0_char = 1;

                        fprintf(f_out,"%d %d %d %d\n", c0[i_shift], node0[i_shift], c1[i_shift], w0_char);
                    }
                }

                stored_shifts_count = shifts_count;

                break;
            }

            default: break; 
        }

        rcfd->C2C_Prep[i_phase].valid_shifts_count = 0; 
        
        fclose(f_out);
    }

    return stored_shifts_count;

#else
    return -1;
#endif
}

#endif // RCFD_SHIFT
