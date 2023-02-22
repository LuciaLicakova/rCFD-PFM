#ifndef RCFD_LAYERS
#define RCFD_LAYERS

#include "rCFD_macros.h"
#include "rCFD_globals.h"


/* (C)  2022
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/


    void layer_allocate(const short i_layer)
    {
    #if RP_NODE

        int i_cell, i_phase;
        
        _C.x = malloc_r_2d(_Cell_Dict.number_of_cells, 3);

        _C.volume = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));
        _C.grid_spacing = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));

        _C.average_velocity = malloc_r_2d(Solver_Dict.number_of_phases, _Cell_Dict.number_of_cells);
        _C.crossing_time    = malloc_r_2d(Solver_Dict.number_of_phases, _Cell_Dict.number_of_cells);

        _C.hit_by_other_cell =   (short*)malloc(_Cell_Dict.number_of_cells * sizeof(short));

        _C.island_id =           (short*)malloc(_Cell_Dict.number_of_cells * sizeof(short));

        _C.weight_after_shift =  (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));
        _C.weight_after_swap =   (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));

        _C.vof = malloc_r_3d(Solver_Dict.number_of_frames, _Cell_Dict.number_of_cells, Solver_Dict.number_of_phases);

        if(Rec_Dict.adapt_vof_stitching_on){

            _C.vof_changed = malloc_r_2d(Solver_Dict.number_of_phases, _Cell_Dict.number_of_cells);
        }
        else{
            _C.vof_changed = NULL;
        }

        _C.data =       (double***)malloc(Solver_Dict.number_of_phases * sizeof(double**));
        _C.data_shift = (double***)malloc(Solver_Dict.number_of_phases * sizeof(double**));
        _C.data_swap =  (double***)malloc(Solver_Dict.number_of_phases * sizeof(double**));

        loop_phases{

            _C.data[i_phase] =       (double**)malloc(_Cell_Dict.number_of_cells * sizeof(double*));
            _C.data_shift[i_phase] = (double**)malloc(_Cell_Dict.number_of_cells * sizeof(double*));
            _C.data_swap[i_phase] =  (double**)malloc(_Cell_Dict.number_of_cells * sizeof(double*));

            loop_cells{

                _C.data[i_phase][i_cell] =       (double*)malloc(Phase_Dict[i_phase].number_of_data * sizeof(double));
                _C.data_shift[i_phase][i_cell] = (double*)malloc(Phase_Dict[i_phase].number_of_data * sizeof(double));
                _C.data_swap[i_phase][i_cell] =  (double*)malloc(Phase_Dict[i_phase].number_of_data * sizeof(double));
            }
        }

        if(Solver_Dict.local_diff_on){
            
            _C.local_diff = malloc_r_3d(Solver_Dict.number_of_frames, Solver_Dict.number_of_phases, _Cell_Dict.number_of_cells);
            
        }
        else{
            
            _C.local_diff = NULL;
        }
        
        if(Solver_Dict.data_drifting_on){

            _C.drift_exchange = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));
        }
        else{

            _C.drift_exchange = NULL;
        }       

        _C.tmp = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double)); 
        
        if(_Cell_Dict.number_of_user_vars > 0){

            _C.user = malloc_r_2d(_Cell_Dict.number_of_cells, _Cell_Dict.number_of_user_vars);
        }
        else{

            _C.user = NULL;
        }

        /* multi-layer vars */

        _C.marked =                 (short*)malloc(_Cell_Dict.number_of_cells * sizeof(short));

        if((i_layer + 1) < Solver_Dict.number_of_layers){

            _C.parent_cell =        (int*)malloc(_Cell_Dict.number_of_cells * sizeof(int));
        }
        else{

            _C.parent_cell =        NULL;
        }

        if(i_layer > 0){

            _C.number_of_children = (short*)malloc(_Cell_Dict.number_of_cells * sizeof(short));
            _C.child_index =           (int**) malloc(_Cell_Dict.number_of_cells * sizeof(int*));      /* child_index[i_cell] will be allocated later */
        }
        else{

            _C.number_of_children = NULL;
            _C.child_index =           NULL;
        }
        
#endif
    }

    void layer_map_parent(const short i_layer)
    {
#if RP_NODE
        short debug_this_code = 0;

        if(upper_layer >= Solver_Dict.number_of_layers){

            Message("\nWARNING myid %d: Tried to map to non-existing parent of layer %d", myid, i_layer);

            return;
        }

        int i_cell, i_data, i_phase;

        int upper_cell;

        /* initialize upper-layer data */
        loop_phases{

            loop_cells_of_upper_layer{

                loop_data{

                    Topo.Cell[upper_layer].data[_i_data] = 0.0;
                }
            }
        }

        /* accumulate upper-layer data */
        loop_phases{

            loop_cells{

                upper_cell = _C.parent_cell[i_cell];

                loop_data{

                    Topo.Cell[upper_layer].data[i_phase][upper_cell][i_data] += _C.data[_i_data];
                }
            }
        }

        /* average upper-layer data */
        loop_phases{

            loop_cells_of_upper_layer{

                loop_data{

                    Topo.Cell[upper_layer].data[_i_data] /= (double) Topo.Cell[upper_layer].number_of_children[i_cell];
                }
            }
        }

        if(debug_this_code){

            i_data = 0;

            i_phase = 0;

            loop_cells_of_upper_layer{

                Topo.Cell[upper_layer].data[_i_data] = 0.0;
            }

            loop_cells{

                upper_cell = _C.parent_cell[i_cell];

                Topo.Cell[upper_layer].data[i_phase][upper_cell][i_data] += 1.0;
            }
        }
#endif
    }

    void layer_map_children(const short i_layer)
    {
#if RP_NODE
        short debug_this_code = 0;

        if(i_layer < 1){

            Message("\nWARNING myid %d: Tried to map to non-existing children of layer %d", myid, i_layer);

            return;
        }

        int i_cell, i_data, i_phase, i_child;

        int lower_cell;

        loop_phases{

            loop_cells{

                loop_data{

                    loop_children{

                        lower_cell = _C.child_index[i_cell][i_child];

                        Topo.Cell[lower_layer].data[i_phase][lower_cell][i_data] = _C.data[_i_data];
                    }
                }
            }
        }

        if(debug_this_code){

            i_data = 0;

            i_phase = 0;

            loop_cells_of_lower_layer{

                Topo.Cell[lower_layer].data[_i_data] = 0.0;
            }

            loop_cells{

                loop_children{

                    lower_cell = _C.child_index[i_cell][i_child];

                    Topo.Cell[lower_layer].data[i_phase][lower_cell][i_data] = _C.data[_i_data];
                }
            }
        }
#endif
    }

    void layer_map_from_to(const short from_layer, const short to_layer)
    {
#if RP_NODE

        if((to_layer >= Solver_Dict.number_of_layers) || (to_layer < 0)){

            Message("\nWARNING myid %d: Tried to map to non-existing layer %d", myid, to_layer);

            return;
        }

        if((from_layer >= Solver_Dict.number_of_layers) || (from_layer < 0)){

            Message("\nWARNING myid %d: Unreasonable mapping layer %d", myid, from_layer);

            return;
        }

        int i_layer;

        if(from_layer > to_layer){

            i_layer = from_layer;

            while(i_layer > to_layer){

                layer_map_children(i_layer);

                i_layer--;
            }
        }
        else if(from_layer < to_layer){

            i_layer = from_layer;

            while(i_layer < to_layer){

                layer_map_parent(i_layer);

                i_layer++;
            }
        }
#endif
    }

    void layer_read(void)
    {
        Message0("\n\nWARNING default_read: Not implemented yet !\n");      
    }

    void layer_map_data_to_new_vof(void)
    {
#if RP_NODE

#define local_debug_on  1
        
#if 1   // local vars

        int     i_layer, i_phase, i_cell, i_frame, i_frame_prev, i_data, i_adapt, i_face;
        
        int     c0, c1;
        
        double  data_before_stitching, data_after_stitching, available_data_change, relax_adaption;
        
        double  *data_min_of_neighbors = NULL, *data_max_of_neighbors = NULL;

#endif
        
        if((Solver.global_run_counter > 0) && ((Rec.frame_in_sequence == 0) || (Rec.jumped_at_last_frame))){

            i_layer = Solver.current_layer;
        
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

                        if(local_debug_on){
                            
                            Message0("\nDEBUG sequence stitching data before/after initial vof patch: %e/%e\n", data_before_stitching, data_after_stitching);
                        }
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

                            //Solver.warnings[code_run_update_frame]++; // to be implemented
                        }
                    }
                }
            }
        }       

#undef local_debug_on
        
#endif  
    }
    
#endif
