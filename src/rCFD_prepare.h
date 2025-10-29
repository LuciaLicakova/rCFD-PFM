/******************************************************************************
 * @internal
 * @file        rCFD_prepare.h
 * @copyright   (C) 2025
 *              Particulate Flow Modelling,
 *              Johannes Kepler University, Linz, Austria
 * @website     www.particulate-flow.at
 * @authors     Stefan Pirker
 * @authors     Daniel Queteschiner
 * @authors     Hannes Lumetzberger
 *****************************************************************************/

#ifndef RCFD_PREPARE_H
#define RCFD_PREPARE_H

#include "rCFD_types.h"
#include "rCFD_macros.h"
#include "rCFD_parallel.h"
#include "rCFD_free.h"

#if !defined(RCFD_STANDALONE)
void fluent_debug_test_displacement(double **test_displ, int post);
#endif

/**
 * @brief adds single cell-to-cell shift to global Tracer shift list (helper fct for prep_shift_from_displacement_fields)
 *
 * @param handle    pointer to previously created rCFD instance
 * @param i_layer   current layer index
 * @param i_phase   current phase index
 * @param c0, noce0, c1, node1, w0, c0_coords entities of shift (which should be added)
 * @retval 0 is success or -1 if error
 */    
int prep_shift_add_to_list(rCFD_type* rcfd, const int i_layer, const int i_phase, int c0, int node0, double w0, int c1, int node1, double *c0_coords)
{
#if RP_NODE

    int     i_dim;

    int     i_shift =         rcfd->C2C_Prep[i_phase].valid_shifts_count;
    int     max_shift_count = rcfd->C2C_Prep[i_phase].shifts_count;

    if(rcfd->Solver_Dict->mode != RCFD_MODE_PREPARATION){
        
        report_warning(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                       "[%d] prep_shift_add_to_list: only available for RCFD_MODE_PREPARATION", myid);
        return -1;
    }       

    if((i_shift >= 0) && (i_shift < max_shift_count)){

        rcfd->C2C_Prep[i_phase].c0   [i_shift] = c0;
        rcfd->C2C_Prep[i_phase].node0[i_shift] = node0;
        rcfd->C2C_Prep[i_phase].w0   [i_shift] = w0;
        rcfd->C2C_Prep[i_phase].c1   [i_shift] = c1;
        rcfd->C2C_Prep[i_phase].node1[i_shift] = node1;
        
        for(i_dim = 0; i_dim < 3; i_dim++){
            
            rcfd->C2C_Prep[i_phase].c0_coords[i_shift][i_dim] = c0_coords[i_dim];
        }

        rcfd->C2C_Prep[i_phase].valid_shifts_count = i_shift + 1;
        
        return 0;
    }
    else{

        report_warning(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                       "[%d] prep_shift_add_to_list: current_shift_index %d of phase %d out of range",
                       myid, i_shift, i_phase);
    }
#endif
    return -1;
}

/**
 * @brief creats per-node lists of primary cell-to-cell shifts from displacement fields (only RCFD_MODE_PREPARATION)
 *
 * @param handle    pointer to previously created rCFD instance
 * @param i_layer   current layer index
 * @param i_phase   current phase index
 * @retval number of shifts created or -1 if called by host or error
 */    
int prep_shift_from_displacement_fields(rCFD_type* rcfd, int i_layer, int i_phase)
{
#if RP_NODE

#define LOCAL_DEBUG 1

    if(rcfd->Solver_Dict->mode != RCFD_MODE_PREPARATION){
        
        report_warning(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                       "[%d] shift_from_displacement_fields: only available for RCFD_MODE_PREPARATION", myid);
        return -1;
    }

#if 1
    int     i_dim, i_cell, i_cell2, i_nnb, i_node, i_shift;

    int     int_cell_count = _CELL_DICT(i_layer).number_of_int_cells;
    int     prim_shifts_next_neigh_cell_count, prim_shifts_all_cell_count;
    int     prim_shifts_not_found_count, global_prim_shifts_not_found_count, prim_shifts_from_other_nodes_count;
    
    int     prim_shift_found, c0, node0, c1, node1, c0_nnb_min_dist, c0_nnb, c0_min_dist;
    
    int     *list_of_c0 = NULL;

    double  dist_sq, min_dist_sq, w0;
    double  x_displ[3];
    
    double  *cell_length = NULL, *c0_coords = NULL;
    double  *list_of_c0_coords = NULL, *list_of_dist = NULL;
    
    C2C_Shift_type prim_shifts_not_found, global_prim_shifts_not_found;

#endif

    // allocate and init local vars, set valid_shifts_count to zero
    {
        shift_initialize_lists(rcfd, &prim_shifts_not_found       );
        shift_initialize_lists(rcfd, &global_prim_shifts_not_found);
        
        shift_allocate_lists(rcfd, &prim_shifts_not_found, int_cell_count, RCFD_SHIFT_TYPE_PREPARATION);
        
        prim_shifts_next_neigh_cell_count =  0;
        prim_shifts_all_cell_count =         0;
        prim_shifts_not_found_count =        0;
        prim_shifts_from_other_nodes_count = 0;

        cell_length = malloc(int_cell_count * sizeof(double));

        for(i_cell = 0; i_cell < int_cell_count; i_cell++){

            cell_length[i_cell] = pow((3.0 / (4.0 * 3.14) * _C(i_layer).volume[i_cell]), (1./3.));   // radius of equivalent sphere
        }
        
        c0_coords = malloc(3 * sizeof(double));
        
        w0 = 1.0; // weight of prim shifts is always one
        
        rcfd->C2C_Prep[i_phase].valid_shifts_count = 0; // list should be empty before we start creating shifts
    }

    // look for primary shift (i.e. nearest {c0 <> x_displ(c1)} pairing) on myid
    for(i_cell = 0; i_cell < int_cell_count; i_cell++){

        if(_C(i_layer).vof[0][i_cell][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

            // init loop vars
            {
                prim_shift_found = 0;

                for(i_dim = 0; i_dim < 3; i_dim++){

                    x_displ[i_dim] = _C(i_layer).cfd_displ[i_phase][i_cell][i_dim];
                }

                c1 = i_cell;
            }

            // check nnb cells of _C(i_layer).cal_cell_id
            if(!prim_shift_found){

                c0_nnb_min_dist = c1;

                min_dist_sq = cell2point_distance_sq(rcfd, i_layer, c0_nnb_min_dist, x_displ);

                for(i_nnb = 0; i_nnb < _C(i_layer).number_of_next_neigh_cells[c1]; i_nnb++){

                    c0_nnb = _C(i_layer).next_neigh_cell[c1][i_nnb];

                    if(_C(i_layer).vof[0][c0_nnb][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                        dist_sq = cell2point_distance_sq(rcfd, i_layer, c0_nnb, x_displ);

                        if((c0_nnb < int_cell_count) && (dist_sq < min_dist_sq)){

                            c0_nnb_min_dist = c0_nnb;
                            min_dist_sq =     dist_sq;
                        }
                    }
                }

                if(min_dist_sq < cell_length[c0_nnb_min_dist] * cell_length[c0_nnb_min_dist]){
                    
                    for(i_dim = 0; i_dim < 3; i_dim++){
                        
                        c0_coords[i_dim] = _C(i_layer).x[c0_nnb_min_dist][i_dim];
                    }

                    prep_shift_add_to_list(rcfd, i_layer, i_phase, c0_nnb_min_dist, myid, w0, c1, myid, c0_coords);

                    prim_shift_found = 1;
                    
                    prim_shifts_next_neigh_cell_count ++;
                }
            }

            // check all cells of myid
            if(!prim_shift_found){

                min_dist_sq = rcfd->Prep_Dict->interpolation_great;

                c0_min_dist = -1;

                for(i_cell2 = 0; i_cell2 < int_cell_count; i_cell2++){

                    if(_C(i_layer).vof[0][i_cell2][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                        dist_sq = cell2point_distance_sq(rcfd, i_layer, i_cell2, x_displ);

                        if(dist_sq < min_dist_sq){

                            min_dist_sq = dist_sq;
                            c0_min_dist = i_cell2;
                        }
                    }
                }

                if((c0_min_dist != -1) && (min_dist_sq < cell_length[c0_min_dist] * cell_length[c0_min_dist])){
    
                    for(i_dim = 0; i_dim < 3; i_dim++){
                        
                        c0_coords[i_dim] = _C(i_layer).x[c0_nnb_min_dist][i_dim];
                    }

                    prep_shift_add_to_list(rcfd, i_layer, i_phase, c0_min_dist, myid, w0, c1, myid, c0_coords);

                    prim_shift_found = 1;

                    prim_shifts_all_cell_count++;
                }
            }
            
            // write all other shifts into lists of other nodes
            if(!prim_shift_found){

                prim_shifts_not_found.c0   [prim_shifts_not_found_count] =  c0_min_dist;
                prim_shifts_not_found.node0[prim_shifts_not_found_count] =  myid;
                prim_shifts_not_found.c1   [prim_shifts_not_found_count] =  c1;
                prim_shifts_not_found.node1[prim_shifts_not_found_count] =  myid;
                prim_shifts_not_found.dist [prim_shifts_not_found_count] =  min_dist_sq;

                for(i_dim = 0; i_dim < 3; i_dim++){

                    prim_shifts_not_found.displ    [prim_shifts_not_found_count][i_dim] = x_displ[i_dim];
                    prim_shifts_not_found.c0_coords[prim_shifts_not_found_count][i_dim] = _C(i_layer).x[c0_min_dist][i_dim];
                }

                prim_shifts_not_found_count++;
            }
        
        }
    }

    global_prim_shifts_not_found_count = PRF_GRSUM1(prim_shifts_not_found_count);

    // try to find remaining prim shifts on other nodes
    if(global_prim_shifts_not_found_count > 0){
    
        // provide global_prim_shifts_not_found lists for all nodes 
        {
            shift_allocate_lists(rcfd, 
                                &global_prim_shifts_not_found,
                                 global_prim_shifts_not_found_count,
                                 RCFD_SHIFT_TYPE_PREPARATION);
            
            parallel_gatherv0_shifts(rcfd, 
                                     prim_shifts_not_found,
                                     prim_shifts_not_found_count, 
                                    &global_prim_shifts_not_found,
                                     RCFD_SHIFT_TYPE_PREPARATION);
                                            
            parallel_bcast0_shifts(rcfd,
                                  &global_prim_shifts_not_found,
                                   global_prim_shifts_not_found_count,
                                   RCFD_SHIFT_TYPE_PREPARATION);
        }

        // loop all cells and try to find min_dist
        {
            for(i_shift = 0; i_shift < global_prim_shifts_not_found_count; i_shift++){

                if(global_prim_shifts_not_found.node1[i_shift] != myid){   // inter-node shift

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        x_displ[i_dim] = global_prim_shifts_not_found.displ[i_shift][i_dim];
                    }

                    if(topo_is_point_inside_bounding_box(rcfd, i_layer, x_displ)){

                        min_dist_sq = global_prim_shifts_not_found.dist[i_shift];

                        c0_min_dist = -1;

                        for(i_cell = 0; i_cell < int_cell_count; i_cell++){

                            if(_C(i_layer).vof[0][i_cell][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                                dist_sq = cell2point_distance_sq(rcfd, i_layer, i_cell, x_displ);

                                if(dist_sq < min_dist_sq){

                                    min_dist_sq = dist_sq;
                                    c0_min_dist = i_cell;
                                }
                            }
                        }

                        if(c0_min_dist != -1){

                            global_prim_shifts_not_found.c0   [i_shift] =  c0_min_dist;
                            global_prim_shifts_not_found.node0[i_shift] =  myid;
                            global_prim_shifts_not_found.dist [i_shift] =  min_dist_sq;
                            
                            for(i_dim = 0; i_dim < 3; i_dim++){
                                
                                global_prim_shifts_not_found.c0_coords[i_shift][i_dim] = _C(i_layer).x[c0_min_dist][i_dim];
                            }
                            
                            prim_shifts_from_other_nodes_count ++;
                        }
                    }
                }
            }
        }

        // node-zero adapts global list and broadcasts it to all nodes
        {
            
            if(myid == 0){

                list_of_c0 =        (int*)malloc   (    global_prim_shifts_not_found_count * sizeof(int));
                list_of_dist =      (double*)malloc(    global_prim_shifts_not_found_count * sizeof(double));
                list_of_c0_coords = (double*)malloc(3 * global_prim_shifts_not_found_count * sizeof(double));

                for(i_node = 1; i_node < compute_node_count; i_node++){

                    PRF_CRECV_INT (i_node, list_of_c0,            global_prim_shifts_not_found_count, i_node);
                    PRF_CRECV_REAL(i_node, list_of_dist,          global_prim_shifts_not_found_count, i_node);
                    PRF_CRECV_REAL(i_node, list_of_c0_coords, 3 * global_prim_shifts_not_found_count, i_node);

                    for(i_shift = 0; i_shift < global_prim_shifts_not_found_count; i_shift++){

                        if(list_of_dist[i_shift] < global_prim_shifts_not_found.dist[i_shift]){

                            global_prim_shifts_not_found.c0   [i_shift] = list_of_c0[i_shift];
                            global_prim_shifts_not_found.node0[i_shift] = i_node;
                            
                            global_prim_shifts_not_found.dist [i_shift] = list_of_dist[i_shift];
                            
                            for(i_dim = 0; i_dim < 3; i_dim++){
                                
                                global_prim_shifts_not_found.c0_coords[i_shift][i_dim] = list_of_c0_coords[(3 * i_shift + i_dim)];
                            }                           
                        }
                    }
                }

                free(list_of_c0);
                free(list_of_dist);
                free(list_of_c0_coords);
            }

            if(myid> 0){
                
                PRF_CSEND_INT (node_zero, global_prim_shifts_not_found.c0,               global_prim_shifts_not_found_count, myid);
                PRF_CSEND_REAL(node_zero, global_prim_shifts_not_found.dist,             global_prim_shifts_not_found_count, myid);
                PRF_CSEND_REAL(node_zero, global_prim_shifts_not_found.c0_coords[0], 3 * global_prim_shifts_not_found_count, myid);
            }
            
            parallel_bcast0_shifts(rcfd, 
                                  &global_prim_shifts_not_found, 
                                   global_prim_shifts_not_found_count,
                                   RCFD_SHIFT_TYPE_PREPARATION);

        }

        // add shifts
        {
            for(i_shift = 0; i_shift < global_prim_shifts_not_found_count; i_shift++){

                if(global_prim_shifts_not_found.node1[i_shift] == myid){

                    c0 =    global_prim_shifts_not_found.c0   [i_shift];
                    node0 = global_prim_shifts_not_found.node0[i_shift];
                    c1 =    global_prim_shifts_not_found.c1   [i_shift];
                    node1 = myid;

                    for(i_dim = 0; i_dim < 3; i_dim++){
                        
                        c0_coords[i_dim] = global_prim_shifts_not_found.c0_coords[i_shift][i_dim];
                    }
                    
                    prep_shift_add_to_list(rcfd, i_layer, i_phase, c0, node0, w0, c1, node1, c0_coords);
                }
            }
        }

        int check_shift_error = shift_check_shift_error(rcfd, &rcfd->C2C_Prep[i_phase], RCFD_SHIFT_TYPE_PREPARATION);

        report_debug(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
            "[%d] shift_check_shift of rcfd->C2C_Prep[i_phase] with %d valid shifts gives return value %d", 
            myid, rcfd->C2C_Prep[i_phase].valid_shifts_count, check_shift_error);
    
    }

    // free local vars
    {
        free(cell_length);
        free(c0_coords  );

        free_lists_of_shift(rcfd, &prim_shifts_not_found       );
        free_lists_of_shift(rcfd, &global_prim_shifts_not_found);
    }

    if(LOCAL_DEBUG){

        report_debug(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                     "[%d] shift_from_displacement_fields: next_neigh %d, all_cell %d, not_found %d, found_on_other_node %d",
                     myid, 
                     prim_shifts_next_neigh_cell_count, 
                     prim_shifts_all_cell_count, 
                     prim_shifts_not_found_count,
                     prim_shifts_from_other_nodes_count);
    }

    return rcfd->C2C_Prep[i_phase].valid_shifts_count;

#undef LOCAL_DEBUG

#endif

    return -1;
}

/**
 * @brief Check the error between the displacement calculated based on
 *        cell-to-cell shifts and the displacement calculated via CFD
 *        (helper fct for prep_interpolate_shifts)
 *
 * @param rcfd      pointer to rCFD instance
 * @param i_phase   specifies the phase for which the displacement is tested
 * @param post      flag to indicate whether function is called pre or post
 *                  interpolation of cell-to-cell shifts
 **/
void prep_test_displacement(rCFD_type *rcfd, int i_phase, int called_after_interpolation)
{
#if RP_NODE

#if 1   // local var declarations
    int     i_dim, i_cell, i_shift;
    int     c0, node0, c1, node1;
    int     i_layer = 0;
    int     shift_count = rcfd->C2C_Prep[i_phase].valid_shifts_count;
    int     cell_count = _CELL_DICT(i_layer).number_of_cells;
    double  w0;
    double  total_error, total_volume;
    double  **test_displ = NULL;
#endif

    // alloc test_displ, initializations
    {
        test_displ = malloc_r_2d(cell_count, 3);
        memset(test_displ[0], 0.0, (3 * cell_count));

        memset(_C(i_layer).weight_after_shift, 0.0, cell_count * sizeof(double));
    }

    // loop C2Cs and set displacement field
    {
        for(i_shift = 0; i_shift < shift_count; i_shift++){

            c0 =    rcfd->C2C_Prep[i_phase].c0   [i_shift];
            node0 = rcfd->C2C_Prep[i_phase].node0[i_shift];
            c1 =    rcfd->C2C_Prep[i_phase].c1   [i_shift];
            node1 = rcfd->C2C_Prep[i_phase].node1[i_shift];
            w0 =    rcfd->C2C_Prep[i_phase].w0   [i_shift];

            if(node0 == node1){

                if(w0 > 0.0){

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        test_displ[c1][i_dim] =
                            (w0 * _C(i_layer).x[c0][i_dim] + _C(i_layer).weight_after_shift[c1] * test_displ[c1][i_dim]) /
                            (w0 + _C(i_layer).weight_after_shift[c1]);
                    }

                    _C(i_layer).weight_after_shift[c1] += w0;
                }
            }
        }
    }

    // analyze global error, set new displacement field
    {
        total_volume = 0.0;
        total_error =  0.0;

        for(i_cell = 0; i_cell < cell_count; i_cell++){

            if((_C(i_layer).vof[0][i_cell][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit) &&
               (_C(i_layer).weight_after_shift[i_cell] > 0.0)) {

                total_volume += _C(i_layer).volume[i_cell];

                for(i_dim = 0; i_dim < 3; i_dim++){

                    total_error += fabs(_C(i_layer).volume[i_cell]
                                        * (_C(i_layer).cfd_displ[i_phase][i_cell][i_dim] - test_displ[i_cell][i_dim])
                                        / (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim])); //error independent of bounding-box-size
                }
            }
        }

        total_volume = PRF_GRSUM1(total_volume);
        total_error =  PRF_GRSUM1(total_error);

        if(total_volume > 0.0) total_error /= total_volume;
    }

#if !defined(RCFD_STANDALONE)
    // write debug information to UDMI
    fluent_debug_test_displacement(test_displ, called_after_interpolation);
#endif // RCFD_STANDALONE

    // free local vars
    {
        free_r_2d(test_displ);
    }

    report_info0(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                 "prep_test_displacement (layer %d phase %d):"
                 " %s interpolation error (intra-process approx.): %e (m/m3)",
                 i_layer, i_phase, called_after_interpolation?"post":"pre ", total_error);
#endif // RP_NODE
}

#if RP_NODE // helper fcts for prep_interpolate_shifts_inside_node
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
int find_closest_cell(rCFD_type *rcfd, int i_layer, int i_phase, int c0, const double *x_cal)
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
 * @param current_phase               the current phase (necessary for vof_cutoff)
 * @return number of aligned neighbor cells or -1 if there were more than len_aligned_neigh_list
 */
int find_aligned_neighbors(int c0, const double *vec_c0_cal, double **cell_centers,
                           const int *next_neigh_cells, int len_next_neigh_cells,
                           int *aligned_neigh_list, int len_aligned_neigh_list,
                           double **cell_vofs, int vof_cutoff,
                           int current_phase)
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

        if(cell_vofs[c0_nb][current_phase] > vof_cutoff){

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
void setup_shift_matrix_3d(const C2C_Shift_type *new_shifts, double **M, double **cell_centers)
{
    int i_dim;

    for(i_dim = 0; i_dim < 3; i_dim++){

        M[i_dim][0] = cell_centers[new_shifts->c0[1]][i_dim] - cell_centers[new_shifts->c0[0]][i_dim];
        M[i_dim][1] = cell_centers[new_shifts->c0[2]][i_dim] - cell_centers[new_shifts->c0[0]][i_dim];
        M[i_dim][2] = cell_centers[new_shifts->c0[3]][i_dim] - cell_centers[new_shifts->c0[0]][i_dim];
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
void setup_shift_matrix_2d(const C2C_Shift_type *new_shifts, double **M, double **cell_centers)
{
    int i_dim;
    double a[3], b[3], axb[3];

    for(i_dim = 0; i_dim < 3; i_dim++){

        a[i_dim] = cell_centers[new_shifts->c0[1]][i_dim] - cell_centers[new_shifts->c0[0]][i_dim];
        b[i_dim] = cell_centers[new_shifts->c0[2]][i_dim] - cell_centers[new_shifts->c0[0]][i_dim];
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

void set_c0_coords(C2C_Shift_type *shifts, int shifts_count, double **cell_centers)
{
#if RP_NODE
    int i_dim, i_shift;
    
    int c0;
    
    for(i_shift = 0; i_shift < shifts_count; i_shift++){
        
        c0 = shifts->c0[i_shift];
        
        if(c0 >= 0){
        
            for(i_dim = 0; i_dim < 3; i_dim++){
                
                shifts->c0_coords[i_shift][i_dim] = cell_centers[c0][i_dim];
            }
        }
    }
#endif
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
int interpolate_vec_c0_displ(const double *vec_c0_cal, C2C_Shift_type *new_shifts,
                             const int *aligned_neigh_list, int len_aligned_neigh_list,
                             double **cell_centers)
{
    // allocate and init M, M_inv
    int nbytes = 3 * 3 * sizeof(double);
    int new_shifts_count = 4;

    int i_neighbors[3]= {0,1,2}; // indices to iterate through all combinations of neighbors
    double det;

    double **M       = malloc_r_2d(3, 3);
    double **M_inv   = malloc_r_2d(3, 3);

    memset(M[0],    0, nbytes);
    memset(M_inv[0],0, nbytes);

    // loop over indices of aligned nb cells
    while(i_neighbors[2] < (len_aligned_neigh_list - 3)){

        // set vectors to triple nb cells
        new_shifts->c0[1] = aligned_neigh_list[i_neighbors[0]];
        new_shifts->c0[2] = aligned_neigh_list[i_neighbors[1]];
        new_shifts->c0[3] = aligned_neigh_list[i_neighbors[2]];

        setup_shift_matrix_3d(new_shifts, M, cell_centers);

        // calculate individual weights
        det = inverse_3x3(M, M_inv);

        if(det != 0.0){

            new_shifts->w0[1] = M_inv[0][0]*vec_c0_cal[0] + M_inv[0][1]*vec_c0_cal[1] + M_inv[0][2]*vec_c0_cal[2];
            new_shifts->w0[2] = M_inv[1][0]*vec_c0_cal[0] + M_inv[1][1]*vec_c0_cal[1] + M_inv[1][2]*vec_c0_cal[2];
            new_shifts->w0[3] = M_inv[2][0]*vec_c0_cal[0] + M_inv[2][1]*vec_c0_cal[1] + M_inv[2][2]*vec_c0_cal[2];

            new_shifts->w0[0] = 1.0 - (new_shifts->w0[1] + new_shifts->w0[2] + new_shifts->w0[3]);
            
            set_c0_coords(new_shifts, new_shifts_count, cell_centers);
        }
        else{

            new_shifts->w0[0] = -1.0;
            new_shifts->w0[1] = -1.0;
            new_shifts->w0[2] = -1.0;
            new_shifts->w0[3] = -1.0;
        }

        // check if all pos - return sucessfully if true
        if( (new_shifts->w0[0] > 0.0) &&
            (new_shifts->w0[1] > 0.0) &&
            (new_shifts->w0[2] > 0.0) &&
            (new_shifts->w0[3] > 0.0)){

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

    new_shifts->w0[0] = -1.0;
    new_shifts->w0[1] = -1.0;
    new_shifts->w0[2] = -1.0;
    new_shifts->w0[3] = -1.0;

    return 0;
}

double calc_projection_accuracy(const double *vec_c0_cal,
                                const C2C_Shift_type *new_shifts, int new_shifts_count,
                                double **cell_centers)
{
    int i_dim, i_shift;
    double displ_pos[3] = {cell_centers[new_shifts->c0[0]][0] + vec_c0_cal[0],
                           cell_centers[new_shifts->c0[0]][1] + vec_c0_cal[1],
                           cell_centers[new_shifts->c0[0]][2] + vec_c0_cal[2]};
    double proj_pos[3] = {0.0, 0.0, 0.0};
    double weight;

    //assume the weights sum up to 1, otherwise we would have to divide by weight
    for(i_shift = 0; i_shift < new_shifts_count; i_shift++){

        for(i_dim = 0; i_dim < 3; i_dim++){

            proj_pos[i_dim] += cell_centers[new_shifts->c0[i_shift]][i_dim] * (new_shifts->w0[i_shift]);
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
void project_vec_c0_displ(const double *vec_c0_cal, C2C_Shift_type *min_new_shifts,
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

    C2C_Shift_type new_shifts;
    
    new_shifts.c0 = malloc(3 * sizeof(int));    // cannot use shift_allocate_lists because *rcfd is not available
    new_shifts.w0 = malloc(3 * sizeof(double));
    
    new_shifts.c0[0] = min_new_shifts->c0[0];

    // FIRST: Try 2D-Interpolation (only use i_neighbors[0,1] and their cross-product for interpolation)
    // loop over indices of aligned nb cells

    while(i_neighbors[2] < (len_aligned_neigh_list + 1) && len_aligned_neigh_list > 1){

        // set vectors to tuple nb cells
        new_shifts.c0[1] = aligned_neigh_list[i_neighbors[0]];
        new_shifts.c0[2] = aligned_neigh_list[i_neighbors[1]];

        setup_shift_matrix_2d(&new_shifts, M, cell_centers);

        // calculate individual weights
        det = inverse_3x3(M, M_inv);

        if(det != 0.0){

            new_shifts.w0[1] = M_inv[0][0]*vec_c0_cal[0] + M_inv[0][1]*vec_c0_cal[1] + M_inv[0][2]*vec_c0_cal[2];
            new_shifts.w0[2] = M_inv[1][0]*vec_c0_cal[0] + M_inv[1][1]*vec_c0_cal[1] + M_inv[1][2]*vec_c0_cal[2];

            new_shifts.w0[0] = 1.0 - (new_shifts.w0[1] + new_shifts.w0[2]);
        }
        else{

            new_shifts.w0[0] = -1.0;
            new_shifts.w0[1] = -1.0;
            new_shifts.w0[2] = -1.0;
        }

        // check if all weights pos and if projection distance is smaller - if it is:
        // reset min_new_shifts to better projection
        if( (new_shifts.w0[0] > 0.0) &&
            (new_shifts.w0[1] > 0.0) &&
            (new_shifts.w0[2] > 0.0)){

            current_proj_dist = calc_projection_accuracy(vec_c0_cal, &new_shifts, 3, cell_centers);

            if(current_proj_dist < min_proj_dist || min_proj_dist < 0.0){

                min_proj_dist = current_proj_dist;
                
                min_new_shifts->w0[0] = new_shifts.w0[0];
                min_new_shifts->w0[1] = new_shifts.w0[1];
                min_new_shifts->w0[2] = new_shifts.w0[2];
                
                min_new_shifts->c0[1] = new_shifts.c0[1];
                min_new_shifts->c0[2] = new_shifts.c0[2];
                
                set_c0_coords(min_new_shifts, 3, cell_centers);
            }
        }

        // advance indices i_neighbors
        advance_indices(i_neighbors, 0);
    }

    // SECOND: Try 1D Interpolation (by using the closest cell and i_neighbors[0])

    int i_dim;
    // vector between cell centers of closest cell and i_neighbors[0]
    double c2c_vector[3], c2c_vec_length;

    new_shifts.w0[2] = -1.0;

    for(i_neighbors[0] = 0; i_neighbors[0] < len_aligned_neigh_list; i_neighbors[0]++){

        new_shifts.c0[1] = aligned_neigh_list[i_neighbors[0]];
        c2c_vec_length = 0.0;

        //calc c2c_vector and it's length
        for(i_dim = 0; i_dim < 3; i_dim++){
            c2c_vector[i_dim] =   cell_centers[new_shifts.c0[1]][i_dim]
                                - cell_centers[new_shifts.c0[0]][i_dim];
            c2c_vec_length += c2c_vector[i_dim] * c2c_vector[i_dim];
        }
        c2c_vec_length = sqrt(c2c_vec_length);

        // weight is calculated by:
        // c2c_vector . vec_c0_cal / |c2c_vector|^2 = cos(theta) * |vec_c0_cal| / |c2c_vector|
        // which can be seen as the length of vec_c0_cal when you project it onto c2c_vector,
        // diviced by the length of c2c_vector itself.
        // In other words: It is the length ratio between the projected vec_c0_cal and c2c_vector.
        new_shifts.w0[1] = scalar_projection(vec_c0_cal, c2c_vector) / c2c_vec_length;

        // check if all weights pos and if projection distance is smaller - if it is:
        // reset min_new_shifts to better projection
        if(new_shifts.w0[1] <= 1.0 && new_shifts.w0[1] >= 0.0){

            new_shifts.w0[0] = 1.0 - new_shifts.w0[1];

            current_proj_dist = calc_projection_accuracy(vec_c0_cal, &new_shifts, 2, cell_centers);

            if(current_proj_dist < min_proj_dist || min_proj_dist < 0.0){

                min_proj_dist = current_proj_dist;

                min_new_shifts->w0[0] = new_shifts.w0[0];
                min_new_shifts->w0[1] = new_shifts.w0[1];
                min_new_shifts->w0[2] = new_shifts.w0[2];
                
                min_new_shifts->c0[1] = new_shifts.c0[1];
                min_new_shifts->c0[2] = new_shifts.c0[2];
                
                set_c0_coords(min_new_shifts, 3, cell_centers);
            }
        }
    }

    new_shifts.w0[0] = 1.0;
    current_proj_dist = calc_projection_accuracy(vec_c0_cal, &new_shifts, 1, cell_centers);

    // if 2D and 1D interpolation failed, fall back to 0D interpolation
    // by using closest cell_center
    if(current_proj_dist < min_proj_dist || min_proj_dist < 0.0){

        min_new_shifts->w0[0] = 1.0;
        min_new_shifts->w0[1] = -1.0;
        min_new_shifts->w0[2] = -1.0;
        
        set_c0_coords(min_new_shifts, 1, cell_centers);
    }

    // free M, M_inv
    free_r_2d(M);
    free_r_2d(M_inv);
    free(new_shifts.c0);
    free(new_shifts.w0);
}

/**
 * @brief Multiply the weights of the given shifts with the vof of the
 *        corresponding c0 cell and re-normalize the resulting weigths
 *
 * @param new_shifts        list of C2C shifts to be re-weighted
 * @param new_shifts_count    length of new_shifts
 * @param vofs              list of vofs to be used as factors for the new weight.
 * @param current_phase           the phase for which the vof should be used.
 */
void shift_multiply_weights_with_vof(C2C_Shift_type *new_shifts, int new_shifts_count, double **vofs, int current_phase)
{
    int i_shift;
    double sum_of_weights = 0.0;

    for(i_shift = 0; i_shift < new_shifts_count; i_shift++){

        if(new_shifts->w0[i_shift] > 0.0){

            new_shifts->w0[i_shift] *= vofs[new_shifts->c0[i_shift]][current_phase];
            sum_of_weights += new_shifts->w0[i_shift];
        }
    }

    if(sum_of_weights > 0.0){

        double inv_sum_of_weights = 1.0/sum_of_weights;

        for(i_shift = 0; i_shift < new_shifts_count; i_shift++){

            if(new_shifts->w0[i_shift] > 0.0){

                new_shifts->w0[i_shift] *= inv_sum_of_weights;
            }
        }
    }
}

/**
 * @brief prune new_shifts.
 *
 * @param new_shifts        list of new shifts
 * @param new_shifts_count  number of new shifts
 * @param min_shifts_after_pruning sets how many shifts should remain at the very least
 * @param pruning_weight    sets the minimal weight fraction for pruning shifts
 * @return either 0 or -1 if error
 */
int prune_shifts(C2C_Shift_type *new_shifts, int new_shifts_count,
                 int min_shifts_after_pruning, double pruning_weight)
{
    double sum_of_weights = 0.0, new_sum_of_weights;
    double *weights = (double*)malloc(new_shifts_count * sizeof(double));

    int *sorted_ids;
    int i;

    // calc sum_of_weights for comparison with pruning_weight and weights for argsort
    for(i = 0; i < new_shifts_count; i++){

        if(new_shifts->w0[i] > 0.0){

            sum_of_weights += new_shifts->w0[i];
        }

        weights[i] = new_shifts->w0[i];
    }

    //sort shifts with their weights.
    sorted_ids = selectionArgsort(weights, new_shifts_count, 0);

    free(weights);

    for(i = 0; i < new_shifts_count; i++){

        // mark pruned shifts
        if( (i >= min_shifts_after_pruning) &&
            (new_shifts->w0[sorted_ids[i]] / sum_of_weights) < pruning_weight){
                
            new_shifts->w0[sorted_ids[i]] = -1.0;
        }
    }

    new_sum_of_weights = 0.0;

    for(i = 0; i < new_shifts_count; i++){

        if(new_shifts->w0[i] > 0.0){

            new_sum_of_weights += new_shifts->w0[i];
        }
    }

    if(new_sum_of_weights > 0.0){
        
        for(i = 0; i < new_shifts_count; i++){

            if(new_shifts->w0[i] > 0.0){

                new_shifts->w0[i] *= sum_of_weights / new_sum_of_weights;
            }
        }   
    }

    free(sorted_ids);

    return 0;
}

/**
 * @brief add valid new_shifts to global list
 *
 * @param shifts             global list of shifts (primary and interolated)
 * @param i_prim_shift       current primary shift index
 * @param new_shifts         list of new shifts
 * @param new_shifts_count   number of new shifts
 * @param added_shifts_count number of added shifts (< new_shifts_count)
 * @return either 0 or -1 if error
 */
int add_valid_new_shifts(rCFD_type *rcfd,
                         C2C_Shift_type *shifts_to_be_interpolated, 
                         int i_prim_shift,
                         int i_interpolated_shift,
                         C2C_Shift_type *new_shifts, 
                         int new_shifts_count, 
                         int *added_shifts_count)
{
#if RP_NODE
    int i_new_shift, i_valid_new_shift = 0, i_dim;
    int i_layer = rcfd->Solver->current_layer;
    int c0;

    i_valid_new_shift = 0;

    for(i_new_shift = 0; i_new_shift < new_shifts_count; i_new_shift++){
        
        if(shift_check_shift_index_error(rcfd, new_shifts, i_new_shift, RCFD_SHIFT_TYPE_PREPARATION)){
            
            new_shifts->w0[i_new_shift] = -1.0;
        }
        else{

            i_valid_new_shift++;
            
            c0 = new_shifts->c0[i_new_shift];

            if(i_valid_new_shift == 1){

                shift_copy_one_in_list(rcfd, 
                                       shifts_to_be_interpolated, i_prim_shift,
                                       new_shifts, i_new_shift,
                                       RCFD_SHIFT_TYPE_PREPARATION);
                    
                for(i_dim = 1; i_dim < 3; i_dim++){
                
                    shifts_to_be_interpolated->c0_coords[i_prim_shift][i_dim] = _C(i_layer).x[c0][i_dim];
                }
            }
            else{

                shift_copy_one_in_list(rcfd, 
                                       shifts_to_be_interpolated, i_interpolated_shift,
                                       new_shifts, i_new_shift,
                                       RCFD_SHIFT_TYPE_PREPARATION);

                for(i_dim = 1; i_dim < 3; i_dim++){
                
                    shifts_to_be_interpolated->c0_coords[i_interpolated_shift][i_dim] = _C(i_layer).x[c0][i_dim];
                }

                i_interpolated_shift++;
            }
        }
    }
    
    if(i_valid_new_shift < 1){ 
    
        *added_shifts_count = 0;    // original primary shifts just stays in place, no new shift added
    }
    else{
        
        *added_shifts_count = i_valid_new_shift - 1;  // first i_valid just adapts primary shift, rest is added 
    }
    
    return 0;
#endif
    return -1;
}


/**
 * @brief Count the number of valid shifts (with a weight larger than zero)
 *        contained in the given list of shifts.
 *
 * @param new_shifts list of C2C shifts
 * @param new_shifts_count length of new_shifts
 * @return Number of valid shifts (-1 as one shift is old)
 */
int valid_new_shifts(C2C_Shift_type *new_shifts, int new_shifts_count)
{
    int i, valid_shifts = 0;

    for(i = 0; i < new_shifts_count; i++){

        if(new_shifts->w0[i] > 0.0){

            valid_shifts++;
        }
    }

    // one shift was old
    return valid_shifts - 1;
}

#endif	// helper fcts

int prep_interpolate_shifts_inside_node(rCFD_type *rcfd,
                                        int i_layer, int i_phase,
                                        C2C_Shift_type *shifts_inside_node,
                                        int *shifts_inside_node_count,
                                        double **displ)
{
#if RP_NODE
    /* known limitations
        if format == RCFD_INTERP_NEAREST_ALIGNED_NEIGHBOR_CELLS:
            in some cases three c0-nb cells are not enough to reach cal_x (we might need to use more nb cells)
    */
#define DEBUG_LOCAL 1

#if 1
    int     i_shift, i_dim, i_interpolate, n_align_neigh_cells;
    int     success_interpolation, unaligned_count, aligned_wo_success_count, aligned_w_success_count, pruning_count;
    int     valid_new_shifts_count_before_pruning, valid_new_shifts_count_after_pruning, added_shifts_count, total_added_shifts_count;
    int     *aligned_neigh_list = NULL;
    double  vec_c0_displ[3];
    int     new_shifts_count;
    int     shifts_count;

    C2C_Shift_type  new_shifts;
#endif
    
    // init global counters, allocate aligned_neigh_list, new_shifts
    {
        aligned_neigh_list = malloc(rcfd->Prep_Dict->interpolation_max_number_of_aligned_neigh_cells * sizeof(int));

        unaligned_count =          0;
        aligned_wo_success_count = 0;
        aligned_w_success_count =  0;
        pruning_count =            0;
        
        new_shifts_count = 4; // interpolation will sum up to 4 shifts per original shift
        shift_allocate_lists(rcfd, &new_shifts, new_shifts_count, RCFD_SHIFT_TYPE_PREPARATION);
        new_shifts.valid_shifts_count = new_shifts_count;
        
        shifts_count = *shifts_inside_node_count;

        total_added_shifts_count = 0;
    }

    // loop primary shifts and add new shifts by interpolation
    for(i_shift = 0; i_shift < shifts_count; i_shift++){

        success_interpolation = 0;

        for(i_interpolate = 0; i_interpolate < new_shifts_count; i_interpolate++){  // new_shifts_count = 4

            shift_copy_one_in_list(rcfd, 
                                   &new_shifts, i_interpolate,
                                   shifts_inside_node, i_shift,
                                   RCFD_SHIFT_TYPE_PREPARATION);

            if(i_interpolate > 0){
                
                new_shifts.c0[i_interpolate] = -1;
                new_shifts.w0[i_interpolate] = -1.0;
            }
        }

        // vec x_c0 to displ[i_shift]
        for(i_dim = 0; i_dim < 3; i_dim++){

            vec_c0_displ[i_dim] = displ[i_shift][i_dim] - _C(i_layer).x[new_shifts.c0[0]][i_dim];
        }

        // create list of aligned nb cells
        // aligned cells are cells that can be used to interpolate displ[i_shift],
        // unaligned cells can only extrapolate displ[i_shift].
        n_align_neigh_cells = find_aligned_neighbors(new_shifts.c0[0],
                                                     vec_c0_displ,
                                                     _C(i_layer).x,
                                                     _C(i_layer).next_neigh_cell[new_shifts.c0[0]],
                                                     _C(i_layer).number_of_next_neigh_cells[new_shifts.c0[0]],
                                                     aligned_neigh_list,
                                                     rcfd->Prep_Dict->interpolation_max_number_of_aligned_neigh_cells,
                                                     _C(i_layer).vof[0],
                                                     rcfd->Solver_Dict->vof_cutoff_limit,
                                                     i_phase);
                                                     
        // warning if aligned neighbour list is full
        if(n_align_neigh_cells == -1){
        
            report_warning(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                           "[%d] shift_calibrate: find_aligned_neighbors (list is full for cell %d)", 
                           myid, new_shifts.c0[0]);
                           
            n_align_neigh_cells = rcfd->Prep_Dict->interpolation_max_number_of_aligned_neigh_cells;
        }

        // if three or more aligned cells have been found, try to interpolate.
        if(n_align_neigh_cells >= 3){

            success_interpolation = interpolate_vec_c0_displ(vec_c0_displ, 
                                                             &new_shifts, 
                                                             aligned_neigh_list, 
                                                             n_align_neigh_cells, 
                                                             _C(i_layer).x);

            if(success_interpolation)   aligned_w_success_count  ++;
            else                        aligned_wo_success_count ++;
        }
        else{

            unaligned_count ++;
        }

        if(!success_interpolation){ // 2D or 1D projection - whichever gives the smallest projection error

            project_vec_c0_displ(vec_c0_displ, 
                                 &new_shifts, 
                                 aligned_neigh_list, 
                                 n_align_neigh_cells, 
                                 _C(i_layer).x);
        }

        // adapt the weights of all valid shifts with their vof's
        if((rcfd->Solver_Dict->number_of_phases > 1) && 
           (rcfd->Prep_Dict  ->interpolation_multiply_shift_weights_with_vof_on)){

            shift_multiply_weights_with_vof(&new_shifts, 
                                            new_shifts_count, 
                                            _C(i_layer).vof[0], 
                                            i_phase);
        }

        // prune new shifts
        if(rcfd->Prep_Dict->interpolation_pruning_on){
            
            valid_new_shifts_count_before_pruning = valid_new_shifts(&new_shifts, new_shifts_count);
            
            prune_shifts(&new_shifts,
                         new_shifts_count,
                         rcfd->Prep_Dict->interpolation_min_shifts_after_pruning,
                         rcfd->Prep_Dict->interpolation_pruning_weight);
            
            valid_new_shifts_count_after_pruning = valid_new_shifts(&new_shifts, new_shifts_count);
            
            pruning_count += (valid_new_shifts_count_before_pruning - valid_new_shifts_count_after_pruning);
        }

        // add valid new shifts
        {
            add_valid_new_shifts(rcfd,
                                 shifts_inside_node,
                                 i_shift,
                                 shifts_count + total_added_shifts_count,   // index for newly to be added shifts
                                 &new_shifts,
                                 new_shifts_count,
                                 &added_shifts_count);

                total_added_shifts_count += added_shifts_count;
        }

    } // loop shifts_inside_node

    // free local var
    {
        free_lists_of_shift(rcfd, &new_shifts);
        free(aligned_neigh_list);
    }

    *shifts_inside_node_count = shifts_count + total_added_shifts_count;

    if(DEBUG_LOCAL){

        report_debug(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                     "[%d] prep_interpolate_shifts_inside_node: total added shifts %d "
                     "(unaligned %d, aligned_w/o_sucess %d, aligned_success %d, pruning_count %d)",
                     myid, total_added_shifts_count,
                     unaligned_count, aligned_wo_success_count, aligned_w_success_count, pruning_count);
    }

    return 0;

#undef DEBUG_LOCAL

#endif // RP_NODE

    return -1;
}

/**
 * @brief Interpolate cross-partition cell-to-cell shifts
 *
 * @param rcfd      pointer to rCFD instance
 * @param i_layer   specifies the cell layer
 * @param i_phase   specifies the phase
 * @param shift_to_me   array to be filled with cell-to-cell shifts to this compute node
 * @return the number of cell-to-cell shifts to this compute node
 */
int prep_interpolate_parallel_shifts(rCFD_type *rcfd, int i_layer, int i_phase, C2C_shift_type **shift_to_me)
{
#if RP_NODE
    int i_dim, i_node, i_shift;
    int i_shift_new, i_shift_to_my_node, i_shift_from_my_node;
    int node0, node1, c1;
    int index_in_global_list, global_inter_node_shift_count;
    int number_of_shifts_wo_calibration, shift_to_my_node_count, shifts_from_my_node_count;
    int *list_of_int = NULL, *node_to_global_shift_count = NULL, *global_to_node_shift_count = NULL;
    double *shift_to_my_node_cal_coords = NULL, *global_inter_node_shift_cal_coords = NULL;
    double *shifts_from_my_node_cal_coords = NULL, *list_of_double = NULL, *list_of_w0 = NULL;
    C2C_shift_type *shift_to_my_node = NULL, *global_inter_node_shift = NULL, *shifts_from_my_node = NULL;

    number_of_shifts_wo_calibration = rcfd->Tracer->monitor_counter[i_phase];

    // allocate and collect shift_to_my_node, shift_to_my_node_cal_coords
    {
        // get number of per-node shift_to_my_node
        {
            i_shift_to_my_node = 0;

            for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                if((node1 == myid) && (node0 != myid)){

                    i_shift_to_my_node++;
                }
            }

            shift_to_my_node_count = i_shift_to_my_node;
        }

        // allocate lists of shift_to_my_node and shift_to_my_node_cal_coords
        if(shift_to_my_node_count > 0){

            // list of shift_to_my_node should also host new shifts after interpolation (hence 4 x shift_to_my_node_count)
            shift_to_my_node = (C2C_shift_type*)malloc((4 * shift_to_my_node_count) * sizeof(C2C_shift_type));

            // shift_to_my_node_cal_coords is only needed for uncalibrated shifts (3 x because of 3-dim coords)
            shift_to_my_node_cal_coords = (double*)malloc((3 * shift_to_my_node_count) * sizeof(double));
        }

        // fill lists of shift_to_my_node and shift_to_my_node_cal_coords
        {
            i_shift_to_my_node = 0;

            for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                if((node1 == myid) && (node0 != myid)){

                    shiftcpy(&shift_to_my_node[i_shift_to_my_node], &rcfd->Tracer->shifts[i_phase][i_shift]);

                    c1 = shift_to_my_node[i_shift_to_my_node].c1;

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        shift_to_my_node_cal_coords[(3 * i_shift_to_my_node + i_dim)] = _C(i_layer).cfd_displ[i_phase][c1][i_dim];
                    }

                    i_shift_to_my_node++;
                }
            }
        }
    }

    // nodes send shift_to_my_node to node-0
    if(myid > 0){

        PRF_CSEND_INT(node_zero, &shift_to_my_node_count, 1, myid);

        if(shift_to_my_node_count > 0){

            list_of_int = (int*)malloc(4 * shift_to_my_node_count * sizeof(int));
            list_of_w0 = (double*)malloc(shift_to_my_node_count * sizeof(double));

            for(i_shift = 0; i_shift < shift_to_my_node_count; i_shift++){

                list_of_int[(4* i_shift + 0)] = shift_to_my_node[i_shift].c0;
                list_of_int[(4* i_shift + 1)] = shift_to_my_node[i_shift].node0;
                list_of_int[(4* i_shift + 2)] = shift_to_my_node[i_shift].c1;
                list_of_int[(4* i_shift + 3)] = shift_to_my_node[i_shift].node1;

                list_of_w0[i_shift] = shift_to_my_node[i_shift].w0;
            }

            PRF_CSEND_INT(node_zero, list_of_int, 4 * shift_to_my_node_count, myid);
            PRF_CSEND_REAL(node_zero, shift_to_my_node_cal_coords, 3 * shift_to_my_node_count, myid);
            PRF_CSEND_REAL(node_zero, list_of_w0, shift_to_my_node_count, myid);

            free(list_of_int);
            free(list_of_w0);
        }
    }

    // node-0 receives shifts and collects them into global list
    if(myid == 0){

        // get node_to_global_shift_count
        {
            global_inter_node_shift_count = shift_to_my_node_count; // node-0
            node_to_global_shift_count = (int*)malloc(compute_node_count * sizeof(int));
            node_to_global_shift_count[0] = shift_to_my_node_count;

            for(i_node = 1; i_node < compute_node_count; i_node++){

                PRF_CRECV_INT(i_node, &node_to_global_shift_count[i_node], 1, i_node);
                global_inter_node_shift_count += node_to_global_shift_count[i_node];
            }
        }

        // allocate global lists
        if(global_inter_node_shift_count > 0){

            // assume interpolation adds three new c2c shifts per existing shift (hence 4 x)
            global_inter_node_shift = (C2C_shift_type*)malloc((4 * global_inter_node_shift_count) * sizeof(C2C_shift_type));
            global_inter_node_shift_cal_coords = (double*)malloc((3 * global_inter_node_shift_count) * sizeof(double));
        }

        // fill node-0 shifts into global list
        {
            for(i_shift = 0; i_shift < node_to_global_shift_count[0]; i_shift++){

                shiftcpy(&global_inter_node_shift[i_shift], &shift_to_my_node[i_shift]);

                for(i_dim = 0; i_dim < 3; i_dim++){

                    global_inter_node_shift_cal_coords[(3 * i_shift + i_dim)] = shift_to_my_node_cal_coords[(3 * i_shift + i_dim)];
                }
            }

            index_in_global_list = node_to_global_shift_count[0];
        }

        // loop nodes, receive shifts and fill global list
        {

            for(i_node = 1; i_node < compute_node_count; i_node++){

                if(node_to_global_shift_count[i_node] <= 0) continue;

                list_of_int = (int*)malloc(4 * node_to_global_shift_count[i_node] * sizeof(int));

                PRF_CRECV_INT(i_node, list_of_int, 4 * node_to_global_shift_count[i_node], i_node);
                PRF_CRECV_REAL(i_node, &global_inter_node_shift_cal_coords[3 * index_in_global_list], 3 * node_to_global_shift_count[i_node], i_node);

                list_of_w0 = (double*)malloc(node_to_global_shift_count[i_node] * sizeof(double));

                PRF_CRECV_REAL(i_node, list_of_w0, node_to_global_shift_count[i_node], i_node);

                for(i_shift = 0; i_shift < node_to_global_shift_count[i_node]; i_shift++){

                    global_inter_node_shift[(index_in_global_list + i_shift)].c0 =     list_of_int[(4* i_shift + 0)];
                    global_inter_node_shift[(index_in_global_list + i_shift)].node0 =  list_of_int[(4* i_shift + 1)];
                    global_inter_node_shift[(index_in_global_list + i_shift)].c1 =     list_of_int[(4* i_shift + 2)];
                    global_inter_node_shift[(index_in_global_list + i_shift)].node1 =  list_of_int[(4* i_shift + 3)];

                    global_inter_node_shift[(index_in_global_list + i_shift)].w0 =     list_of_w0[i_shift];

                }

                free(list_of_int);
                free(list_of_w0);

                index_in_global_list += node_to_global_shift_count[i_node];
            }
        }
    }

    // node-0 sends interpolation requests to sending nodes
    if(myid == 0){

        // get global_to_node_shift_count list and allocate node-0 lists of shifts_from_my_node and shifts_from_my_node_cal_coords
        {
            global_to_node_shift_count = (int*)malloc(compute_node_count * sizeof(int));

            for(i_node = 0; i_node < compute_node_count; i_node++){

                global_to_node_shift_count[i_node] = 0;
            }

            for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                node0 = global_inter_node_shift[i_shift].node0;

                if((node0 < 0)||(node0 > node_last)){

                    report_error(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                                 "[%d] prep_interpolate_parallel_shifts: inter node shifts: node0 %d out of range",
                                 myid, node0);
                }
                else{

                    for(i_node = 0; i_node < compute_node_count; i_node++){

                        if(i_node == node0){

                            global_to_node_shift_count[i_node]++;
                        }
                    }
                }
            }

            shifts_from_my_node_count = global_to_node_shift_count[0];

            if(shifts_from_my_node_count > 0){

                shifts_from_my_node = (C2C_shift_type*)malloc((4 * shifts_from_my_node_count)* sizeof(C2C_shift_type));
                shifts_from_my_node_cal_coords = (double*)malloc(3 * shifts_from_my_node_count * sizeof(double));
            }
        }

        // generate new node-0 shifts
        {
            i_shift_from_my_node = 0;

            for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                if(global_inter_node_shift[i_shift].node0 == 0){

                    shiftcpy(&shifts_from_my_node[i_shift_from_my_node], &global_inter_node_shift[i_shift]);

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        shifts_from_my_node_cal_coords[3 * i_shift_from_my_node + i_dim] = global_inter_node_shift_cal_coords[(3 * i_shift + i_dim)];
                    }

                    i_shift_from_my_node++;
                }
            }
        }

        // generate new node>0 shifts and send them
        {
            for(i_node = 1; i_node < compute_node_count; i_node++){

                PRF_CSEND_INT(i_node, &global_to_node_shift_count[i_node], 1, myid);

                if(global_to_node_shift_count[i_node] <= 0) continue;

                list_of_int = (int*)malloc(4 * global_to_node_shift_count[i_node] * sizeof(int));
                list_of_double = (double*)malloc(3 * global_to_node_shift_count[i_node] * sizeof(double));
                list_of_w0 = (double*)malloc(global_to_node_shift_count[i_node] * sizeof(double));

                i_shift_from_my_node = 0;

                for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                    if(global_inter_node_shift[i_shift].node0 == i_node){

                        list_of_int[(4 * i_shift_from_my_node + 0)] = global_inter_node_shift[i_shift].c0;
                        list_of_int[(4 * i_shift_from_my_node + 1)] = global_inter_node_shift[i_shift].node0;
                        list_of_int[(4 * i_shift_from_my_node + 2)] = global_inter_node_shift[i_shift].c1;
                        list_of_int[(4 * i_shift_from_my_node + 3)] = global_inter_node_shift[i_shift].node1;

                        list_of_w0[i_shift_from_my_node] = global_inter_node_shift[i_shift].w0;

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            list_of_double[(3 * i_shift_from_my_node + i_dim)] = global_inter_node_shift_cal_coords[(3 * i_shift + i_dim)];
                        }

                        i_shift_from_my_node++;
                    }
                }

                PRF_CSEND_INT(i_node, list_of_int, 4 * global_to_node_shift_count[i_node], myid);
                PRF_CSEND_REAL(i_node, list_of_double, 3 * global_to_node_shift_count[i_node], myid);
                PRF_CSEND_REAL(i_node, list_of_w0, global_to_node_shift_count[i_node], myid);

                free(list_of_int);
                free(list_of_double);
                free(list_of_w0);
            }
        }
    }

    // nodes receive interpolation requests
    if(myid > 0){

        PRF_CRECV_INT(node_zero, &shifts_from_my_node_count, 1, node_zero);

        if(shifts_from_my_node_count > 0){

            shifts_from_my_node = (C2C_shift_type*)malloc((4 * shifts_from_my_node_count)* sizeof(C2C_shift_type));
            shifts_from_my_node_cal_coords = (double*)malloc(3 * shifts_from_my_node_count * sizeof(double));
            list_of_int = (int*)malloc(4 * shifts_from_my_node_count * sizeof(int));
            list_of_w0 = (double*)malloc(shifts_from_my_node_count * sizeof(double));

            PRF_CRECV_INT(node_zero, list_of_int, 4 * shifts_from_my_node_count, node_zero);
            PRF_CRECV_REAL(node_zero, shifts_from_my_node_cal_coords, 3 * shifts_from_my_node_count, node_zero);
            PRF_CRECV_REAL(node_zero, list_of_w0, shifts_from_my_node_count, node_zero);

            for(i_shift = 0; i_shift < shifts_from_my_node_count; i_shift++){

                shifts_from_my_node[i_shift].c0 =     list_of_int[(4* i_shift + 0)];
                shifts_from_my_node[i_shift].node0 =  list_of_int[(4* i_shift + 1)];
                shifts_from_my_node[i_shift].c1 =     list_of_int[(4* i_shift + 2)];
                shifts_from_my_node[i_shift].node1 =  list_of_int[(4* i_shift + 3)];
                shifts_from_my_node[i_shift].w0 =     list_of_w0[i_shift];
            }

            free(list_of_int);
            free(list_of_w0);
        }
    }

    // all nodes produce new shifts (if they receive inter-node primary shifts)
    if(shifts_from_my_node_count > 0){

        //make list 2D for function parameter
        int i;
        double **shift_coords = (double**)malloc(shifts_from_my_node_count * sizeof(double*));

        for(i=0; i<shifts_from_my_node_count; i++){

            shift_coords[i] = &shifts_from_my_node_cal_coords[3*i];
        }

        int number_of_new_shifts = shift_calibrate(rcfd,
                                                   i_layer,
                                                   i_phase,
                                                   shifts_from_my_node,
                                                   shift_coords,
                                                   shifts_from_my_node_count);

        if(number_of_new_shifts > 0){

            shifts_from_my_node_count += number_of_new_shifts;
        }

        free(shift_coords);
    }

    // nodes send new shifts to node-0
    if(myid > 0){

        PRF_CSEND_INT(node_zero, &shifts_from_my_node_count, 1, myid);

        if(shifts_from_my_node_count > 0){

            list_of_int = (int*)malloc(4 * shifts_from_my_node_count * sizeof(int));
            list_of_w0 = (double*)malloc(shifts_from_my_node_count * sizeof(double));

            for(i_shift = 0; i_shift < shifts_from_my_node_count; i_shift++){

                list_of_int[(4 * i_shift + 0)] = shifts_from_my_node[i_shift].c0;
                list_of_int[(4 * i_shift + 1)] = shifts_from_my_node[i_shift].node0;
                list_of_int[(4 * i_shift + 2)] = shifts_from_my_node[i_shift].c1;
                list_of_int[(4 * i_shift + 3)] = shifts_from_my_node[i_shift].node1;
                list_of_w0[i_shift] = shifts_from_my_node[i_shift].w0;
            }

            PRF_CSEND_INT(node_zero, list_of_int, 4 * shifts_from_my_node_count, myid);
            PRF_CSEND_REAL(node_zero, list_of_w0, shifts_from_my_node_count, myid);

            free(list_of_int);
            free(list_of_w0);
        }
    }

    // node-0 receives new shifts and collects them into new global list
    if(myid == 0){

        // node-0 fills global list
        for(i_shift = 0; i_shift < shifts_from_my_node_count; i_shift++){

            shiftcpy(&global_inter_node_shift[i_shift], &shifts_from_my_node[i_shift]);
        }

        index_in_global_list = shifts_from_my_node_count;
        node_to_global_shift_count[0] = shifts_from_my_node_count;

        // node-0 receives shifts and fills global list
        for(i_node = 1; i_node < compute_node_count; i_node++){

            PRF_CRECV_INT(i_node, &node_to_global_shift_count[i_node], 1, i_node);

            if(node_to_global_shift_count[i_node] <= 0) continue;

            list_of_int = (int*)malloc(4 * node_to_global_shift_count[i_node] * sizeof(int));
            list_of_w0 = (double*)malloc(node_to_global_shift_count[i_node] * sizeof(double));

            PRF_CRECV_INT(i_node, list_of_int, 4 * node_to_global_shift_count[i_node], i_node);
            PRF_CRECV_REAL(i_node, list_of_w0, node_to_global_shift_count[i_node], i_node);

            for(i_shift = 0; i_shift < node_to_global_shift_count[i_node]; i_shift++){

                global_inter_node_shift[(index_in_global_list + i_shift)].c0    = list_of_int[(4 * i_shift + 0)];
                global_inter_node_shift[(index_in_global_list + i_shift)].node0 = list_of_int[(4 * i_shift + 1)];
                global_inter_node_shift[(index_in_global_list + i_shift)].c1    = list_of_int[(4 * i_shift + 2)];
                global_inter_node_shift[(index_in_global_list + i_shift)].node1 = list_of_int[(4 * i_shift + 3)];
                global_inter_node_shift[(index_in_global_list + i_shift)].w0    = list_of_w0[i_shift];
            }

            index_in_global_list += node_to_global_shift_count[i_node];

            free(list_of_int);
            free(list_of_w0);
        }

        global_inter_node_shift_count = index_in_global_list;
    }

    // node-0 sends new shifts to nodes
    if(myid == 0){

        for(i_node = 0; i_node < compute_node_count; i_node++){

            global_to_node_shift_count[i_node] = 0;
        }

        for(i_node = 0; i_node < compute_node_count; i_node++){

            for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                if(global_inter_node_shift[i_shift].node1 == i_node)

                    global_to_node_shift_count[i_node]++;
            }
        }

        shift_to_my_node_count = global_to_node_shift_count[0];

        // generate new node-0 shifts
        {
            i_shift_to_my_node = 0;

            for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                if(global_inter_node_shift[i_shift].node1 == 0){

                    shiftcpy(&shift_to_my_node[i_shift_to_my_node], &global_inter_node_shift[i_shift]);

                    i_shift_to_my_node++;
                }
            }
        }

        // generate new node>0 shifts and send them
        {
            for(i_node = 1; i_node < compute_node_count; i_node++){

                PRF_CSEND_INT(i_node, &global_to_node_shift_count[i_node], 1, myid);

                if(global_to_node_shift_count[i_node] <= 0) continue;

                list_of_int = (int*)malloc(4 * global_to_node_shift_count[i_node] * sizeof(int));
                list_of_w0 = (double*)malloc(global_to_node_shift_count[i_node] * sizeof(double));

                i_shift_new = 0;

                for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                    if(global_inter_node_shift[i_shift].node1 == i_node){

                        list_of_int[(4 * i_shift_new + 0)] = global_inter_node_shift[i_shift].c0;
                        list_of_int[(4 * i_shift_new + 1)] = global_inter_node_shift[i_shift].node0;
                        list_of_int[(4 * i_shift_new + 2)] = global_inter_node_shift[i_shift].c1;
                        list_of_int[(4 * i_shift_new + 3)] = global_inter_node_shift[i_shift].node1;
                        list_of_w0[i_shift_new] = global_inter_node_shift[i_shift].w0;

                        i_shift_new++;
                    }
                }

                PRF_CSEND_INT(i_node, list_of_int, 4 * global_to_node_shift_count[i_node], myid);
                PRF_CSEND_REAL(i_node, list_of_w0, global_to_node_shift_count[i_node], myid);

                free(list_of_int);
                free(list_of_w0);
            }
        }
    }

    // nodes receive interpolation requests
    if(myid > 0){

        PRF_CRECV_INT(node_zero, &shift_to_my_node_count, 1, node_zero);

        if(shift_to_my_node_count > 0){

            list_of_int = (int*)malloc(4 * shift_to_my_node_count * sizeof(int));
            list_of_w0 = (double*)malloc(shift_to_my_node_count * sizeof(double));

            PRF_CRECV_INT(node_zero, list_of_int, 4 * shift_to_my_node_count, node_zero);
            PRF_CRECV_REAL(node_zero, list_of_w0, shift_to_my_node_count, node_zero);

            for(i_shift = 0; i_shift < shift_to_my_node_count; i_shift++){

                shift_to_my_node[i_shift].c0 =     list_of_int[(4* i_shift + 0)];
                shift_to_my_node[i_shift].node0 =  list_of_int[(4* i_shift + 1)];
                shift_to_my_node[i_shift].c1 =     list_of_int[(4* i_shift + 2)];
                shift_to_my_node[i_shift].node1 =  list_of_int[(4* i_shift + 3)];
                shift_to_my_node[i_shift].w0 =     list_of_w0[i_shift];
            }

            free(list_of_int);
            free(list_of_w0);
        }
    }

    {
        free(shift_to_my_node_cal_coords);
        free(shifts_from_my_node);
        free(shifts_from_my_node_cal_coords);

        if(myid == 0){

            free(node_to_global_shift_count);
            free(global_to_node_shift_count);
            free(global_inter_node_shift);
            free(global_inter_node_shift_cal_coords);
        }
    }

    *shift_to_me = shift_to_my_node;

    return shift_to_my_node_count;
#endif // RP_NODE
    return 0;
}

/**
 * @brief This function calculates the standard deviation from the cell-center positions
 *        of a number of shifts and returns the corresponding diffusivity of these shifts
 *
 * @param new_shifts        array of C2C shifts whose standard deviation of the origin points should be calculated
 * @param len_new_shifts    length of new_shifts array
 * @param timestep_size     used as a scaling parameter in the calculation of diffusivity
 * @param cell_centers      list of all cell_centers that are used to calculate the standard deviation.
 * @return the diffusivity of the given array of cell-to-cell shifts via their standard deviation
 */
double prep_get_interpolation_diffusivity(const C2C_shift_type *new_shifts, int len_new_shifts, double timestep_size, double **cell_centers)
{
    int i, i_dim;
    double diff = 0.0, n = 0.0;
    double avg_displ[3] = {0.0};

    // calc number of valid shifts and store in n
    for(i = 0; i < len_new_shifts; i++){

        if(new_shifts[i].w0 > 0.0){

            n++;
        }
    }

    //calc standard deviation of shift origins
    for(i_dim = 0; i_dim < 3; i_dim++){

        // calc average of shift origins
        for(i = 0; i < len_new_shifts; i++){

            if(new_shifts[i].w0 > 0.0){

                avg_displ[i_dim] += new_shifts[i].w0 * cell_centers[i][i_dim];
            }
        }

        // calc average deviation from average of shift origins
        for(i = 0; i < len_new_shifts; i++){

            if(new_shifts[i].w0 > 0.0){

                diff += new_shifts[i].w0 * (cell_centers[i][i_dim] - avg_displ[i_dim])
                                         * (cell_centers[i][i_dim] - avg_displ[i_dim]);
            }
        }
    }

    // return diffusivity
    if(n > 1)
        return (n / (n-1.0) * diff) / (2.0 * timestep_size);

    return 0;
}

/**
 * @brief count cross-partition shift cells and allocate and set outbound cell ids for each compute node
 *
 * @param rcfd          pointer to rCFD instance
 * @param requests      array obtaining number of outbound shift cells for each compute node ([i_node])
 * @param shifts        array of cross-partition cell-to-cell shifts
 * @param len_shifts    length of \p shifts array
 * @return pointer to an allocated 2d array containing outbound cell ids ([i_node][i_request])
 */
int **prep_malloc_outbound_cell_ids_per_node(rCFD_type *rcfd, int *requests, const C2C_shift_type *shifts, int len_shifts)
{
    int i_shift, j_shift, i_node, i_cell;
    int **outbound_cell_ids = (int**)malloc(compute_node_count * sizeof(int*));

    // get number of outbound requests for each node
    for(i_shift = 0; i_shift < len_shifts; i_shift++){

        if(shifts[i_shift].node0 == myid) continue;

        int is_duplicate = 0;

        for(j_shift = 0; j_shift < i_shift && !is_duplicate; j_shift++){

            if(shifts[i_shift].node0 == shifts[j_shift].node0 && shifts[i_shift].c0 == shifts[j_shift].c0){

                is_duplicate = 1;
            }
        }

        if(!is_duplicate){

            requests[shifts[i_shift].node0]++;
        }
    }

    // allocate space for storing cell_ids
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(requests[i_node] == 0){

            outbound_cell_ids[i_node] = NULL;
            continue;
        }

        outbound_cell_ids[i_node] = (int*)malloc(requests[i_node] * sizeof(int));

        for(i_cell = 0; i_cell < requests[i_node]; i_cell++){

            outbound_cell_ids[i_node][i_cell] = -1;
        }
    }

    // get requested cell_ids for each node
    for(i_shift = 0; i_shift < len_shifts; i_shift++){

        int first_free_slot = 0;

        while(outbound_cell_ids[shifts[i_shift].node0][first_free_slot] >= 0
              && outbound_cell_ids[shifts[i_shift].node0][first_free_slot] != shifts[i_shift].c0){

            first_free_slot++;
        }

        if(outbound_cell_ids[shifts[i_shift].node0][first_free_slot] < 0){ // reduntant: && first_free_slot < requests[shifts[i_shift].node0]){

            outbound_cell_ids[shifts[i_shift].node0][first_free_slot] = shifts[i_shift].c0;
        }
    }

    return outbound_cell_ids;
}

/**
 * @brief allocate space for storing inbound cell ids for each compute node according to \p requests array
 *
 * @param rcfd      pointer to rCFD instance
 * @param requests  array containing number of inbound shift cells for each compute node ([i_node])
 * @return pointer to an allocated 2d array to store inbound cell ids ([i_node][i_request])
 */
int **prep_malloc_inbound_cell_ids_per_node(rCFD_type *rcfd, const int *requests)
{
    int i_node;
    int **inbound_cell_ids = (int**)malloc(compute_node_count * sizeof(int*));

    // allocate space for storing cell_ids
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(requests[i_node] == 0){

            inbound_cell_ids[i_node] = NULL;
            continue;
        }

        inbound_cell_ids[i_node] = (int*)malloc(requests[i_node] * sizeof(int));
    }

    return inbound_cell_ids;
}

/**
 * @brief allocate space for storing a number of cell centers for each compute node as requested
 *
 * @param rcfd      pointer to rCFD instance
 * @param requests  array containing for each compute node the number of cell centers to allocate
 * @return a pointer to an allocated 3d array [i_node][i_cell][i_dim] for storing the requested number of cell centers
 */
double ***prep_malloc_cell_centers(rCFD_type *rcfd, const int *requests)
{
    int i_node;
    double ***cell_centers_per_node = (double***)malloc(compute_node_count * sizeof(double**));

    // allocate space for storing cell_centers
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(requests[i_node] == 0){

            cell_centers_per_node[i_node] = NULL;
            continue;
        }

        cell_centers_per_node[i_node] = malloc_r_2d(requests[i_node], 3);
    }

    return cell_centers_per_node;
}

/**
 * @brief allocate and set cell centers for cross-partition cell-to-cell shifts
 *
 * @param rcfd          pointer to rCFD instance
 * @param shifts        array of cross-partition cell-to-cell shifts
 * @param len_shifts    length of \p shifts array
 * @param local_cell_centers array of local cell centers
 * @return a pointer to an allocated 2d array [i_shift][i_dim] containing cell centers related to the given cell-to-cell shifts
 */
double **prep_malloc_cell_centers_parallel(rCFD_type *rcfd, const C2C_shift_type *shifts, int len_shifts, double **local_cell_centers)
{
    int i_node, i_shift, i_cell, i_dim;
#if defined(RCFD_STANDALONE)
    MPI_Request *requests = malloc(sizeof(MPI_Request)*2*compute_node_count);
#endif

    // set up the cell_centers to be returned to the caller
    double **cell_centers = NULL;

    if(len_shifts > 0){

        cell_centers = malloc_r_2d(len_shifts, 3);
    }

    // malloc and init requests_per_node
    int *inbound_requests_per_node = (int*)malloc(compute_node_count * sizeof(int));
    int *outbound_requests_per_node = (int*)malloc(compute_node_count * sizeof(int));

    for(i_node = 0; i_node < compute_node_count; i_node++){

        inbound_requests_per_node[i_node] = 0; //not necessary - overwritten by RECV
        outbound_requests_per_node[i_node] = 0;
    }

    // calculate the amount of outbound requests as well as the requested cell IDs for each node
    int     **outbound_cell_ids     = prep_malloc_outbound_cell_ids_per_node(rcfd, outbound_requests_per_node, shifts, len_shifts);
    double ***outbound_cell_centers = prep_malloc_cell_centers(rcfd, outbound_requests_per_node);

    // send amout of requests for cell_centers to each node
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(i_node == myid){
#if defined(RCFD_STANDALONE)
            requests[i_node] = MPI_REQUEST_NULL;
#endif
            continue;
        }

#if defined(RCFD_STANDALONE)
        PRF_ISEND_INT(i_node, &outbound_requests_per_node[i_node], 1, myid, &requests[i_node]);
#else
        PRF_ISEND_INT(i_node, &outbound_requests_per_node[i_node], 1, myid);
#endif
    }

    // receive amount of requests for cell_centers from each node
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(i_node == myid){
#if defined(RCFD_STANDALONE)
            requests[compute_node_count+i_node] = MPI_REQUEST_NULL;
#endif
            continue;
        }

#if defined(RCFD_STANDALONE)
        PRF_IRECV_INT(i_node, &inbound_requests_per_node[i_node], 1, i_node, &requests[compute_node_count+i_node]);
#else
        PRF_IRECV_INT(i_node, &inbound_requests_per_node[i_node], 1, i_node);
#endif
    }

#if defined(RCFD_STANDALONE)
    PRF_WAIT_ALL(2*compute_node_count, requests);
#else
    PRF_WAIT_ALL();
#endif

    // malloc space for the inbound cell_ids
    int     **inbound_cell_ids     = prep_malloc_inbound_cell_ids_per_node(rcfd, inbound_requests_per_node);
    double ***inbound_cell_centers = prep_malloc_cell_centers(rcfd, inbound_requests_per_node);

    // send outbound cell_ids
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(outbound_requests_per_node[i_node] == 0){
#if defined(RCFD_STANDALONE)
            requests[i_node] = MPI_REQUEST_NULL;
#endif
            continue;
        }

#if defined(RCFD_STANDALONE)
        PRF_ISEND_INT(i_node, &outbound_cell_ids[i_node][0], outbound_requests_per_node[i_node], myid, &requests[i_node]);
#else
        PRF_ISEND_INT(i_node, &outbound_cell_ids[i_node][0], outbound_requests_per_node[i_node], myid);
#endif
    }

    // receive inbound cell_ids
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(inbound_requests_per_node[i_node] == 0){
#if defined(RCFD_STANDALONE)
            requests[compute_node_count+i_node] = MPI_REQUEST_NULL;
#endif
            continue;
        }

#if defined(RCFD_STANDALONE)
        PRF_IRECV_INT(i_node, &inbound_cell_ids[i_node][0], inbound_requests_per_node[i_node], i_node, &requests[compute_node_count+i_node]);
#else
        PRF_IRECV_INT(i_node, &inbound_cell_ids[i_node][0], inbound_requests_per_node[i_node], i_node);
#endif
    }

#if defined(RCFD_STANDALONE)
    PRF_WAIT_ALL(2*compute_node_count, requests);
#else
    PRF_WAIT_ALL();
#endif

    // set up cell_centers for sending them by using the local list of cell centers
    for(i_node = 0; i_node < compute_node_count; i_node++){

        for(i_cell = 0; i_cell < inbound_requests_per_node[i_node]; i_cell++){

            for(i_dim = 0; i_dim < 3; i_dim++){

                inbound_cell_centers[i_node][i_cell][i_dim] = local_cell_centers[inbound_cell_ids[i_node][i_cell]][i_dim];
            }
        }
    }

    // send cell_centers to nodes
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(inbound_requests_per_node[i_node] == 0){
#if defined(RCFD_STANDALONE)
            requests[i_node] = MPI_REQUEST_NULL;
#endif
            continue;
        }

#if defined(RCFD_STANDALONE)
        PRF_ISEND_REAL(i_node, &inbound_cell_centers[i_node][0][0], inbound_requests_per_node[i_node] * 3, myid, &requests[i_node]);
#else
        PRF_ISEND_REAL(i_node, &inbound_cell_centers[i_node][0][0], inbound_requests_per_node[i_node] * 3, myid);
#endif
    }

    // receive cell_centers from nodes
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(outbound_requests_per_node[i_node] == 0){
#if defined(RCFD_STANDALONE)
            requests[compute_node_count+i_node] = MPI_REQUEST_NULL;
#endif
            continue;
        }

#if defined(RCFD_STANDALONE)
        PRF_IRECV_REAL(i_node, &outbound_cell_centers[i_node][0][0], outbound_requests_per_node[i_node] * 3, i_node, &requests[compute_node_count+i_node]);
#else
        PRF_IRECV_REAL(i_node, &outbound_cell_centers[i_node][0][0], outbound_requests_per_node[i_node] * 3, i_node);
#endif
    }

#if defined(RCFD_STANDALONE)
    PRF_WAIT_ALL(2*compute_node_count, requests);
#else
    PRF_WAIT_ALL();
#endif

    // store the cell centers from multiple nodes in a single list, whose entries contain the cell center of the corresponding i_shift
    for(i_node = 0; i_node < compute_node_count; i_node++){

        for(i_cell = 0; i_cell < outbound_requests_per_node[i_node]; i_cell++){

            for(i_shift = 0; i_shift < len_shifts; i_shift++){

                if(shifts[i_shift].c0 == outbound_cell_ids[i_node][i_cell] && shifts[i_shift].node0 == i_node){

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        cell_centers[i_shift][i_dim] = outbound_cell_centers[i_node][i_cell][i_dim];
                    }
                }
            }
        }
    }

    // store local cell centers in the new list as well
    for(i_shift = 0; i_shift < len_shifts; i_shift++){

        if(shifts[i_shift].node0 == myid){

            for(i_dim = 0; i_dim < 3; i_dim++){

                cell_centers[i_shift][i_dim] = local_cell_centers[shifts[i_shift].c0][i_dim];
            }
        }
    }

    // free everything that was allocated except cell_centers
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(outbound_requests_per_node[i_node] > 0){

            free(outbound_cell_ids[i_node]);
            free_r_2d(outbound_cell_centers[i_node]);
        }

        if(inbound_requests_per_node[i_node] > 0){

            free(inbound_cell_ids[i_node]);
            free_r_2d(inbound_cell_centers[i_node]);
        }
    }

    free(outbound_cell_ids);
    free(inbound_cell_ids);
    free(outbound_cell_centers);
    free(inbound_cell_centers);

    free(outbound_requests_per_node);
    free(inbound_requests_per_node);

#if defined(RCFD_STANDALONE)
    free(requests);
#endif

    return cell_centers;
}

/**
 * @brief set local diffusion field to diffusion stemming from interpolation
 *
 * @param local_diff    local diffusion array to be set
 * @param shifts        array of cell-to-cell shifts
 * @param len_shifts    length of \p shifts array
 * @param timestep_size global time step size
 * @param cell_centers  array of local cell centers if \p is_parallel is false, else array of external cell centers on other compute nodes related to cell-to-cell shifts
 * @param is_parallel   flag indicating if shifts are cross-partition
 */
void prep_set_local_diffusion_field(double *local_diff, const C2C_shift_type *shifts, int len_shifts, double timestep_size, double **cell_centers, int is_parallel)
{
    int i_shift_prim, i_shift, shifts_to_cell_found;
    int cells_found = 0;

    C2C_shift_type *shifts_to_cell = (C2C_shift_type*)malloc(4 * sizeof(C2C_shift_type));
    double **cell_centers_to_cell = (double**)malloc(4 * sizeof(double*));
    int *f_cell_ids;

    if(len_shifts > 0){

        f_cell_ids = (int*)malloc(len_shifts * sizeof(int));
    }
    else{

        f_cell_ids = NULL;
    }

    // make a separate list of cell_ids in order to set them to -1 when they have already been used for the diffusion calculation
    for(i_shift = 0; i_shift < len_shifts; i_shift++){

        f_cell_ids[i_shift] = shifts[i_shift].c1;
    }

    // iterate the list via i_shift_prim, find interpolation shifts via i_shift with the same ID as i_shift_prim, put them in a list, set them to -1
    i_shift_prim = 0;

    while(i_shift_prim < len_shifts){

        if(f_cell_ids[i_shift_prim] == -1){

            i_shift_prim++;
            continue;
        }

        i_shift = i_shift_prim + 1;

        shifts_to_cell[0] = shifts[i_shift_prim];

        if(is_parallel){

            cell_centers_to_cell[0] = cell_centers[i_shift_prim];
        }
        else{

            cell_centers_to_cell[0] = cell_centers[shifts[i_shift_prim].c0];
        }

        shifts_to_cell_found = 1;
        f_cell_ids[i_shift_prim] = -1;

        while(i_shift < len_shifts && shifts_to_cell_found < 4){

            if(f_cell_ids[i_shift] == shifts[i_shift_prim].c1){

                shifts_to_cell[shifts_to_cell_found] = shifts[i_shift];

                if(is_parallel){

                    cell_centers_to_cell[shifts_to_cell_found] = cell_centers[i_shift];
                }
                else{

                    cell_centers_to_cell[shifts_to_cell_found] = cell_centers[shifts[i_shift].c0];
                }

                shifts_to_cell_found++;
                f_cell_ids[i_shift] = -1;
            }

            i_shift++;
        }

        local_diff[shifts[i_shift_prim].c1] = prep_get_interpolation_diffusivity(shifts_to_cell,
                                                                                 shifts_to_cell_found,
                                                                                 timestep_size,
                                                                                 cell_centers_to_cell);

        i_shift_prim++;
        cells_found++;
    }

    free(shifts_to_cell);
    free(cell_centers_to_cell);
}

/**
 * @brief Generate additional cell-to-cell shifts via interpolation for more
 *        accurate shift patterns.
 *
 * @param rcfd  pointer to rCFD instance
 * @retval -1 Error
 * @retval 0 OK
 */
int prep_interpolate_shifts(rCFD_type *rcfd)
{
#if RP_NODE

    /* known limitations:
        ->  single layer
    */

    // interpolation requires displacement fields
    if(rcfd->Solver_Dict->shifts_from_displacement_fields_on && rcfd->Solver_Dict->interpolation_on){

        int     i_dim, i_phase, i_shift;
        int     i_layer = rcfd->Solver->current_layer;
        int     i_per_node_shift;
        int     node0, node1, c1;
        int     number_of_shifts_wo_calibration, number_of_per_node_shifts, shift_to_my_node_count = 0;
        double  **per_node_shift_cal_coord = NULL;
        C2C_shift_type  *per_node_shift = NULL, *shift_to_my_node = NULL;

        // generate interpolation C2C shifts for all phases
        {
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                // propagate information to get initial displacement pattern (only intra-process)
                prep_test_displacement(rcfd, i_phase, 0);

                // create new c2c shifts by interpolation
                {
                    // initializations, allocation of per_node_shift(_cal_coords)
                    {
                        number_of_shifts_wo_calibration = rcfd->Tracer->monitor_counter[i_phase];

                        i_per_node_shift = 0;

                        for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                            node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                            node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                            if(node0 == node1){

                                i_per_node_shift++;
                            }
                        }

                        number_of_per_node_shifts = i_per_node_shift;

                        if(number_of_per_node_shifts > 0){

                            // x 4 because of new interpolation shifts
                            per_node_shift = (C2C_shift_type*)malloc(4 * number_of_per_node_shifts * sizeof(C2C_shift_type));

                            // x 3 because of 3-dim coords
                            per_node_shift_cal_coord = malloc_r_2d(number_of_per_node_shifts, 3);
                        }
                    }

                    // consider per_node tracers (intra-process)
                    {
                        // fill per_node_shifts(_cal_coords)
                        {
                            i_per_node_shift = 0;

                            for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                                node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                                node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                                if(node0 == node1){

                                    shiftcpy(&per_node_shift[i_per_node_shift], &rcfd->Tracer->shifts[i_phase][i_shift]);

                                    c1 = per_node_shift[i_per_node_shift].c1;

                                    for(i_dim = 0; i_dim < 3; i_dim++){

                                        per_node_shift_cal_coord[i_per_node_shift][i_dim] = _C(i_layer).cfd_displ[i_phase][c1][i_dim];    // real-world coord.
                                    }

                                    i_per_node_shift++;
                                }
                            }
                        }

                        // add new tracers by interpolation
                        if(number_of_per_node_shifts > 0){

                            int number_of_new_shifts = shift_calibrate(rcfd,
                                                                       i_layer,
                                                                       i_phase,
                                                                       per_node_shift,
                                                                       per_node_shift_cal_coord,
                                                                       number_of_per_node_shifts);

                            if(number_of_new_shifts > 0){

                                number_of_per_node_shifts += number_of_new_shifts;
                            }
                        }
                    }

                    // consider inter-process shifts
                    if(rcfd->Calibration_Dict->calibration_parallel_on){

                         shift_to_my_node_count = prep_interpolate_parallel_shifts(rcfd, i_layer, i_phase, &shift_to_my_node);
                    }

                    // refill rcfd->Tracer->shifts[i_phase] with per_node_shift and shift_to_my_node
                    {
                        for(i_shift = 0; i_shift < number_of_per_node_shifts; i_shift++){

                            shiftcpy(&rcfd->Tracer->shifts[i_phase][i_shift], &per_node_shift[i_shift]);
                        }

                        if(rcfd->Calibration_Dict->calibration_parallel_on){

                            for(i_shift = 0; i_shift < shift_to_my_node_count; i_shift++){

                                shiftcpy(&rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)], &shift_to_my_node[i_shift]);
                            }
                        }

                        rcfd->Tracer->monitor_counter[i_phase] = number_of_per_node_shifts + shift_to_my_node_count;
                    }

                    // free local vars
                    {
                        free(per_node_shift);
                        per_node_shift = NULL;

                        free_r_2d(per_node_shift_cal_coord);
                        per_node_shift_cal_coord = NULL;

                        free(shift_to_my_node);
                        shift_to_my_node = NULL;
                    }
                }

                // propagate information to get final displacement pattern (only intra-process)
                prep_test_displacement(rcfd, i_phase, 1);

                if(rcfd->Solver_Dict->local_diff_on){

                    // clear diffusion array
                    memset(&_C(i_layer).local_diff[0][0][0], 0, sizeof(double) * 1 * rcfd->Solver_Dict->number_of_phases * _CELL_DICT(i_layer).number_of_cells);

                    prep_set_local_diffusion_field(_C(i_layer).local_diff[0][i_phase],
                                                    rcfd->Tracer->shifts[i_phase],
                                                    number_of_per_node_shifts,
                                                    rcfd->Solver_Dict->global_time_step,
                                                    _C(i_layer).x,
                                                    0);

                    double **cell_centers_parallel = prep_malloc_cell_centers_parallel(rcfd,
                                                                                        &(rcfd->Tracer->shifts[i_phase][number_of_per_node_shifts]),
                                                                                        shift_to_my_node_count,
                                                                                        _C(i_layer).x);

                    // no need to set a diffusion field or free cell_centers_parallel if there are no parallel shifts
                    // (but the allocation process above uses parallel communication, so it always needs to happen)
                    if(shift_to_my_node_count > 0){

                        prep_set_local_diffusion_field(_C(i_layer).local_diff[0][i_phase],
                                                        &(rcfd->Tracer->shifts[i_phase][number_of_per_node_shifts]),
                                                        shift_to_my_node_count,
                                                        rcfd->Solver_Dict->global_time_step,
                                                        cell_centers_parallel,
                                                        1);
                    }

                    free_r_2d(cell_centers_parallel);
                    cell_centers_parallel = NULL;
                }
            }
        }
    }
    else{

        if (myid == 0){

            report_error(rcfd, RCFD_REPORT_CATEGORY_CREATE_SHIFT,
                         "prep_interpolate_shifts: interpolation %s",
                         (rcfd->Solver_Dict->interpolation_on) ? "requires displacement fields" : "is turned off");
        }

        return -1;
    }
#endif // RP_NODE

    return 0;
}

/**
 * @brief write the recurrence matrix, recurrence path and recurrence path
 *        differences to files
 *
 * @param rcfd  pointer to rCFD instance
 * @retval -1 Error
 * @retval 0 OK
 */
int prep_write_recurrence(rCFD_type *rcfd)
{
#if RP_NODE
    double  **Norm_Database;
    int     i_state, i_norm, i_cell, i_tmp, i_layer = 0;
    FILE    *f_in = NULL;
#endif // RP_NODE

    int     i_frame = 0, i_frame2 = 0, i_island;
    int     number_of_jumps;
    double  norm, diff;
    char    file_name[80];
    int success = 0;

#if RP_HOST
    FILE    *f_out = NULL;
    double  **Rec_matrix = NULL;
    int     *Rec_jump = NULL;
    double  *Rec_jump_diff = NULL;

#ifdef RCFD_STANDALONE
    if(myid == 0)
#endif
    {
        Rec_matrix      = malloc_r_2d(rcfd->Solver_Dict->number_of_frames, rcfd->Solver_Dict->number_of_frames);
        Rec_jump        = malloc(sizeof(int) * rcfd->Solver_Dict->number_of_frames);
        Rec_jump_diff   = malloc(sizeof(double) * rcfd->Solver_Dict->number_of_frames);
    }
#endif // RP_HOST

    /* read Norms */
    {
#if RP_NODE

        Norm_Database = malloc_r_2d(rcfd->Solver_Dict->number_of_frames, rcfd->Norms->number_of_norms);

        i_state = rcfd->Solver->current_state;

        sprintf(file_name,"%s_%d_%d", rcfd->File_Dict->Norm_filename, i_state, myid);

        f_in = fopen(file_name,"r");

        if(f_in == NULL){

            report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_RECURRENCE,
                         "[%d] prep_write_recurrence: failed to open: '%s'.",
                         myid, file_name);
            success = -1;
        }
        else{

            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                fscanf(f_in, "%d \n", &i_tmp);

                for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                    fscanf(f_in, "%le \n", &Norm_Database[i_frame][i_norm]);
                }
            }

            fclose(f_in);
        }

        success = PRF_GILOW1(success);
#endif // RP_NODE
    }

    node_to_host_int_1(success);
    if(success < 0)
        return success;

    number_of_jumps = 0;

    for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

        /* calc Rec_Matrix */
        {
#if RP_NODE
            double  mean_norm, sum_of_all_norms = 0.0;

            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                    sum_of_all_norms += Norm_Database[i_frame][i_norm];
                }
            }

            mean_norm = PRF_GRSUM1(sum_of_all_norms) /
                (double) PRF_GISUM1(rcfd->Norms->number_of_norms) /
                (double) rcfd->Solver_Dict->number_of_frames;
#endif // RP_NODE

            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                for(i_frame2 = 0; i_frame2 < rcfd->Solver_Dict->number_of_frames; i_frame2++){
#if RP_NODE
                    norm = 0.0;

                    for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                        i_cell = i_norm * rcfd->Norm_Dict->coarse_graining;

                        if( _C(i_layer).island_id[i_cell] == i_island){

                            diff = fabs(Norm_Database[i_frame][i_norm] - Norm_Database[i_frame2][i_norm]);

                            if(rcfd->Norm_Dict->larger_than_mean_norm_only){

                                if(diff > mean_norm){

                                    norm += diff;
                                }
                            }
                            else{

                                norm += diff;
                            }
                        }
                    }

                    norm = PRF_GRSUM1(norm);
#endif // RP_NODE

                    node_to_host_real_1(norm);

#if RP_HOST
#ifdef RCFD_STANDALONE
                    if(myid == 0)
#endif
                    {
                        Rec_matrix[i_frame][i_frame2] = norm;
                        Rec_matrix[i_frame2][i_frame] = norm;
                    }
#endif // RP_HOST
                }
            }
        }

        /* calc jumps */
#ifdef RCFD_STANDALONE
        if(myid == 0)
#endif
        {
#if RP_HOST
            switch (rcfd->Rec_Dict->format){

                case RCFD_REC_QUARTER_JUMPS:
                {
                    int N1_4=(int)floor((double)rcfd->Solver_Dict->number_of_frames/4.);
                    int N2_4=(int)floor((double)rcfd->Solver_Dict->number_of_frames/2.);
                    int N3_4=(int)floor((double)rcfd->Solver_Dict->number_of_frames*3./4.);

                    int j_frame, j_frame_min = 0;

                    for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                        diff = 1e10; /* something large */

                        if(i_frame <= N1_4){

                            for(j_frame = N2_4; j_frame < N3_4; j_frame++){

                                if(Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];
                                    j_frame_min = j_frame;
                                }
                            }
                        }
                        else if(i_frame <= N2_4){

                            for(j_frame = N3_4; j_frame < rcfd->Solver_Dict->number_of_frames; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];
                                    j_frame_min = j_frame;
                                }
                            }
                        }
                        else if(i_frame <= N3_4){

                            for(j_frame = 0; j_frame < N1_4; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];
                                    j_frame_min = j_frame;
                                }
                            }
                        }
                        else{

                            for(j_frame = N1_4; j_frame < N2_4; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];
                                    j_frame_min = j_frame;
                                }
                            }
                        }

                        Rec_jump[i_frame] = j_frame_min;
                        Rec_jump_diff[i_frame] = diff;
                    }

                    break;
                }
                case RCFD_REC_OFF_DIAGONAL_BAND:
                {
                    int j_frame, j_frame_min = 0;

                    for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                        diff = 1e10;

                        if(i_frame > rcfd->Rec_Dict->off_diagonal_band_width){

                            for(j_frame = 0; j_frame < (i_frame - rcfd->Rec_Dict->off_diagonal_band_width); j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];
                                    j_frame_min = j_frame;
                                }
                            }
                        }

                        if(i_frame < (rcfd->Solver_Dict->number_of_frames - rcfd->Rec_Dict->off_diagonal_band_width)){

                            for(j_frame = (i_frame + rcfd->Rec_Dict->off_diagonal_band_width); j_frame < rcfd->Solver_Dict->number_of_frames; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];
                                    j_frame_min = j_frame;
                                }
                            }
                        }

                        Rec_jump[i_frame] = j_frame_min;
                        Rec_jump_diff[i_frame] = diff;
                    }

                    break;
                }
                case RCFD_REC_REPLAY:
                {
                    for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                        if(i_frame < (rcfd->Solver_Dict->number_of_frames - 1)){

                            Rec_jump[i_frame] = i_frame + 1;
                            Rec_jump_diff[i_frame] = Rec_matrix[i_frame][(i_frame + 1)];
                        }
                        else{

                            Rec_jump[i_frame] = 0;
                            Rec_jump_diff[i_frame] = Rec_matrix[i_frame][0];
                        }
                    }
                    break;
                }
            }
#endif // RP_HOST
        }

        /* write matrix, jumps */
#ifdef RCFD_STANDALONE
        if(myid == 0)
#endif
        {
#if RP_HOST
            /* Rec Matrix */
            {
                sprintf(file_name, "%s_%d_%d_%d", rcfd->File_Dict->Matrix_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_RECURRENCE,
                                 "prep_write_recurrence: failed to open: '%s'.", file_name);
                    success = -1;
                    break;
                }

                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    for(i_frame2 = 0; i_frame2 < rcfd->Solver_Dict->number_of_frames; i_frame2++){

                        fprintf(f_out, "%e ", Rec_matrix[i_frame][i_frame2]);
                    }

                    fprintf(f_out, "\n");
                }

                report_info0(rcfd, RCFD_REPORT_CATEGORY_WRITE_RECURRENCE,
                             "prep_write_recurrence: wrote %dx%d recurrence matrix to '%s'",
                             i_frame, i_frame2, file_name);
                fclose(f_out);
            }

            /* Rec Path */
            {
                sprintf(file_name, "%s_%d_%d_%d", rcfd->File_Dict->Jump_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_RECURRENCE, "prep_write_recurrence: failed to open: '%s'.", file_name);
                    success = -1;
                    break;
                }

                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    fprintf(f_out, "%d \n", Rec_jump[i_frame]);
                }

                report_info0(rcfd, RCFD_REPORT_CATEGORY_WRITE_RECURRENCE, "prep_write_recurrence: wrote %d path entries to '%s'", i_frame, file_name);
                fclose(f_out);

                ++number_of_jumps;
            }

            /* Rec Path Diff */
            {
                sprintf(file_name, "%s_diff_%d_%d_%d", rcfd->File_Dict->Jump_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_RECURRENCE, "prep_write_recurrence: failed to open: '%s'.", file_name);
                    success = -1;
                    break;
                }

                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    fprintf(f_out, "%e \n", Rec_jump_diff[i_frame]);
                }

                report_info0(rcfd, RCFD_REPORT_CATEGORY_WRITE_RECURRENCE, "prep_write_recurrence: wrote %d path diff entries to '%s'", i_frame, file_name);
                fclose(f_out);
            }
#endif // RP_HOST
        }
    }

    host_to_node_int_1(success);

    /* free local vars */
    {
#if RP_NODE
        free_r_2d(Norm_Database);
#endif // RP_NODE

#if RP_HOST
        free_r_2d(Rec_matrix);
        free(Rec_jump);
        free(Rec_jump_diff);
#endif
    }

    report_info0(rcfd, RCFD_REPORT_CATEGORY_WRITE_RECURRENCE, "prep_write_recurrence: wrote %d jump vector(s)", number_of_jumps);

    return success;
}

/**
 * @brief set the norms, vof, local diffusion and user-defined recurrence fields for the current frame
 * @param rcfd  pointer to rCFD instance
 * @param norm  array of cell norms; may be NULL if set directly or via user defined function
 * @param vof   vof field for each phase ([i_cell][i_phase]); may be NULL in case of single-phase or if set directly
 * @param local_diffusion  local diffusion field ([i_phase][i_cell]); may be NULL if local diffusion is turned off or if set directly
 * @retval -1 Error
 * @retval 0 OK
 */
int prep_set_fields(rCFD_type *rcfd, double *norm, double **vof, double **local_diffusion)
{
#if RP_NODE
    int i_cell, i_phase, i_layer = 0;

    if(rcfd->Norm_Dict->format == RCFD_NORM_DEFAULT){

        if(norm){

            memcpy(rcfd->Norms->norm, norm, sizeof(double) * rcfd->Norms->number_of_norms);
        }
    }
    else{ // RCFD_NORM_USER

        rcfd->rCFD_UDF->_user_set_norm(rcfd);
    }

    if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof)){

        if(vof){

            // must not assume that input array is contiguous memory so loop instead of memcpy
            for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; ++i_cell){

                for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; ++i_phase){

                    _C(i_layer).vof[0][i_cell][i_phase] = vof[i_cell][i_phase];
                }
            }
        }
    }

    if(rcfd->Solver_Dict->local_diff_on){

        if(local_diffusion){

            // must not assume that input array is contiguous memory so loop instead of memcpy
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; ++i_phase){

                for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; ++i_cell){

                    _C(i_layer).local_diff[0][i_phase][i_cell] = local_diffusion[i_phase][i_cell];
                }
            }
        }
    }

    rcfd->rCFD_UDF->_user_set_rec_vars(rcfd, 0);

#endif // RP_NODE

    return 0;
}

/**
 * @brief write a database entry for the norms of the current frame
 * @param rcfd  pointer to rCFD instance
 * @retval -1 Error
 * @retval 0 OK
 */
int prep_write_norm(rCFD_type *rcfd)
{
#if RP_NODE
    int i_norm;
    int i_layer = 0;
    int i_state = rcfd->Solver->current_state;
    int total_number_of_norms;
    int int_cell_count = rcfd_get_int_cell_count(rcfd, i_layer);
    int norm_count = int_cell_count;
    char file_name[80];
    FILE *f_out = NULL;

    sprintf(file_name,"%s_%d_%d", rcfd->File_Dict->Norm_filename, i_state, myid);

    f_out = fopen(file_name, (rcfd->Norms->frame_counter == 0) ? "w" : "a");

    if(f_out == NULL){

        report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_FIELDS, "[%d] prep_write_norm: failed to open file %s", myid, file_name);
        return -1;
    }

    fprintf(f_out, "%d \n", norm_count);

    for(i_norm = 0; i_norm < norm_count; i_norm++){

        fprintf(f_out,"%e \n", rcfd->Norms->norm[i_norm]);
    }

    fclose(f_out);

    total_number_of_norms = PRF_GISUM1(norm_count);

    report_info0(rcfd, RCFD_REPORT_CATEGORY_WRITE_FIELDS, "prep_write_norm: wrote norm frame # %d with %d values", rcfd->Norms->frame_counter, total_number_of_norms);

#endif // RP_NODE

    return 0;
}

/**
 * @brief write a database entry for the vof field(s) of the current frame
 * @param rcfd  pointer to rCFD instance
 * @retval -1 Error
 * @retval 0 OK
 */
int prep_write_vof(rCFD_type *rcfd)
{
#if RP_NODE
    if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof)){

        int i_phase, i_cell;
        int i_layer = 0;
        int int_cell_count = rcfd_get_int_cell_count(rcfd, i_layer);
        int total_number_of_cells;
        int i_state = rcfd->Solver->current_state;
        char file_name[80];
        FILE *f_out = NULL;

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            sprintf(file_name, "%s_%d_%d_%d", rcfd->File_Dict->vof_filename, i_state, i_phase, myid);

            f_out = fopen(file_name, (rcfd->Norms->frame_counter == 0) ? "w" : "a");

            if(f_out == NULL){

                report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_FIELDS,
                             "[%d] prep_write_vof: failed to open file %s", myid, file_name);
                return -1;
            }

            fprintf(f_out,"%d \n", _CELL_DICT(i_layer).number_of_cells);

            for(i_cell = 0; i_cell < int_cell_count; i_cell++){

                fprintf(f_out,"%e \n", _C(i_layer).vof[0][i_cell][i_phase]);
            }

            fclose(f_out);

            total_number_of_cells = PRF_GISUM1(int_cell_count);

            report_info0(rcfd, RCFD_REPORT_CATEGORY_WRITE_FIELDS,
                         "prep_write_vof: wrote vof frame # %d of phase %d with %d values",
                         rcfd->Norms->frame_counter, i_phase, total_number_of_cells);
        }
    }
#endif // RP_NODE

    return 0;
}

/**
 * @brief write a database entry for the local diffusion field of the current frame
 * @param rcfd  pointer to rCFD instance
 * @retval -1 Error
 * @retval 0 OK
 */
int prep_write_local_diffusion(rCFD_type *rcfd)
{
#if RP_NODE
    if(rcfd->Solver_Dict->local_diff_on){

        int i_phase, i_cell;
        int total_number_of_cells;
        int i_layer = 0;
        int int_cell_count = rcfd_get_int_cell_count(rcfd, i_layer);
        int i_state = rcfd->Solver->current_state;
        char file_name[80];
        FILE *f_out = NULL;

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            sprintf(file_name,"%s_%d_%d_%d", rcfd->File_Dict->local_diff_filename, i_state, i_phase, myid);

            f_out = fopen(file_name, (rcfd->Norms->frame_counter == 0) ? "w" : "a");

            if(f_out == NULL){

                report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_FIELDS,
                             "[%d] prep_write_local_diffusion: failed to open file %s", myid, file_name);
                return -1;
            }

            fprintf(f_out, "%d \n", int_cell_count);

            for(i_cell = 0; i_cell < int_cell_count; i_cell++){

                    fprintf(f_out, "%e \n", _C(i_layer).local_diff[0][i_phase][i_cell]);
            }

            fclose(f_out);

            total_number_of_cells = PRF_GISUM1(int_cell_count);

            report_info0(rcfd, RCFD_REPORT_CATEGORY_WRITE_FIELDS,
                         "prep_write_local_diffusion: wrote local_diff frame # %d of phase %d with %d values (incl. corona cells)",
                         rcfd->Norms->frame_counter, i_phase, total_number_of_cells);
        }
    }
#endif // RP_NODE

    return 0;
}

/**
 * @brief write a database entry for the user-defined recurrence field(s) of the current frame
 * @param rcfd  pointer to rCFD instance
 * @retval -1 Error
 * @retval 0 OK
 */
int prep_write_rec_user(rCFD_type *rcfd)
{
#if RP_NODE
    int i_layer = 0;
    int int_cell_count = rcfd_get_int_cell_count(rcfd, i_layer);

    if(_CELL_DICT(i_layer).number_of_rec_user_vars > 0){

        int i_rec_user, i_cell;
        int i_state = rcfd->Solver->current_state;
        char file_name[80];
        FILE *f_out = NULL;

        sprintf(file_name, "%s_%d_%d", rcfd->File_Dict->rec_user_filename, i_state, myid);

        f_out = fopen(file_name, (rcfd->Norms->frame_counter == 0) ? "w" : "a");

        if(f_out == NULL){

            report_error(rcfd, RCFD_REPORT_CATEGORY_WRITE_FIELDS,
                         "[%d] prep_write_rec_user: failed to open file %s", myid, file_name);
            return -1;
        }

        fprintf(f_out, "%d \n", int_cell_count);

        for(i_cell = 0; i_cell < int_cell_count; i_cell++){

            for(i_rec_user = 0; i_rec_user < _CELL_DICT(i_layer).number_of_rec_user_vars; i_rec_user++){

                 fprintf(f_out, "%e ", _C(i_layer).rec_user[0][i_cell][i_rec_user]);
             }

            fprintf(f_out, "\n");
        }

        fclose(f_out);

        report_info0(rcfd, RCFD_REPORT_CATEGORY_WRITE_FIELDS,
                     "prep_write_rec_user: frame # %d written", rcfd->Norms->frame_counter);
    }
#endif // RP_NODE

    return 0;
}

/**
 * @brief write a database entry for norms, vof, local diffusion and user-defined recurrence fields of the current frame
 * @param rcfd  pointer to rCFD instance
 * @retval -1 Error
 * @retval 0 OK
 */
int prep_write_fields(rCFD_type *rcfd)
{
    int success = 0;

#if RP_NODE

    success |= prep_write_norm(rcfd);
    success |= prep_write_vof(rcfd);
    success |= prep_write_local_diffusion(rcfd);
    success |= prep_write_rec_user(rcfd);

    rcfd->Norms->frame_counter++;

#endif // RP_NODE

    return success;
}


#endif // RCFD_PREPARE_H
