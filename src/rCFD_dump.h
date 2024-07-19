/******************************************************************************
 * @internal
 * @file        rCFD_dump.h
 * @copyright   (C) 2024-
 *              Particulate Flow Modelling,
 *              Johannes Kepler University, Linz, Austria
 * @website     www.particulate-flow.at
 * @authors     Daniel Queteschiner
 *****************************************************************************/

#ifndef RCFD_DUMP_H
#define RCFD_DUMP_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "rCFD_types.h"
#include "rCFD_macros.h"

//#define UNSTRUCTURED_GRID_VTK // enable to use unstructured grid also if no nodes are defined

/**
 * @brief Write the VTK file header, dataset type, simulation time and timestep to the given file
 * @param fout              pointer to open dump file
 * @param dataset           type of data set (UNSTRUCTURED_GRID or POLYDATA)
 * @param simulation_time   time simulated so far
 * @param simulation_cycle  time steps simulated so far
 */
void dump_vtk_header(FILE *fout, const char *dataset, double simulation_time, int simulation_cycle)
{
#if RP_NODE
    time_t current_time = time(NULL);
    fprintf(fout, "# vtk DataFile Version 3.0\n");
    fprintf(fout, "rCFD data generated on %s", ctime(&current_time));
    fprintf(fout, "ASCII\n");
    fprintf(fout, "DATASET %s\n", dataset);
    // VisIt convention to store time information in legacy vtk files
    fprintf(fout, "FIELD FieldData 2\n");
    fprintf(fout, "TIME 1 1 double\n");
    fprintf(fout, "%f\n", simulation_time);
    fprintf(fout, "CYCLE 1 1 int\n");
    fprintf(fout, "%d\n", simulation_cycle);
#endif
}

/**
 * @brief Write the header for the current (legacy) VTK dump files
 * @param rcfd  pointer to rCFD instance
 * @param fout  pointer to open dump file
 */
void dump_vtk_header_multi(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i_layer = rcfd->Solver->current_layer;
    int n_nodes = _NODE_DICT(i_layer).number_of_nodes;

    {
#ifdef UNSTRUCTURED_GRID_VTK
        dump_vtk_header(fout, "UNSTRUCTURED_GRID", rcfd->Solver->global_time, rcfd->Solver->global_run_counter);
#else
        if(n_nodes > 0){
            dump_vtk_header(fout, "UNSTRUCTURED_GRID", rcfd->Solver->global_time, rcfd->Solver->global_run_counter);
        }
        else{
            dump_vtk_header(fout, "POLYDATA", rcfd->Solver->global_time, rcfd->Solver->global_run_counter);
        }
#endif
    }
#endif
}

/**
 * @brief Write the header for the current (legacy) VTK dump file
 * @param rcfd  pointer to rCFD instance
 * @param fout  pointer to open dump file on node 0
 */
void dump_vtk_header0(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i_layer = rcfd->Solver->current_layer;
    int n_nodes = PRF_GISUM1(_NODE_DICT(i_layer).number_of_nodes);

    if(myid == 0 && fout){
#ifdef UNSTRUCTURED_GRID_VTK
        dump_vtk_header(fout, "UNSTRUCTURED_GRID", rcfd->Solver->global_time, rcfd->Solver->global_run_counter);
#else
        if(n_nodes > 0){
            dump_vtk_header(fout, "UNSTRUCTURED_GRID", rcfd->Solver->global_time, rcfd->Solver->global_run_counter);
        }
        else{
            dump_vtk_header(fout, "POLYDATA", rcfd->Solver->global_time, rcfd->Solver->global_run_counter);
        }
#endif
    }
#endif
}

/**
 * @brief Write geometry points to the given file (3 points per line)
 * @param fout              pointer to open dump file
 * @param x                 array of point coordinates
 * @param n_points  total   number of points to write
 * @param n_points_carry    number of points to fill up previous line
 */
void dump_vtk_topo_points(FILE *fout, double **x, int n_points, int n_points_carry)
{
    int i, i_point = 0, i_triple;

    // fill up last line from prev process if necessary
    if(n_points_carry > 0){
        for(i_point = 0; i_point < n_points_carry && i_point < n_points; ++i_point){
            fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
        }
        fprintf(fout, "\n");
    }
    // write 3 points per line (i.e. 9 values)
    // cell nodes if cell types are available, else cell centers
    for(i_triple = 0; i_triple < (n_points-n_points_carry)/3; ++i_triple){
        for(i = 0; i < 3; ++i){
            i_point = i_triple * 3 + i + n_points_carry;
            fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
        }
        fprintf(fout, "\n");
    }
    // write remaining points
    for(++i_point; i_point < n_points; ++i_point){
        fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
    }
}

/**
 * @brief Write cell definitions to the given file
 * @param fout              pointer to open dump file
 * @param nodes             array of node indices for each cell
 * @param nodes_per_cell    array of node count for each cell
 * @param n_cells           total number of cells
 * @param point_offset      offset to be added to the given node indices
 */
void dump_vtk_topo_cells(FILE *fout, int **nodes, int *nodes_per_cell, int n_cells, int point_offset)
{
    int i_cell, i_node;

    for(i_cell = 0; i_cell < n_cells; ++i_cell){

        int n_nodes = nodes_per_cell[i_cell];

        fprintf(fout, "%d ", n_nodes);
        for(i_node = 0; i_node < n_nodes; ++i_node){
            fprintf(fout, "%d ", nodes[i_cell][i_node] + point_offset);
        }
        fprintf(fout, "\n");
    }
}

/**
 * @brief Write the topology information for the current VTK dump file
 * @param rcfd  pointer to rCFD instance
 * @param fout  pointer to open dump file
 */
void dump_vtk_topo_multi(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i_layer = rcfd->Solver->current_layer;
    int i_cell = 0;
    int n_local_cells = _CELL_DICT(i_layer).number_of_int_cells;
    int n_local_nodes = _NODE_DICT(i_layer).number_of_nodes;
    int n_local_points = 0;
    double **x = NULL;

    if(n_local_nodes > 0){
        n_local_points = n_local_nodes;
        x = _N(i_layer).x;
    }
    else{
        n_local_points = n_local_cells;
        x = _C(i_layer).x;
    }

    // write points
    {
        fprintf(fout, "POINTS %d float\n", n_local_points);
        dump_vtk_topo_points(fout, x, n_local_points, 0);
        fprintf(fout, "\n");
    }

    // write cell definitions
    if(n_local_nodes > 0){

        // write cell node IDs
        fprintf(fout, "CELLS %d %d\n", n_local_cells, n_local_cells + _NODE_DICT(i_layer).number_of_int_node_references);

        dump_vtk_topo_cells(fout, _C(i_layer).nodes, _C(i_layer).number_of_nodes, n_local_cells, 0);

        // write cell types
        fprintf(fout, "CELL_TYPES %d\n", n_local_cells);
        for(i_cell = 0; i_cell < n_local_cells; ++i_cell){
            fprintf(fout, "%d\n", _C(i_layer).type[i_cell]);
        }
    }
    else{ // no cell node info
#ifdef UNSTRUCTURED_GRID_VTK
        fprintf(fout, "CELLS %d %d\n", n_local_cells, 2*n_local_cells);
#else
        fprintf(fout, "VERTICES %d %d\n", n_local_cells, 2*n_local_cells);
#endif

        for(i_cell = 0; i_cell < n_local_cells; ++i_cell){
            fprintf(fout, "1 %d\n", i_cell); // number of point IDs, point ID
        }

#ifdef UNSTRUCTURED_GRID_VTK
        // write cell types
        fprintf(fout, "CELL_TYPES %d\n", n_local_cells);
        for(i_cell = 0; i_cell < n_local_cells; ++i_cell){
            fprintf(fout, "%d\n", CT_VERTEX);
        }
#endif
    }
#endif
}

/**
 * @brief Write the topology information for the current VTK dump file
 * @param rcfd  pointer to rCFD instance
 * @param fout  pointer to open dump file on node 0
 */
void dump_vtk_topo0(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i_layer = rcfd->Solver->current_layer;
    int i_cell = 0;
    int i_compute_node = 0;
    int n_local_cells = _CELL_DICT(i_layer).number_of_int_cells;
    int n_local_nodes = _NODE_DICT(i_layer).number_of_nodes;
    int n_local_points = 0;
    int n_cells = PRF_GISUM1(n_local_cells);
    int n_nodes = PRF_GISUM1(n_local_nodes);
    int n_points = 0;
    int *n_points_all = NULL;
    double **x = NULL;

    if(n_nodes > 0){
        n_local_points = n_local_nodes;
        n_points = n_nodes;
        x = _N(i_layer).x;
    }
    else{
        n_local_points = n_local_cells;
        n_points = n_cells;
        x = _C(i_layer).x;
    }

    // gather number of points from all compute nodes
    {
        n_points_all = (int*)malloc(sizeof(int) * compute_node_count);
        for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node)
            n_points_all[i_compute_node] = 0;
        n_points_all[myid] = n_local_points;
        for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node)
            n_points_all[i_compute_node] = PRF_GIHIGH1(n_points_all[i_compute_node]);
    }

    // write points
    if(myid == 0){

        int n_points_written = 0;

        if(fout){

            fprintf(fout, "POINTS %d float\n", n_points);

            // proc 0
            dump_vtk_topo_points(fout, x, n_points_all[0], 0);
        }

        n_points_written = n_points_all[0];

        // proc > 0
        for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

            if(n_points_all[i_compute_node] > 0){

                int n_points_carry = 3 - (n_points_written % 3);

                x = malloc_r_2d(n_points_all[i_compute_node], 3);

                PRF_CRECV_REAL(i_compute_node, x[0], n_points_all[i_compute_node] * 3, i_compute_node);

                if(fout){

                    dump_vtk_topo_points(fout, x, n_points_all[i_compute_node], n_points_carry);
                }

                free_r_2d(x);

                n_points_written += n_points_all[i_compute_node];
            }
        }

        if(fout){

            fprintf(fout, "\n");
        }
    }
    else{
        if(n_points_all[myid] > 0){
            PRF_CSEND_REAL(node_zero, x[0], n_points_all[myid] * 3, myid);
        }
    }

    // write cell definitions
    if(n_nodes > 0){

        int *type = _C(i_layer).type;
        int *number_of_nodes = _C(i_layer).number_of_nodes;
        int **nodes = _C(i_layer).nodes;
        int *n_cells_all = NULL;
        int n_node_ref = PRF_GISUM1(_NODE_DICT(i_layer).number_of_int_node_references);

        // gather number of cells from all compute nodes
        {
            n_cells_all = (int*)malloc(sizeof(int) * compute_node_count);
            for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node)
                n_cells_all[i_compute_node] = 0;
            n_cells_all[myid] = n_local_cells;
            for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node)
                n_cells_all[i_compute_node] = PRF_GIHIGH1(n_cells_all[i_compute_node]);
        }

        if(myid == 0){

            int point_offset = 0;

            // write cell node IDs
            if(fout){

                fprintf(fout, "CELLS %d %d\n", n_cells, n_cells + n_node_ref);

                // proc 0
                dump_vtk_topo_cells(fout, nodes, number_of_nodes, n_cells_all[0], point_offset);
            }

            // procs > 0
            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                point_offset += n_points_all[i_compute_node-1];

                if(n_cells_all[i_compute_node] > 0){

                    number_of_nodes = (int*)malloc(n_cells_all[i_compute_node] * sizeof(int));
                    nodes = malloc_i_2d(n_cells_all[i_compute_node], MAX_NODES_PER_CELL_RCFD);

                    PRF_CRECV_INT(i_compute_node, number_of_nodes,  n_cells_all[i_compute_node], i_compute_node*3+0);
                    PRF_CRECV_INT(i_compute_node, nodes[0],         n_cells_all[i_compute_node] * MAX_NODES_PER_CELL_RCFD, i_compute_node*3+1);

                    if(fout){

                        dump_vtk_topo_cells(fout, nodes, number_of_nodes, n_cells_all[i_compute_node], point_offset);
                    }

                    free(number_of_nodes);
                    free_i_2d(nodes);
                }
            }

            // write cell types
            if(fout){

                fprintf(fout, "CELL_TYPES %d\n", n_cells);

                // proc 0
                for(i_cell = 0; i_cell < n_cells_all[0]; ++i_cell){
                    fprintf(fout, "%d\n", type[i_cell]);
                }
            }

            // procs > 0
            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                if(n_cells_all[i_compute_node] > 0){

                    type = (int*)malloc(n_cells_all[i_compute_node] * sizeof(int));
                    PRF_CRECV_INT(i_compute_node, type, n_cells_all[i_compute_node], i_compute_node*3+2);

                    if(fout){

                        for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){
                            fprintf(fout, "%d\n", type[i_cell]);
                        }
                    }

                    free(type);
                }
            }
        }
        else{
            if(n_cells_all[myid] > 0){
                PRF_CSEND_INT(node_zero, number_of_nodes,   n_cells_all[myid], myid*3+0);
                PRF_CSEND_INT(node_zero, nodes[0],          n_cells_all[myid] * MAX_NODES_PER_CELL_RCFD, myid*3+1);
                PRF_CSEND_INT(node_zero, type,              n_cells_all[myid], myid*3+2);
            }
        }

        free(n_cells_all);
    }
    else{ // no cell node info
        if(myid == 0 && fout){

#ifdef UNSTRUCTURED_GRID_VTK
            fprintf(fout, "CELLS %d %d\n", n_cells, 2*n_cells);
#else
            fprintf(fout, "VERTICES %d %d\n", n_cells, 2*n_cells);
#endif

            for(i_cell = 0; i_cell < n_cells; ++i_cell){
                fprintf(fout, "1 %d\n", i_cell); // number of point IDs, point ID
            }

#ifdef UNSTRUCTURED_GRID_VTK
            // write cell types
            fprintf(fout, "CELL_TYPES %d\n", n_cells);
            for(i_cell = 0; i_cell < n_cells; ++i_cell){
                fprintf(fout, "%d\n", CT_VERTEX);
            }
#endif
        }
    }

    free(n_points_all);
#endif
}


/**
 * @brief Write the cell data for the current VTK dump file
 * @param rcfd  pointer to rCFD instance
 * @param fout  pointer to open dump file
 */
void dump_vtk_data_multi(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i_layer = rcfd->Solver->current_layer;
    int i_frame = rcfd->Rec->global_frame;
    int i_cell  = 0;
    int i_phase = 0;
    int phase_count = rcfd->Solver_Dict->number_of_phases;
    int i_data  = 0;
    int n_local_cells = _CELL_DICT(i_layer).number_of_int_cells;

    if(_NODE_DICT(i_layer).number_of_nodes > 0){
        fprintf(fout, "CELL_DATA %d\n", n_local_cells);
    }
    else{ // no cell type info
        fprintf(fout, "POINT_DATA %d\n", n_local_cells);
    }

    // write cell IDs
    fprintf(fout, "SCALARS cell_id int 1\n");
    fprintf(fout, "LOOKUP_TABLE default\n");

    for(i_cell = 0; i_cell < n_local_cells; ++i_cell){
        fprintf(fout, "%d\n", i_cell);
    }

    // write vof data
    if(rcfd->Dump_Dict->dump_vof){
        for(i_phase = 0; i_phase < phase_count; ++i_phase){
            double **vof_data   = _C(i_layer).vof[i_frame];

            fprintf(fout, "SCALARS vof_phase%d double 1\n", i_phase); // TODO: custom data label
            fprintf(fout, "LOOKUP_TABLE default\n");

            for(i_cell = 0; i_cell < n_local_cells; ++i_cell){
                fprintf(fout, "%f\n", vof_data[i_cell][i_phase]);
            }
        }
    }

    // write cell data for each phase
    for(i_phase = 0; i_phase < phase_count; ++i_phase){

        int phase_data_count= rcfd->Phase_Dict[i_phase].number_of_data;
        double **cell_data  = _C(i_layer).data[i_phase];

        for(i_data = 0; i_data < phase_data_count; ++i_data){
            if(rcfd->Dump_Dict->dump_cell_data[i_phase][i_data]){
                fprintf(fout, "SCALARS phase%d_data%d double 1\n", i_phase, i_data); // TODO: custom data label
                fprintf(fout, "LOOKUP_TABLE default\n");
                for(i_cell = 0; i_cell < n_local_cells; ++i_cell){
                    fprintf(fout, "%f\n", cell_data[i_cell][i_data]);
                }
            }
        }
    }

    // write user data
    {
        int user_data_count = _CELL_DICT(i_layer).number_of_user_vars;
        double **cell_user_data = _C(i_layer).user;

        for(i_data = 0; i_data < user_data_count; ++i_data){
            if(rcfd->Dump_Dict->dump_user_data[i_data]){
                fprintf(fout, "SCALARS user_data%d double 1\n", i_data); // TODO: custom data label
                fprintf(fout, "LOOKUP_TABLE default\n");
                for(i_cell = 0; i_cell < n_local_cells; ++i_cell){
                    fprintf(fout, "%f\n", cell_user_data[i_cell][i_data]);
                }
            }
        }
    }

    // write rec user data
    {
        int rec_user_data_count = _CELL_DICT(i_layer).number_of_rec_user_vars;

        if(rec_user_data_count > 0){

            int i_frame = rcfd->Rec->global_frame;
            double **cell_rec_user_data = _C(i_layer).rec_user[i_frame];

            for(i_data = 0; i_data < rec_user_data_count; ++i_data){
                if(rcfd->Dump_Dict->dump_rec_user_data[i_data]){
                    fprintf(fout, "SCALARS rec_user_data%d double 1\n", i_data); // TODO: custom data label
                    fprintf(fout, "LOOKUP_TABLE default\n");
                    for(i_cell = 0; i_cell < n_local_cells; ++i_cell){
                        fprintf(fout, "%f\n", cell_rec_user_data[i_cell][i_data]);
                    }
                }
            }
        }
    }
#endif
}

/**
 * @brief Write the cell data for the current VTK dump file
 * @param rcfd  pointer to rCFD instance
 * @param fout  pointer to open dump file on node 0
 */
void dump_vtk_data0(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i_layer = rcfd->Solver->current_layer;
    int i_frame = rcfd->Rec->global_frame;
    int i_cell  = 0;
    int i_phase = 0;
    int phase_count = rcfd->Solver_Dict->number_of_phases;
    int i_data  = 0;
    int n_local_cells = _CELL_DICT(i_layer).number_of_int_cells;
    int n_local_nodes = _NODE_DICT(i_layer).number_of_nodes;
    int n_cells = PRF_GISUM1(n_local_cells);
    int n_nodes = PRF_GISUM1(n_local_nodes);
    int *n_cells_all = NULL;
    int i_compute_node;
    double **vof_data = _C(i_layer).vof[i_frame];
    double ***vof_data_all = NULL;

    n_cells_all = (int*)malloc(sizeof(int) * compute_node_count);
    for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node)
        n_cells_all[i_compute_node] = 0;
    n_cells_all[myid] = n_local_cells;
    for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node)
        n_cells_all[i_compute_node] = PRF_GIHIGH1(n_cells_all[i_compute_node]);

    if(myid == 0 && fout){

        if(n_nodes > 0){
            fprintf(fout, "CELL_DATA %d\n", n_cells);
        }
        else{ // no cell type info
            fprintf(fout, "POINT_DATA %d\n", n_cells);
        }

        // write cell IDs
        fprintf(fout, "SCALARS cell_id int 1\n");
        fprintf(fout, "LOOKUP_TABLE default\n");

        for(i_cell = 0; i_cell < n_cells; ++i_cell){
            fprintf(fout, "%d\n", i_cell);
        }
    }

    if(rcfd->Dump_Dict->dump_vof){
        // gather vof data
        if(myid == 0){
            vof_data_all = (double***)malloc(compute_node_count * sizeof(double***));
            vof_data_all[0] = vof_data;
            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                if(n_cells_all[i_compute_node] > 0){
                    vof_data_all[i_compute_node] = malloc_r_2d(n_cells_all[i_compute_node], phase_count);
                    PRF_CRECV_REAL(i_compute_node, vof_data_all[i_compute_node][0], n_cells_all[i_compute_node] * phase_count, i_compute_node);
                }
                else{
                    vof_data_all[i_compute_node] = NULL;
                }
            }
        }
        else{
            if(n_cells_all[myid] > 0){
                PRF_CSEND_REAL(node_zero, vof_data[0], n_cells_all[myid] * phase_count, myid);
            }
        }

        // write vof data
        if(myid == 0 && fout){
            for(i_phase = 0; i_phase < phase_count; ++i_phase){
                fprintf(fout, "SCALARS vof_phase%d double 1\n", i_phase); // TODO: custom data label
                fprintf(fout, "LOOKUP_TABLE default\n");

                for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node){
                    for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){
                        fprintf(fout, "%f\n", vof_data_all[i_compute_node][i_cell][i_phase]);
                    }
                }
            }
        }

        // free vof data
        if(myid == 0){
            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){
                free_r_2d(vof_data_all[i_compute_node]);
            }
            free(vof_data_all);
        }
    }

    // write cell data of each phase
    for(i_phase = 0; i_phase < phase_count; ++i_phase){

        // write cell data of current phase
        int phase_data_count = rcfd->Phase_Dict[i_phase].number_of_data;

        if(phase_data_count > 0){

            double **cell_data = _C(i_layer).data[i_phase];

            if(myid == 0){

                // gather cell data
                double ***cell_data_all = (double***)malloc(compute_node_count * sizeof(double***));
                cell_data_all[0] = cell_data;
                for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                    if(n_cells_all[i_compute_node] > 0){
                        cell_data_all[i_compute_node] = malloc_r_2d(n_cells_all[i_compute_node], phase_data_count);
                        PRF_CRECV_REAL(i_compute_node, cell_data_all[i_compute_node][0], n_cells_all[i_compute_node] * phase_data_count, i_compute_node);
                    }
                    else{
                        cell_data_all[i_compute_node] = NULL;
                    }
                }

                // write cell data
                if(fout){
                    for(i_data = 0; i_data < phase_data_count; ++i_data){
                        if(rcfd->Dump_Dict->dump_cell_data[i_phase][i_data]){
                            fprintf(fout, "SCALARS phase%d_data%d double 1\n", i_phase, i_data); // TODO: custom data label
                            fprintf(fout, "LOOKUP_TABLE default\n");

                            for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node){
                                for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){
                                    fprintf(fout, "%f\n", cell_data_all[i_compute_node][i_cell][i_data]);
                                }
                            }
                        }
                    }
                }

                // free cell data
                for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){
                    free_r_2d(cell_data_all[i_compute_node]);
                }
                free(cell_data_all);
            }
            else{
                if(n_cells_all[myid] > 0){
                    PRF_CSEND_REAL(node_zero, cell_data[0], n_cells_all[myid] * phase_data_count, myid);
                }
            }
        }
    }

    // write user data
    {
        int user_data_count = _CELL_DICT(i_layer).number_of_user_vars;

        if(user_data_count > 0){
            double **cell_user_data = _C(i_layer).user;
            double ***cell_user_data_all = NULL;

            if(myid == 0){

                // gather user data
                cell_user_data_all = (double***)malloc(compute_node_count * sizeof(double***));
                cell_user_data_all[0] = cell_user_data;

                for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                    if(n_cells_all[i_compute_node] > 0){
                        cell_user_data_all[i_compute_node] = malloc_r_2d(n_cells_all[i_compute_node], user_data_count);
                        PRF_CRECV_REAL(i_compute_node, cell_user_data_all[i_compute_node][0], n_cells_all[i_compute_node] * user_data_count, i_compute_node);
                    }
                    else{
                        cell_user_data_all[i_compute_node] = NULL;
                    }
                }

                // write user data
                if(fout){
                    for(i_data = 0; i_data < user_data_count; ++i_data){
                        if(rcfd->Dump_Dict->dump_user_data[i_data]){
                            fprintf(fout, "SCALARS user_data%d double 1\n", i_data); // TODO: custom data label
                            fprintf(fout, "LOOKUP_TABLE default\n");

                            for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node){
                                for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){
                                    fprintf(fout, "%f\n", cell_user_data[i_cell][i_data]);
                                }
                            }
                        }
                    }
                }

                // free user data
                for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){
                    free_r_2d(cell_user_data_all[i_compute_node]);
                }
                free(cell_user_data_all);
            }
            else{
                if(n_cells_all[myid] > 0){
                    PRF_CSEND_REAL(node_zero, cell_user_data[0], n_cells_all[myid] * user_data_count, myid);
                }
            }
        }
    }

    // write rec user data
    {
        int rec_user_data_count = _CELL_DICT(i_layer).number_of_rec_user_vars;

        if(rec_user_data_count > 0){

            int i_frame = rcfd->Rec->global_frame;
            double **cell_rec_user_data = _C(i_layer).rec_user[i_frame];
            double ***cell_rec_user_data_all = NULL;

            if(myid == 0){

                // gather user data
                cell_rec_user_data_all = (double***)malloc(compute_node_count * sizeof(double***));
                cell_rec_user_data_all[0] = cell_rec_user_data;

                for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                    if(n_cells_all[i_compute_node] > 0){
                        cell_rec_user_data_all[i_compute_node] = malloc_r_2d(n_cells_all[i_compute_node], rec_user_data_count);
                        PRF_CRECV_REAL(i_compute_node, cell_rec_user_data_all[i_compute_node][0], n_cells_all[i_compute_node] * rec_user_data_count, i_compute_node);
                    }
                    else{
                        cell_rec_user_data_all[i_compute_node] = NULL;
                    }
                }

                // write user data
                if(fout){
                    for(i_data = 0; i_data < rec_user_data_count; ++i_data){
                        if(rcfd->Dump_Dict->dump_rec_user_data[i_data]){
                            fprintf(fout, "SCALARS rec_user_data%d double 1\n", i_data); // TODO: custom data label
                            fprintf(fout, "LOOKUP_TABLE default\n");

                            for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node){
                                for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){
                                    fprintf(fout, "%f\n", cell_rec_user_data[i_cell][i_data]);
                                }
                            }
                        }
                    }
                }

                // free user data
                for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){
                    free_r_2d(cell_rec_user_data_all[i_compute_node]);
                }
                free(cell_rec_user_data_all);
            }
            else{
                if(n_cells_all[myid] > 0){
                    PRF_CSEND_REAL(node_zero, cell_rec_user_data[0], n_cells_all[myid] * rec_user_data_count, myid);
                }
            }
        }
    }
#endif
}

/**
 * @brief rename temporary file to vtk file by replacing the "tmp" file extension by "vtk"
 * @param tmp_filename  file to be renamed
 * @return zero if file was renamed successfully, non-zero on failure
 */
int dump_rename_tmp_to_vtk(const char *tmp_filename)
{
    int success = 0;

#if RP_NODE
    char *final_filename = NULL;
    size_t filename_length = strlen(tmp_filename) + 1;

    final_filename = (char*)malloc(filename_length * sizeof(char));
    strcpy(final_filename, tmp_filename);

    final_filename[filename_length-4] = 'v';
    final_filename[filename_length-3] = 't';
    final_filename[filename_length-2] = 'k';

    // move current_filename to final_filename
    success = rename(tmp_filename, final_filename);

    free(final_filename);
#endif

    return success;
}

/**
 * @brief Write the current data to a (legacy) VTK dump file
 * @param rcfd  pointer to rCFD instance
 */
void dump_vtk(rCFD_type *rcfd)
{
#if RP_NODE
    int ntimestep = rcfd->Solver->global_run_counter;

    if(rcfd->Dump_Dict->dump_interval > 0 && (ntimestep % rcfd->Dump_Dict->dump_interval == 0)){

        char *current_filename = NULL;
        size_t filename_length = 0;
        FILE *fout = NULL;

        if(rcfd->Dump_Dict->multifile_output_on){

            if(rcfd->Dump_Dict->overwrite_interval > 0){
                if(rcfd->Dump_Dict->overwrite_interval > 1){
                    filename_length = strlen(rcfd->File_Dict->Dump_filename) + 1 + 4 + 1 + 6 + 4 + 1;
                    current_filename = (char*)malloc(filename_length * sizeof(char));
                    sprintf(current_filename, "%s_%04d_%06d.tmp", rcfd->File_Dict->Dump_filename, myid, ntimestep % rcfd->Dump_Dict->overwrite_interval);
                }
                else{
                    filename_length = strlen(rcfd->File_Dict->Dump_filename) + 1 + 4 + 4 + 1;
                    current_filename = (char*)malloc(filename_length * sizeof(char));
                    sprintf(current_filename, "%s_%04d.tmp", rcfd->File_Dict->Dump_filename, myid);
                }
            }
            else{
                filename_length = strlen(rcfd->File_Dict->Dump_filename) + 1 + 4 + 1 + 6 + 4 + 1;
                current_filename = (char*)malloc(filename_length * sizeof(char));
                sprintf(current_filename, "%s_%04d_%06d.vtk", rcfd->File_Dict->Dump_filename, myid, ntimestep);
            }

            fout = fopen(current_filename, "wt");
            if(fout){
                dump_vtk_header_multi(rcfd, fout);
                dump_vtk_topo_multi(rcfd, fout);
                dump_vtk_data_multi(rcfd, fout);
                fclose(fout);

                if(rcfd->Dump_Dict->overwrite_interval > 0){
                    if(dump_rename_tmp_to_vtk(current_filename) != 0){
                        report_error(rcfd, RC_POSTPROCESS, "failed to rename temporary file %s", current_filename);
                    }
                }
            }
        }
        else{
            if(myid == 0){
                if(rcfd->Dump_Dict->overwrite_interval > 0){
                    if(rcfd->Dump_Dict->overwrite_interval > 1){
                        filename_length = strlen(rcfd->File_Dict->Dump_filename) + 1 + 6 + 4 + 1;
                        current_filename = (char*)malloc(filename_length * sizeof(char));
                        sprintf(current_filename, "%s_%06d.tmp", rcfd->File_Dict->Dump_filename, ntimestep % rcfd->Dump_Dict->overwrite_interval);
                    }
                    else{
                        filename_length = strlen(rcfd->File_Dict->Dump_filename) + 4 + 1;
                        current_filename = (char*)malloc(filename_length * sizeof(char));
                        sprintf(current_filename, "%s.vtk", rcfd->File_Dict->Dump_filename);
                    }
                }
                else{
                    filename_length = strlen(rcfd->File_Dict->Dump_filename) + 1 + 6 + 4 + 1;
                    current_filename = (char*)malloc(filename_length * sizeof(char));
                    sprintf(current_filename, "%s_%06d.vtk", rcfd->File_Dict->Dump_filename, ntimestep);
                }
                fout = fopen(current_filename, "wt");
            }

            dump_vtk_header0(rcfd, fout);
            dump_vtk_topo0(rcfd, fout);
            dump_vtk_data0(rcfd, fout);

            if(fout){
                fclose(fout);

                if(rcfd->Dump_Dict->overwrite_interval > 0){
                    if(dump_rename_tmp_to_vtk(current_filename) != 0){
                        report_error(rcfd, RC_POSTPROCESS, "failed to rename temporary file %s", current_filename);
                    }
                }
            }
        }

        free(current_filename);
    }
#endif
}

/**
 * @brief get (process-local) probe value
 * @param rcfd      pointer to rCFD instance
 * @param i_probe   the probe to query
 * @return probe value if probe is on process else zero
 */
double dump_get_probe_value_local(rCFD_type *rcfd, int i_probe)
{
#if RP_NODE
    int i_cell = rcfd->Dump_Dict->probe_cell[i_probe];

    if(i_cell < 0){
        return 0.0;
    }
    else{
        int i_frame = rcfd->Rec->global_frame;
        int i_layer = rcfd->Dump_Dict->probe_layer[i_probe];
        int i_data = rcfd->Dump_Dict->probe_data[i_probe];
        int i_phase = rcfd->Dump_Dict->probe_phase[i_probe];

        switch(rcfd->Dump_Dict->probe_type[i_probe]){
        case PT_CELL:
            return _C(i_layer).data[i_phase][i_cell][i_data];
        case PT_VOF:
            return _C(i_layer).vof[i_frame][i_cell][i_phase];
        case PT_USER:
            return _C(i_layer).user[i_cell][i_data];
        case PT_REC_USER:
            return _C(i_layer).rec_user[i_frame][i_cell][i_data];
        default:
            return 0.0;
        }
    }
#else
    return 0.0;
#endif
}

/**
 * @brief get probe value
 * @param rcfd      pointer to rCFD instance
 * @param i_probe   the probe to query
 * @return probe value
 */
double dump_get_probe_value(rCFD_type *rcfd, int i_probe)
{
#if RP_NODE
    double value = dump_get_probe_value_local(rcfd, i_probe);
    return PRF_GRSUM1(value);
#else
    return 0.0;
#endif
}

/**
 * @brief Write current probe values to a csv file
 * @param rcfd  pointer to rCFD instance
 */
void dump_probes(rCFD_type *rcfd)
{
#if RP_NODE
    if(rcfd->Dump_Dict->probe_count > 0){

        int ntimestep = rcfd->Solver->global_run_counter;

        if(rcfd->Dump_Dict->probe_interval > 0 && (ntimestep % rcfd->Dump_Dict->probe_interval == 0)){

            int i_probe;
            FILE *fout = NULL;

            if(myid == 0){

                fout = fopen(rcfd->File_Dict->Probe_filename, "at");
            }

            {
                double *work = (double*)malloc(sizeof(double) * rcfd->Dump_Dict->probe_count);

                for(i_probe = 0; i_probe < rcfd->Dump_Dict->probe_count; ++i_probe){

                    rcfd->Dump_Dict->probe_value[i_probe] = dump_get_probe_value_local(rcfd, i_probe);
                }

                PRF_GRSUM(rcfd->Dump_Dict->probe_value, rcfd->Dump_Dict->probe_count, work);
                free(work);
            }

            // writes
            // t probe1 probe2 ...
            if(fout){

                fprintf(fout, "%f ", rcfd->Solver->global_time);

                for(i_probe = 0; i_probe < rcfd->Dump_Dict->probe_count; ++i_probe){

                    fprintf(fout, "%f ", rcfd->Dump_Dict->probe_value[i_probe]);
                }

                fprintf(fout, "\n");

                fclose(fout);
            }
        }
    }
#endif // RP_NODE
}

/**
 * @brief Write the current data to a dump file or stream
 * @param rcfd  pointer to rCFD instance
 */
void dump_data(rCFD_type *rcfd)
{
    if(1){
        dump_probes(rcfd);
    }

    if(1){ // TODO: add other dump options
        dump_vtk(rcfd);
    }
}

#endif // RCFD_DUMP_H
