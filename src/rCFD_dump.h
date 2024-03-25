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

    if(myid == 0){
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
 * @brief Write the topology information for the current VTK dump file
 * @param rcfd  pointer to rCFD instance
 * @param fout  pointer to open dump file
 */
void dump_vtk_topo(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i;
    int i_layer = rcfd->Solver->current_layer;
    int i_cell = 0;
    int i_node = 0;
    int n_cells = _CELL_DICT(i_layer).number_of_int_cells;
    int i_triple = 0;
    int i_point = 0;
    int n_points = 0;
    double **x = NULL;

    if(_NODE_DICT(i_layer).number_of_nodes > 0){
        n_points = _NODE_DICT(i_layer).number_of_nodes;
        x = _N(i_layer).x;
    }
    else{
        n_points = _CELL_DICT(i_layer).number_of_int_cells;
        x = _C(i_layer).x;
    }

    fprintf(fout, "POINTS %d float\n", n_points);

    // write 3 points per line (i.e. 9 values)
    // cell nodes if cell types are available, else cell centers
    for(i_triple = 0; i_triple < n_points/3; ++i_triple){
        for(i = 0; i < 3; ++i){
            i_point = i_triple * 3 + i;
            fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
        }
        fprintf(fout, "\n");
    }
    for(++i_point; i_point < n_points; ++i_point){
        fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
    }
    fprintf(fout, "\n");

    // write cell definitions
    if(_NODE_DICT(i_layer).number_of_nodes > 0){

        // write cell node IDs
        fprintf(fout, "CELLS %d %d\n", n_cells, n_cells+_NODE_DICT(i_layer).number_of_int_node_references);
        for(i_cell = 0; i_cell < n_cells; ++i_cell){

            int number_of_cell_nodes = _C(i_layer).number_of_nodes[i_cell];

            fprintf(fout, "%d ", number_of_cell_nodes);
            for(i_node = 0; i_node < number_of_cell_nodes; ++i_node){
                fprintf(fout, "%d ", _C(i_layer).nodes[i_cell][i_node]);
            }
            fprintf(fout, "\n");
        }

        // write cell types
        fprintf(fout, "CELL_TYPES %d\n", n_cells);
        for(i_cell = 0; i_cell < n_cells; ++i_cell){
            fprintf(fout, "%d\n", _C(i_layer).type[i_cell]);
        }
    }
    else{ // no cell node info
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
    int i;
    int i_layer = rcfd->Solver->current_layer;
    int i_cell = 0;
    int i_node = 0;
    int i_compute_node = 0;
    int i_triple = 0;
    int i_point = 0;
    double **x = NULL;
    int n_local_cells = _CELL_DICT(i_layer).number_of_int_cells;
    int n_local_nodes = _NODE_DICT(i_layer).number_of_nodes;
    int n_local_points = 0;
    int n_cells = PRF_GISUM1(n_local_cells);
    int n_nodes = PRF_GISUM1(n_local_nodes);
    int n_points = 0;
    int *n_points_all = NULL;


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


    n_points_all = (int*)malloc(sizeof(int) * compute_node_count);
    for(i = 0; i < compute_node_count; ++i)
        n_points_all[i] = 0;
    n_points_all[myid] = n_local_points;
    for(i = 0; i < compute_node_count; ++i)
        n_points_all[i] = PRF_GIHIGH1(n_points_all[i]);


    if (myid == 0){

        int n_points_written = 0;
        fprintf(fout, "POINTS %d float\n", n_points);

        // write 3 points per line (i.e. 9 values)
        // cell nodes if cell types are available, else cell centers
        for(i_triple = 0; i_triple < n_points_all[0]/3; ++i_triple){
            for(i = 0; i < 3; ++i){
                i_point = i_triple * 3 + i;
                fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
            }
            fprintf(fout, "\n");
        }
        for(++i_point; i_point < n_points_all[0]; ++i_point){
            fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
        }
        n_points_written = n_points_all[0];

        for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

            int n_points_carry = 3 - (n_points_written - (n_points_written/3) * 3);

            x = malloc_r_2d(n_points_all[i_compute_node], 3);
            PRF_CRECV_REAL(i_compute_node, x[0], n_points_all[i_compute_node] * 3, i_compute_node);

            // fill up last line from prev process if necessary
            for(i_point = 0; i_point < n_points_carry && i_point < n_points_all[i_compute_node]; ++i_point){
                fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
            }
            fprintf(fout, "\n");
            // write 3 points per line (i.e. 9 values)
            // cell nodes if cell types are available, else cell centers
            for(i_triple = 0; i_triple < (n_points_all[i_compute_node]-n_points_carry)/3; ++i_triple){
                for(i = 0; i < 3; ++i){
                    i_point = i_triple * 3 + i + n_points_carry;
                    fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
                }
                fprintf(fout, "\n");
            }
            for(++i_point; i_point < n_points_all[i_compute_node]; ++i_point){
                fprintf(fout, "%f %f %f ", x[i_point][0], x[i_point][1], x[i_point][2]);
            }

            n_points_written += n_points_all[i_compute_node];

            free_r_2d(x);
        }

        fprintf(fout, "\n");
    }
    else{
        PRF_CSEND_REAL(node_zero, x[0], n_points_all[myid] * 3, myid);
    }

    // write cell definitions
    if(n_nodes > 0){

        int *type = _C(i_layer).type;
        int *number_of_nodes = _C(i_layer).number_of_nodes;
        int **nodes = _C(i_layer).nodes;
        int *n_cells_all = NULL;
        int n_node_ref = PRF_GISUM1(_NODE_DICT(i_layer).number_of_int_node_references);

        n_cells_all = (int*)malloc(sizeof(int) * compute_node_count);
        for(i = 0; i < compute_node_count; ++i)
            n_cells_all[i] = 0;
        n_cells_all[myid] = n_local_cells;
        for(i = 0; i < compute_node_count; ++i)
            n_cells_all[i] = PRF_GIHIGH1(n_cells_all[i]);

        if (myid == 0){

            int point_offset = 0;

            // write cell node IDs
            fprintf(fout, "CELLS %d %d\n", n_cells, n_cells + n_node_ref);

            // proc 0
            for(i_cell = 0; i_cell < n_cells_all[0]; ++i_cell){

                int number_of_cell_nodes = number_of_nodes[i_cell];

                fprintf(fout, "%d ", number_of_cell_nodes);
                for(i_node = 0; i_node < number_of_cell_nodes; ++i_node){
                    fprintf(fout, "%d ", nodes[i_cell][i_node]);
                }
                fprintf(fout, "\n");
            }

            // procs > 0
            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                point_offset += n_points_all[i_compute_node-1];
                number_of_nodes = (int*)malloc(n_cells_all[i_compute_node] * sizeof(int));
                nodes = malloc_i_2d(n_cells_all[i_compute_node], MAX_NODES_PER_CELL_RCFD);

                PRF_CRECV_INT(i_compute_node, number_of_nodes,  n_cells_all[i_compute_node], i_compute_node*3+0);
                PRF_CRECV_INT(i_compute_node, nodes[0],         n_cells_all[i_compute_node] * MAX_NODES_PER_CELL_RCFD, i_compute_node*3+1);

                for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){

                    int number_of_cell_nodes = number_of_nodes[i_cell];

                    fprintf(fout, "%d ", number_of_cell_nodes);
                    for(i_node = 0; i_node < number_of_cell_nodes; ++i_node){
                        fprintf(fout, "%d ", nodes[i_cell][i_node] + point_offset);
                    }
                    fprintf(fout, "\n");
                }

                free(number_of_nodes);
                free_i_2d(nodes);
            }

            // write cell types
            fprintf(fout, "CELL_TYPES %d\n", n_cells);

            // proc 0
            for(i_cell = 0; i_cell < n_cells_all[0]; ++i_cell){
                fprintf(fout, "%d\n", type[i_cell]);
            }

            // procs > 0
            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                type = (int*)malloc(n_cells_all[i_compute_node] * sizeof(int));
                PRF_CRECV_INT(i_compute_node, type, n_cells_all[i_compute_node], i_compute_node*3+2);

                for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){
                    fprintf(fout, "%d\n", type[i_cell]);
                }

                free(type);
            }
        }
        else{
            PRF_CSEND_INT(node_zero, number_of_nodes,   n_cells_all[myid], myid*3+0);
            PRF_CSEND_INT(node_zero, nodes[0],          n_cells_all[myid] * MAX_NODES_PER_CELL_RCFD, myid*3+1);
            PRF_CSEND_INT(node_zero, type,              n_cells_all[myid], myid*3+2);
        }

        free(n_cells_all);
    }
    else{ // no cell node info
        if (myid == 0){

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
void dump_vtk_data(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i_layer = rcfd->Solver->current_layer;
    int i_frame = rcfd->Rec->global_frame;
    int i_cell  = 0;
    int i_phase = 0;
    int phase_count = rcfd->Solver_Dict->number_of_phases;
    int i_data  = 0;
    int n_cells = rcfd->Topo_Dict->Cell_Dict->number_of_int_cells;

    if(_NODE_DICT(i_layer).number_of_nodes > 0){
        fprintf(fout, "CELL_DATA %d\n", n_cells);
    }
    else{ // no cell type info
        fprintf(fout, "POINT_DATA %d\n", n_cells);
    }

    fprintf(fout, "SCALARS cell_id int 1\n");
    fprintf(fout, "LOOKUP_TABLE default\n");

    for(i_cell = 0; i_cell < n_cells; ++i_cell){
        fprintf(fout, "%d\n", i_cell);
    }

    // write data
    for(i_phase = 0; i_phase < phase_count; ++i_phase){

        // write cell data
        int phase_data_count= rcfd->Phase_Dict[i_phase].number_of_data;
        double **cell_data  = _C(i_layer).data[i_phase];
        double **vof_data   = _C(i_layer).vof[i_frame];

        for(i_data = 0; i_data < phase_data_count; ++i_data){
            if(rcfd->Dump_Dict->dump_cell_data[i_phase][i_data]){
                fprintf(fout, "SCALARS phase%d_data%d double 1\n", i_phase, i_data); // TODO: custom data label
                fprintf(fout, "LOOKUP_TABLE default\n");
                for(i_cell = 0; i_cell < n_cells; ++i_cell){
                    fprintf(fout, "%f\n", cell_data[i_cell][i_data]);
                    //fprintf(fout, "%f\n", cell_data[i_cell][i_data] * vof_data[i_cell][i_phase]); // TODO: multiply by vof?
                }
            }
        }

        // write vof data
        if(rcfd->Dump_Dict->dump_vof){
            fprintf(fout, "SCALARS vof_phase%d double 1\n", i_phase); // TODO: custom data label
            fprintf(fout, "LOOKUP_TABLE default\n");
            for(i_cell = 0; i_cell < n_cells; ++i_cell){
                fprintf(fout, "%f\n", vof_data[i_cell][i_phase]);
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
                for(i_cell = 0; i_cell < n_cells; ++i_cell){
                    fprintf(fout, "%f\n", cell_user_data[i_cell][i_data]);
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

    if(myid == 0){

        if(n_nodes > 0){
            fprintf(fout, "CELL_DATA %d\n", n_cells);
        }
        else{ // no cell type info
            fprintf(fout, "POINT_DATA %d\n", n_cells);
        }

        fprintf(fout, "SCALARS cell_id int 1\n");
        fprintf(fout, "LOOKUP_TABLE default\n");

        for(i_cell = 0; i_cell < n_cells; ++i_cell){
            fprintf(fout, "%d\n", i_cell);
        }
    }

    // collect vof data
    if(myid == 0){
        vof_data_all = (double***)malloc(compute_node_count * sizeof(double***));
        vof_data_all[0] = vof_data;
        for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

            vof_data_all[i_compute_node] = malloc_r_2d(n_cells_all[i_compute_node], phase_count);
            PRF_CRECV_REAL(i_compute_node, vof_data_all[i_compute_node][0], n_cells_all[i_compute_node] * phase_count, i_compute_node);
        }
    }
    else{
        PRF_CSEND_REAL(node_zero, vof_data[0], n_cells_all[myid] * phase_count, myid);
    }


    // write data
    for(i_phase = 0; i_phase < phase_count; ++i_phase){

        // write cell data
        int phase_data_count= rcfd->Phase_Dict[i_phase].number_of_data;
        double **cell_data  = _C(i_layer).data[i_phase];

        if(myid == 0){
            double ***cell_data_all = (double***)malloc(compute_node_count * sizeof(double***));
            cell_data_all[0] = cell_data;
            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                cell_data_all[i_compute_node] = malloc_r_2d(n_cells_all[i_compute_node], phase_data_count);
                PRF_CRECV_REAL(i_compute_node, cell_data_all[i_compute_node][0], n_cells_all[i_compute_node] * phase_data_count, i_compute_node);
            }

            for(i_data = 0; i_data < phase_data_count; ++i_data){
                if(rcfd->Dump_Dict->dump_cell_data[i_phase][i_data]){
                    fprintf(fout, "SCALARS phase%d_data%d double 1\n", i_phase, i_data); // TODO: custom data label
                    fprintf(fout, "LOOKUP_TABLE default\n");

                    for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node){
                        for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){
                            fprintf(fout, "%f\n", cell_data_all[i_compute_node][i_cell][i_data]);
                            //fprintf(fout, "%f\n", cell_data[i_cell][i_data] * vof_data[i_cell][i_phase]); // TODO: multiply by vof?
                        }
                    }
                }
            }

            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){
                free_r_2d(cell_data_all[i_compute_node]);
            }
            free(cell_data_all);
        }
        else{
            PRF_CSEND_REAL(node_zero, cell_data[0], n_cells_all[myid] * phase_data_count, myid);
        }

        // write vof data
        if(rcfd->Dump_Dict->dump_vof){
            if(myid == 0){

                fprintf(fout, "SCALARS vof_phase%d double 1\n", i_phase); // TODO: custom data label
                fprintf(fout, "LOOKUP_TABLE default\n");

                for(i_compute_node = 0; i_compute_node < compute_node_count; ++i_compute_node){
                    for(i_cell = 0; i_cell < n_cells_all[i_compute_node]; ++i_cell){
                        fprintf(fout, "%f\n", vof_data_all[i_compute_node][i_cell][i_phase]);
                    }
                }
            }
        }
    }
    if(myid == 0){
        for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){
            free_r_2d(vof_data_all[i_compute_node]);
        }
        free(vof_data_all);
    }

    // write user data
    {
        int user_data_count = _CELL_DICT(i_layer).number_of_user_vars;
        double **cell_user_data = _C(i_layer).user;
        double ***cell_user_data_all = NULL;

        if(myid == 0){

            cell_user_data_all = (double***)malloc(compute_node_count * sizeof(double***));
            cell_user_data_all[0] = cell_user_data;
            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){

                cell_user_data_all[i_compute_node] = malloc_r_2d(n_cells_all[i_compute_node], user_data_count);
                PRF_CRECV_REAL(i_compute_node, cell_user_data_all[i_compute_node][0], n_cells_all[i_compute_node] * user_data_count, i_compute_node);
            }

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

            for(i_compute_node = 1; i_compute_node < compute_node_count; ++i_compute_node){
                free_r_2d(cell_user_data_all[i_compute_node]);
            }
            free(cell_user_data_all);
        }
        else{
            PRF_CSEND_REAL(node_zero, cell_user_data[0], n_cells_all[myid] * user_data_count, myid);
        }
    }
#endif
}

/**
 * @brief Write the current data to a VTK dump file
 * @param rcfd  pointer to rCFD instance
 */
void dump_vtk(rCFD_type *rcfd)
{
#if RP_NODE
    int ntimestep = rcfd->Solver->global_run_counter;

    if(rcfd->Dump_Dict->dump_interval > 0 && (ntimestep % rcfd->Dump_Dict->dump_interval == 0)){

        char *current_filename = NULL;
        FILE *fout = NULL;

        if(rcfd->Dump_Dict->multifile_output_on){

            current_filename = (char*)malloc((strlen(rcfd->File_Dict->Dump_filename) + 1 +4 +1 + 6 + 4) * sizeof(char));
            sprintf(current_filename, "%s_%04d_%06d.vtk",rcfd->File_Dict->Dump_filename, myid, ntimestep);
            fout = fopen(current_filename, "wt");
            if(fout){
                dump_vtk_header_multi(rcfd, fout);
                dump_vtk_topo(rcfd, fout);
                dump_vtk_data(rcfd, fout);
                fclose(fout);
            }
        }
        else{
            if(myid == 0){
                current_filename = (char*)malloc((strlen(rcfd->File_Dict->Dump_filename) +1 + 6 + 4) * sizeof(char));
                sprintf(current_filename, "%s_%06d.vtk",rcfd->File_Dict->Dump_filename, ntimestep);
                fout = fopen(current_filename, "wt");
            }

            dump_vtk_header0(rcfd, fout);
            dump_vtk_topo0(rcfd, fout);
            dump_vtk_data0(rcfd, fout);

            if(fout){
                fclose(fout);
            }
        }

        free(current_filename);
    }
#endif
}

/**
 * @brief Write the current data to a dump file or stream
 * @param rcfd  pointer to rCFD instance
 */
void dump_data(rCFD_type *rcfd)
{
    if(1){ // TODO: add other dump options
        dump_vtk(rcfd);
    }
}

#endif // RCFD_DUMP_H
