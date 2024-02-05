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
#include "rCFD_types.h"
#include "rCFD_macros.h"

//#define UNSTRUCTURED_GRID_VTK // enable to use unstructured grid also if no nodes are defined

/**
 * @brief Write the header for the current VTK dump file
 * @param rcfd  pointer to rCFD instance
 * @param fout  pointer to open dump file
 */
void dump_vtk_header(rCFD_type *rcfd, FILE *fout)
{
#if RP_NODE
    int i_layer = rcfd->Solver->current_layer;

    fprintf(fout, "# vtk DataFile Version 4.2\n");
    fprintf(fout, "rCFD data\n");
    fprintf(fout, "ASCII\n");

    if(_NODE_DICT(i_layer).number_of_nodes > 0){
        fprintf(fout, "DATASET UNSTRUCTURED_GRID\n");
    }
    else{
#ifdef UNSTRUCTURED_GRID_VTK
        fprintf(fout, "DATASET UNSTRUCTURED_GRID\n");
#else
        fprintf(fout, "DATASET POLYDATA\n");
#endif
    }

    // VisIt convention to store time information in legacy vtk files
    fprintf(fout, "FIELD FieldData 2\n");
    fprintf(fout, "TIME 1 1 double\n");
    fprintf(fout, "%f\n", rcfd->Solver->global_time);
    fprintf(fout, "CYCLE 1 1 int\n");
    fprintf(fout, "%d\n", rcfd->Solver->global_run_counter);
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

#define WRITE_ALL 1 // TODO: development flag, remove

    // write data
    for(i_phase = 0; i_phase < phase_count; ++i_phase){

        // write cell data
        int phase_data_count= rcfd->Phase_Dict[i_phase].number_of_data;
        double **cell_data  = _C(i_layer).data[i_phase];
        double **vof_data   = _C(i_layer).vof[i_frame];

        for(i_data = 0; i_data < phase_data_count; ++i_data){
            if(0 || WRITE_ALL){ // TODO: add flag indicating output on/off
                fprintf(fout, "SCALARS phase%d_data%d double 1\n", i_phase, i_data); // TODO: custom data label
                fprintf(fout, "LOOKUP_TABLE default\n");
                for(i_cell = 0; i_cell < n_cells; ++i_cell){
                    fprintf(fout, "%f\n", cell_data[i_cell][i_data]);
                    //fprintf(fout, "%f\n", cell_data[i_cell][i_data] * vof_data[i_cell][i_phase]); // TODO: multiply by vof?
                }
            }
        }

        // write vof data
        if(0 || WRITE_ALL){ // TODO: add flag indicating output on/off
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
            if(0 || WRITE_ALL){ // TODO: add flag indicating output on/off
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
 * @brief Write the current data to a VTK dump file
 * @param rcfd  pointer to rCFD instance
 */
void dump_vtk(rCFD_type *rcfd)
{
#if RP_NODE
    int ntimestep = rcfd->Solver->global_run_counter;

#define WRITE_INTERVAL 100 // TODO: development flag, remove

    if(ntimestep % WRITE_INTERVAL == 0){ // TODO: custom dump interval

        char *current_filename;
        FILE *fout;

        current_filename = (char*)malloc((strlen(rcfd->File_Dict->Dump_filename) + 1 +4 +1 + 6 + 4) * sizeof(char));

        if(1){ // TODO: multifile flag
            sprintf(current_filename, "%s_%04d_%06d.vtk",rcfd->File_Dict->Dump_filename, myid, ntimestep);
        }
        else{
            sprintf(current_filename, "%s_%06d.vtk",rcfd->File_Dict->Dump_filename, ntimestep);
        }

        fout = fopen(current_filename, "wt");
        if(fout){
            // TODO: single file output versions
            dump_vtk_header(rcfd, fout);
            dump_vtk_topo(rcfd, fout);
            dump_vtk_data(rcfd, fout);
            fclose(fout);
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
