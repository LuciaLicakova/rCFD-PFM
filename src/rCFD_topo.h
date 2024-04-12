#ifndef RCFD_TOPO
#define RCFD_TOPO

#include "rCFD_types.h"
#include "rCFD_macros.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    int topo_read_cell_count(rCFD_type* rcfd)
    {
        int     number_of_cells = 0;

#if RP_NODE
        FILE    *f_topo = NULL;
        char    filename[80];
        int     number_of_faces = 0;
        int     number_of_nodes = 0;

        snprintf(filename, 80, "%s_%d", rcfd->File_Dict->Topo_filename, myid);

        f_topo = fopen(filename, "r");

        if(f_topo == NULL){

            report_info(rcfd, RC_INITIALIZE, "[%d] topo_read_cell_count: failed to open: '%s'. "
                                                "Expecting topology to be set via user functions.",
                                                myid, filename);

            return 0;
        }

        fscanf(f_topo, "%d %d %d \n", &number_of_cells, &number_of_faces, &number_of_nodes);

        fclose(f_topo);

#endif

        return number_of_cells;
    }


    int topo_read_face_count(rCFD_type* rcfd)
    {
        int     number_of_faces = 0;

#if RP_NODE
        FILE    *f_topo = NULL;
        char    filename[80];
        int     number_of_cells = 0;
        int     number_of_nodes = 0;

        snprintf(filename, 80, "%s_%d", rcfd->File_Dict->Topo_filename, myid);

        f_topo = fopen(filename, "r");

        if(f_topo == NULL){

            report_info(rcfd, RC_INITIALIZE, "[%d] topo_read_face_count: failed to open: '%s'. "
                                                "Expecting topology to be set via user functions.",
                                                myid, filename);

            return 0;
        }

        fscanf(f_topo, "%d %d %d \n", &number_of_cells, &number_of_faces, &number_of_nodes);

        fclose(f_topo);

#endif

        return number_of_faces;
    }


    int topo_read_node_count(rCFD_type* rcfd)
    {
        int     number_of_nodes = 0;

#if RP_NODE
        FILE    *f_topo = NULL;
        char    filename[80];
        int     number_of_cells = 0;
        int     number_of_faces = 0;

        snprintf(filename, 80, "%s_%d", rcfd->File_Dict->Topo_filename, myid);

        f_topo = fopen(filename, "r");

        if(f_topo == NULL){

            report_info(rcfd, RC_INITIALIZE, "[%d] topo_read_node_count: failed to open: '%s'. "
                                                "No node information will be available in data dump.",
                                                myid, filename);

            return 0;
        }

        fscanf(f_topo, "%d %d %d \n", &number_of_cells, &number_of_faces, &number_of_nodes);

        fclose(f_topo);

#endif

        return number_of_nodes;
    }


    int topo_read_cells(rCFD_type* rcfd, int i_layer, FILE *f_topo, int number_of_cells)
    {
#if RP_NODE
        int i_cell;
        int number_of_int_cells = 0;
        int host;

        if(_CELL_DICT(i_layer).number_of_cells > 0 && _CELL_DICT(i_layer).number_of_cells != number_of_cells){

            report_info(rcfd, RC_INITIALIZE, "[%d] topo_read_cells: mismatch of cell count in Cell_Dict (%d) and Topo file (%d)."
                                                "Expecting topology to be set via user functions",
                                                myid, _CELL_DICT(i_layer).number_of_cells, number_of_cells);

            fclose(f_topo);
            return -1;
        }

        _CELL_DICT(i_layer).number_of_cells = number_of_cells;

        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

            fscanf(f_topo, "%le %le %le %le %d \n", &_C(i_layer).x[i_cell][0], &_C(i_layer).x[i_cell][1], &_C(i_layer).x[i_cell][2], &_C(i_layer).volume[i_cell], &host);

            if(host == myid){

                ++number_of_int_cells;
            }
        }

        _CELL_DICT(i_layer).number_of_int_cells = number_of_int_cells;

        _CELL_DICT(i_layer).number_of_ext_cells = number_of_cells - number_of_int_cells;
#endif
        return 0;
    }


    int topo_read_faces(rCFD_type* rcfd, int i_layer, FILE *f_topo, int number_of_faces)
    {
#if RP_NODE
        int i_face;
        int number_of_int_faces = 0;

        _FACE_DICT(i_layer).number_of_faces = number_of_faces;

        for(i_face = 0; i_face < _FACE_DICT(i_layer).number_of_faces; i_face++){

            fscanf(f_topo, "%d %d %le %le %le \n", &_F(i_layer).c0[i_face], &_F(i_layer).c1[i_face], &_F(i_layer).area[i_face][0], &_F(i_layer).area[i_face][1], &_F(i_layer).area[i_face][2]);

            if(_F(i_layer).c1[i_face] < _CELL_DICT(i_layer).number_of_int_cells){ // c0 is always internal

                ++number_of_int_faces;
            }
        }

        _FACE_DICT(i_layer).number_of_int_faces = number_of_int_faces;

        _FACE_DICT(i_layer).number_of_ext_faces = number_of_faces - number_of_int_faces;
#endif
        return 0;
    }


    int topo_read_nodes(rCFD_type* rcfd, int i_layer, FILE *f_topo, int number_of_nodes)
    {
#if RP_NODE
        if(_NODE_DICT(i_layer).number_of_nodes != number_of_nodes){
            report_error(rcfd, RC_INITIALIZE, "[%d] topo_read_nodes: inconsistent cell node count. "
                                                "Cell node information will not be available for dump.",
                                                myid);

            _NODE_DICT(i_layer).number_of_nodes = -1;
            fclose(f_topo);
            return -1;
        }

        if(number_of_nodes > 0){

            int i_cell;
            int i_node;
            int number_of_cell_nodes;

            // read node positions
            for(i_node = 0; i_node < _NODE_DICT(i_layer).number_of_nodes; ++i_node){

                fscanf(f_topo, "%le %le %le \n", &_N(i_layer).x[i_node][0], &_N(i_layer).x[i_node][1], &_N(i_layer).x[i_node][2]);
            }

            // read cell type and node IDs
            for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

                fscanf(f_topo, "%d ", &_C(i_layer).type[i_cell]);

                number_of_cell_nodes = 0;

                switch(_C(i_layer).type[i_cell]){

                case CT_VERTEX:
                    number_of_cell_nodes = 1;
                    break;
                case CT_TRIANGLE:
                    number_of_cell_nodes = 3;
                    break;
                case CT_QUADRILATERAL:
                case CT_TETRAHEDRON:
                    number_of_cell_nodes = 4;
                    break;
                case CT_PYRAMID:
                    number_of_cell_nodes = 5;
                    break;
                case CT_WEDGE:
                    number_of_cell_nodes = 6;
                    break;
                case CT_HEXAHEDRON:
                    number_of_cell_nodes = 8;
                    break;
                default:
                    report_error(rcfd, RC_INITIALIZE, "[%d] topo_read_nodes: unknown cell type '%d' for cell %d. "
                                                        "Cell node information will not be available for dump.",
                                                        myid, _C(i_layer).type, i_cell);

                    _NODE_DICT(i_layer).number_of_nodes = -1;
                    fclose(f_topo);
                    return -1;
                }

                _C(i_layer).number_of_nodes[i_cell] = number_of_cell_nodes;

                if(i_cell < _CELL_DICT(i_layer).number_of_int_cells)
                    _NODE_DICT(i_layer).number_of_int_node_references += number_of_cell_nodes;
                else
                    _NODE_DICT(i_layer).number_of_ext_node_references += number_of_cell_nodes;

                for(i_node = 0; i_node < number_of_cell_nodes; ++i_node){

                    fscanf(f_topo, "%d ", &_C(i_layer).nodes[i_cell][i_node]);
                }

                fscanf(f_topo, "\n");
            }
        }
#endif
        return 0;
    }


    void topo_read(rCFD_type* rcfd)
    {
#if RP_NODE
        FILE    *f_topo = NULL;
        int     i_layer = 0;
        int     number_of_cells = 0;
        int     number_of_faces = 0;
        int     number_of_nodes = 0;

        // open topo file
        {
            char    filename[80];

            snprintf(filename, 80, "%s_%d", rcfd->File_Dict->Topo_filename, myid);

            f_topo = fopen(filename, "r");

            if(f_topo == NULL){

                report_info(rcfd, RC_INITIALIZE, "[%d] topo_read: failed to open '%s'. "
                                                    "Expecting topology to be set via user functions",
                                                    myid, filename);

                return;
            }
        }

        fscanf(f_topo, "%d %d %d \n", &number_of_cells, &number_of_faces, &number_of_nodes);

        // read cell data
        if(topo_read_cells(rcfd, i_layer, f_topo, number_of_cells) < 0)
            return;

        // read face data
        if(topo_read_faces(rcfd, i_layer, f_topo, number_of_faces) < 0)
            return;

        // read cell node data
        if(topo_read_nodes(rcfd, i_layer, f_topo, number_of_nodes) < 0)
            return;

        // close topo file
        fclose(f_topo);
#endif
    }


#if RP_NODE

    double topo_cell_distance(rCFD_type* rcfd, const int i_layer, const int c0, const int c1)
    {
        int     i_dim;

        double  cell_distance;

        cell_distance = 0.0;

        //loop_dim
        for(i_dim = 0; i_dim < 3; i_dim++){

            cell_distance += (_C(i_layer).x[c0][i_dim] - _C(i_layer).x[c1][i_dim]) * (_C(i_layer).x[c0][i_dim] - _C(i_layer).x[c1][i_dim]);
        }

        cell_distance = sqrt(cell_distance);

        return cell_distance;
    }

    double topo_face_area(rCFD_type* rcfd, const int i_layer, const int i_face)
    {
        int     i_dim;

        double  face_area;

        face_area = 0.0;

        //loop_dim
        for(i_dim = 0; i_dim < 3; i_dim++){

            face_area += _F(i_layer).area[i_face][i_dim] * _F(i_layer).area[i_face][i_dim];
        }

        face_area = sqrt(face_area);

        return face_area;
    }
#endif

#endif
