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

    void topo_read(rCFD_type* rcfd)
    {
#if RP_NODE

        report_warning0(rcfd, RC_READ_DB, "topo_read: Not implemented yet!");
#endif
    }


#if RP_NODE

    double topo_cell_distance(rCFD_type* rcfd, const int i_layer, const int c0, const int c1)
    {
        int     i_dim;

        double  cell_distance;

        cell_distance = 0.0;

        loop_dim{

            cell_distance += (_C.x[c0][i_dim] - _C.x[c1][i_dim]) * (_C.x[c0][i_dim] - _C.x[c1][i_dim]);
        }

        cell_distance = sqrt(cell_distance);

        return cell_distance;
    }

    double topo_cell2point_distance(rCFD_type* rcfd, const int i_layer, const int c0, double* x)
    {
        int     i_dim;

        double  cell_distance;

        cell_distance = 0.0;

        loop_dim{

            cell_distance += (_C.x[c0][i_dim] - x[i_dim]) * (_C.x[c0][i_dim] - x[i_dim]);
        }

        cell_distance = sqrt(cell_distance);

        return cell_distance;
    }

    double topo_face_area(rCFD_type* rcfd, const int i_layer, const int i_face)
    {
        int     i_dim;

        double  face_area;

        face_area = 0.0;

        loop_dim{

            face_area += _F.area[i_face][i_dim] * _F.area[i_face][i_dim];
        }

        face_area = sqrt(face_area);

        return face_area;
    }

    // TODO move to rCFD_utilities.h

    double cell2cell_distance(rCFD_type* rcfd, const int i_layer, const int c0, const int c1)
    {
        double  cell_distance;

        cell_distance = 0.0;

    #if RP_NODE

        int     i_dim;

        loop_dim{

            cell_distance += (_C.x[c0][i_dim] - _C.x[c1][i_dim]) * (_C.x[c0][i_dim] - _C.x[c1][i_dim]);
        }

        cell_distance = sqrt(cell_distance);

    #endif

        return cell_distance;
    }

// TODO move to Topo_Dict
#define _topo_nnb_cell_skin_factor      3.0
#define _topo_max_number_of_nnb_cells   500
#define _topo_nnb_global_max_dist       0.05

    void topo_init_nb_cells(rCFD_type *rcfd, const short i_layer)
    {

#if 1   // local vars

        int     i_face, i_cell, i_nb, i_nnb, i_tmp;

        int     c0, c1, nb_cell, nnb_cell, number_of_nnb_cells, old_number_of_nnb_cells, min_index;

        int     *list_of_int = NULL, *marker = NULL;

        double  dist, max_dist, tmp;

        double  *list_of_dist = NULL;
#endif

        // loop faces and accumulate _C.number_of_nb_cells, allocate per-cell nb lists
        {
            _C.number_of_nb_cells = (int*)malloc(_Cell_Dict.number_of_cells * sizeof(int));
            _C.nb_cell = (int**)malloc(_Cell_Dict.number_of_cells * sizeof(int*));

            loop_cells{

                _C.number_of_nb_cells[i_cell] = 0;
                _C.nb_cell[i_cell] = NULL;
            }

            loop_faces{

                c0 = _F.c0[i_face];
                c1 = _F.c1[i_face];

                _C.number_of_nb_cells[c0]++;
                _C.number_of_nb_cells[c1]++;
            }

            loop_cells{

                _C.nb_cell[i_cell] = (int*)malloc(_C.number_of_nb_cells[i_cell] * sizeof(int));

                loop_nb_cells(i_cell){

                    _C.nb_cell[i_cell][i_nb] = -1;
                }
            }

        }

        // loop faces and fill per-cell nb lists
        {
            loop_faces{

                c0 = _F.c0[i_face];
                c1 = _F.c1[i_face];

                // c1 is nb of c0
                {
                    i_nb = 0;

                    while((i_nb < _C.number_of_nb_cells[c0]) && (_C.nb_cell[c0][i_nb] > -1)) i_nb++;

                    if(i_nb == _C.number_of_nb_cells[c0]){

                        report_error(rcfd, RC_READ_DB, "topo_init_nb_cells [%d]: i_nb exceeds number_of_nb_cells", myid);

                        return;
                    }

                    _C.nb_cell[c0][i_nb] = c1;
                }

                // c0 is nb of c1
                {
                    i_nb = 0;

                    while((i_nb < _C.number_of_nb_cells[c1]) && (_C.nb_cell[c1][i_nb] > -1)) i_nb++;

                    if(i_nb == _C.number_of_nb_cells[c1]){

                        report_error(rcfd, RC_READ_DB, "topo_init_nb_cells [%d]: i_nb exceeds number_of_nb_cells", myid);

                        return;
                    }

                    _C.nb_cell[c1][i_nb] = c0;
                }
            }
        }

        // loop nb_cells and get nnb cells
        if(rcfd->Solver_Dict->mode == preparation_mode){
            // alocate and init field vars
            {
                _C.number_of_nnb_cells = (int*)malloc(_Cell_Dict.number_of_cells * sizeof(int));

                _C.nnb_cell = (int**)malloc(_Cell_Dict.number_of_cells * sizeof(int*));

                marker = (int*)malloc(_Cell_Dict.number_of_cells * sizeof(int));
            }

            loop_cells{

                for(i_tmp = 0; i_tmp < _Cell_Dict.number_of_cells; i_tmp++) marker[i_tmp] = -1.0;

                // max_dist of nb_cells to i_cell
                {
                    max_dist = 0.0;

                    loop_nb_cells(i_cell){

                        nb_cell = _C.nb_cell[i_cell][i_nb];

                        dist = cell2cell_distance(rcfd, i_layer, i_cell, nb_cell);

                        if(dist > max_dist) max_dist = dist;
                    }

                    max_dist *= _topo_nnb_cell_skin_factor;

                    //max_dist = _topo_nnb_global_max_dist;
                }

                // aloc list_of_int, look for nnb_cells of i_cell
                {
                    list_of_int = (int*)malloc(_topo_max_number_of_nnb_cells * sizeof (int));

                    for(i_nnb = 0; i_nnb < _topo_max_number_of_nnb_cells; i_nnb++){

                        list_of_int[i_nnb] = -1;
                    }

                    old_number_of_nnb_cells = 0;

                    number_of_nnb_cells = _C.number_of_nb_cells[i_cell];

                    loop_nb_cells(i_cell){

                        list_of_int[i_nb] = _C.nb_cell[i_cell][i_nb];   // list_of_int temporaly hosts nnb cell ids
                    }

                    while((old_number_of_nnb_cells != number_of_nnb_cells) && (number_of_nnb_cells < _topo_max_number_of_nnb_cells)){

                        old_number_of_nnb_cells = number_of_nnb_cells;

                        i_tmp = number_of_nnb_cells;

                        for(i_nnb = 0; i_nnb < number_of_nnb_cells; i_nnb ++){  // loop temporaly list of nnb cells

                            nnb_cell = list_of_int[i_nnb];

                            loop_nb_cells(nnb_cell){    // loop nb neighbors of nnb cell

                                nb_cell = _C.nb_cell[nnb_cell][i_nb];

                                if( (nb_cell != i_cell) &&

                                    (marker[nb_cell] < 0) &&    // new nnb cell

                                    (cell2cell_distance(rcfd, i_layer, i_cell, nb_cell) < max_dist))    // not too far away
                                {
                                    if(i_tmp < _topo_max_number_of_nnb_cells)

                                        list_of_int[i_tmp] = nb_cell;

                                    marker[nb_cell] = 1;

                                    i_tmp ++;
                                }
                            }
                        }

                        number_of_nnb_cells = i_tmp;
                    }
                }

                // fill nnb_cell list of i_cell, free list_of_int
                {

                    _C.number_of_nnb_cells[i_cell] = number_of_nnb_cells;

                    _C.nnb_cell[i_cell] = (int*)malloc(number_of_nnb_cells * sizeof(int));

                    for(i_nnb = 0; i_nnb < number_of_nnb_cells; i_nnb++){

                        _C.nnb_cell[i_cell][i_nnb] = list_of_int[i_nnb];
                    }

                    free(list_of_int);
                }

                // sort nnb list
                {
                    list_of_dist = (double*)malloc(number_of_nnb_cells * sizeof(double));

                    loop_nnb_cells(i_cell){

                        nnb_cell = _C.nnb_cell[i_cell][i_nnb];

                        list_of_dist[i_nnb] = cell2cell_distance(rcfd, i_layer, i_cell, nnb_cell);
                    }

                    // sort according to dist
                    for(i_nnb = 0; i_nnb < (number_of_nnb_cells - 1); i_nnb++){

                        min_index = i_nnb;

                        for(i_nb = i_nnb + 1; i_nb < number_of_nnb_cells; i_nb++){

                            if(list_of_dist[min_index] > list_of_dist[i_nb]){

                                tmp = list_of_dist[min_index];

                                list_of_dist[min_index] = list_of_dist[i_nb];

                                list_of_dist[i_nb] = tmp;
                            }
                        }
                    }

                    free(list_of_dist);
                }
            }

            free(marker);
        }

        else{

            _C.number_of_nnb_cells = NULL;

            _C.nnb_cell = NULL;
        }
    }

    void topo_init_bounding_box(rCFD_type *rcfd, const short i_layer)
    {
#if 1   // local vars

        int     i_cell, i_dim;

        double  x_min_node[3], x_max_node[3], x_min_global[3], x_max_global[3];
#endif

        // loop cells and get min/max coord'sb_type
        {
            loop_dim{

                x_min_node[i_dim] =   1.0e10;
                x_max_node[i_dim] = - 1.0e10;
            }

            loop_cells{

                loop_dim{

                    if(x_min_node[i_dim] > _C.x[i_cell][i_dim]) x_min_node[i_dim] = _C.x[i_cell][i_dim];
                    if(x_max_node[i_dim] < _C.x[i_cell][i_dim]) x_max_node[i_dim] = _C.x[i_cell][i_dim];
                }
            }

            loop_dim{

                x_min_global[i_dim] = PRF_GRLOW1(x_min_node[i_dim]);
                x_max_global[i_dim] = PRF_GRHIGH1(x_max_node[i_dim]);
            }
        }

        // allocate and set _C bounding box vars
        {
            _C.x_min_node = (double*)malloc(3 * sizeof(double));
            _C.x_max_node = (double*)malloc(3 * sizeof(double));
            _C.x_min_global = (double*)malloc(3 * sizeof(double));
            _C.x_max_global = (double*)malloc(3 * sizeof(double));

            loop_dim{

                _C.x_min_node[i_dim] = x_min_node[i_dim];
                _C.x_max_node[i_dim] = x_max_node[i_dim];
                _C.x_min_global[i_dim] = x_min_global[i_dim];
                _C.x_max_global[i_dim] = x_max_global[i_dim];
            }
        }
    }
#endif

#endif
