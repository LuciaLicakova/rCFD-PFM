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

    void topo_init_nb_cells(rCFD_type *rcfd, const short i_layer)
    {
#if 1   // local vars
    
        int     i_face, i_cell, i_nb;

        int     c0, c1;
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
