#ifndef RCFD_TOPO
#define RCFD_TOPO

#include "rCFD_types.h"
#include "rCFD_macros.h"
#include "rCFD_report.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void topo_read(rCFD_type* rcfd)
    {
#if RP_NODE

        report_warning0(rcfd, RC_READ_DB, "topo_read: Not implemented yet !\n");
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
#endif

#endif
