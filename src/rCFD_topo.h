#ifndef RCFD_TOPO
#define RCFD_TOPO

#include "rCFD_globals.h"
#include "rCFD_macros.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void topo_read(void)
    {
#if RP_NODE

        Message0("\n\nWARNING topo_read: Not implemented yet !\n");
#endif      
    }

    
#if RP_NODE

    double topo_cell_distance(const int i_layer, const int c0, const int c1)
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
    
    double topo_face_area(const int i_layer, const int i_face)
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
