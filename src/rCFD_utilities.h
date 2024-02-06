#ifndef RCFD_UTILITIES_H
#define RCFD_UTILITIES_H

/* (C) 2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

/**
 * @brief calculates distance between point and cell center
 *
 * @param rcfd      pointer to previously created rCFD instance
 * @param i_layer   grid layer
 * @param i_cell    cell index
 * @param x         pointer to point coordinates
 * @return          distance or -1 if no RP_NODE or invalid args
 */
double cell2point_distance(rCFD_type* rcfd, const int i_layer, const int i_cell, double* x)
{
#if RP_NODE

    // check args
    {
        if(!rcfd) return -1.0;

        if((i_layer < 0) || (i_layer >= rcfd->Solver_Dict->number_of_layers)) return -1.0;

        if((i_cell < 0) || (i_cell >= _CELL_DICT(i_layer).number_of_cells)) return -1.0;

        if(!x) return -1.0;
    }

    int     i_dim;

    double  cell_distance = 0.0;

    for(i_dim = 0; i_dim < 3; i_dim++){

        cell_distance += (_C(i_layer).x[i_cell][i_dim] - x[i_dim]) * (_C(i_layer).x[i_cell][i_dim] - x[i_dim]);
    }

    cell_distance = sqrt(cell_distance);

    return cell_distance;

#else

    return -1.0;

#endif
}

/**
 * @brief calculates distance between cell centers
 *
 * @param rcfd      pointer to previously created rCFD instance
 * @param i_layer   specifies the cell layer
 * @param c0        specifies the first cell index
 * @param c1        specifies the second cell index
 * @return          distance between cell centers
 */
double cell2cell_distance(rCFD_type* rcfd, const int i_layer, const int c0, const int c1)
{
#if RP_NODE
    int     i_dim;

    double  cell_distance = 0.0;

    for(i_dim = 0; i_dim < 3; i_dim++){

        cell_distance += (_C(i_layer).x[c0][i_dim] - _C(i_layer).x[c1][i_dim]) * (_C(i_layer).x[c0][i_dim] - _C(i_layer).x[c1][i_dim]);
    }

    cell_distance = sqrt(cell_distance);

    return cell_distance;
#endif

    return -1.0;
}

/**
 * @brief calculates vector alignement (ab/|a|)
 *
 * @param a_vec first vector
 * @param b_vec second vector
 * @return      vector alignment or 0 if invalid args
 */
double vector_alignment(double* a_vec, double* b_vec)
{
    if((!a_vec) || (!b_vec)) return 0.0;

    int     i_dim;

    double  ab, a;

    ab = 0.0; a = 0.0;

    for(i_dim = 0; i_dim < 3; i_dim++){

        ab += a_vec[i_dim] * b_vec[i_dim];

        a += a_vec[i_dim] * a_vec[i_dim];
    }

    a = sqrt(a);

    // return the length of b_vec projected onto a_vec
    if(a > 0.0) return ab / a;

    return 0.0;
}

/**
 * @brief calculates vector magnitude (|a|)
 *
 * @param a_vec vector
 * @return      vector magnitude or 0 if invalid args
 */
double vector_magnitude(double* a_vec)
{
    if(!a_vec) return 0.0;

    int i_dim;

    double magnitude = 0.0;

    for(i_dim = 0; i_dim < 3; i_dim++){

        magnitude += a_vec[i_dim] * a_vec[i_dim];
    }

    return sqrt(magnitude);
}

/**
 * @brief calculates vector magnitude (a x b)
 *
 * @param a_vec 1st vector
 * @param b_vec 2nd vector
 * @param axb   vector cross product or NULL if invalid args
 */
void vector_cross_product(double* a_vec, double* b_vec, double* axb)
{
    if((!a_vec) || (!b_vec)){

        axb = NULL;

        return;
    }

    axb[0] =  a_vec[1] * b_vec[2] - a_vec[2] * b_vec[1];
    axb[1] = -a_vec[0] * b_vec[2] + a_vec[2] * b_vec[0];
    axb[2] =  a_vec[0] * b_vec[1] - a_vec[1] * b_vec[0];

    return;
}

/**
 * @brief calculates inverse of matrix M
 *
 * @param M     pointer to matrix
 * @param M_inv pointer to inverse matrix
 * @return      determinant or 0 if invalid args
 */
double inverse_3x3(double** M, double** M_inv)
{
    if((!M) || (!M_inv)) return 0;

    // taken from https://forgetcode.com/c/1781-inverse-matrix-of-3x3

    int     i, j;

    double  det = 0;

    for(i=0; i<3; i++)  det += (M[0][i]*(M[1][(i+1)%3]*M[2][(i+2)%3] - M[1][(i+2)%3]*M[2][(i+1)%3]));

    if(det != 0.0)

        for(i=0; i<3; i++)

            for(j=0; j<3; j++)

                M_inv[j][i] = ((M[(i+1)%3][(j+1)%3] * M[(i+2)%3][(j+2)%3]) - (M[(i+1)%3][(j+2)%3]*M[(i+2)%3][(j+1)%3]))/ det;

    return det;
}

#endif
