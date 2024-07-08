/******************************************************************************
 * @file        main.c
 * @brief       Parallel solver for standalone transport-based rCFD lib.
 *
 * Runs an rCFD simulation based on an already prepared database (including
 * topology information).
 *
 * @copyright   (C) 2024
 *              Particulate Flow Modelling,
 *              Johannes Kepler University, Linz, Austria
 * @website     www.particulate-flow.at
 * @authors     Daniel Queteschiner
 *****************************************************************************/

int myid = -1; // MPI rank
int compute_node_count = 0;

#include <stdio.h>
#include <math.h>
#include <mpi.h>

// helper macro for registering user defined functions
#define REGISTER_RCFD_UDF(funcName) \
        rcfd_register_user_function(handle, #funcName, (void(*)(void))funcName)

// substitute ANSYS Fluent macros/functions
#define RP_NODE         1
#define Message         printf
#define Message0        if(myid == 0) printf
#define node_zero       (0)
#define PRF_CSEND_INT(to, buffer, nelem, tag) \
    MPI_Send(buffer, nelem, MPI_INT, to, tag, MPI_COMM_WORLD)
#define PRF_CRECV_INT(from, buffer, nelem, tag) \
    MPI_Recv(buffer, nelem, MPI_INT, from, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
#define PRF_CSEND_REAL(to, buffer, nelem, tag) \
    MPI_Send(buffer, nelem, MPI_DOUBLE, to, tag, MPI_COMM_WORLD)
#define PRF_CRECV_REAL(from, buffer, nelem, tag) \
    MPI_Recv(buffer, nelem, MPI_DOUBLE, from, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
#define PRF_BCAST_INT(array, count, root) \
    MPI_Bcast(array, count, MPI_INT, root, MPI_COMM_WORLD)
#define PRF_BCAST_REAL(array, count, root) \
    MPI_Bcast(array, count, MPI_DOUBLE, root, MPI_COMM_WORLD)
#define PRF_GRSUM1(a)    prf_grsum1(a)
double prf_grsum1(double a) { MPI_Allreduce(MPI_IN_PLACE, &a, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD); return a; }

// user defined functions
#include "CFD_specific/rh_plant.h"
#include "rCFD_user.h"

int main(int argc, char *argv[])
{
    int i;
    int number_of_rCFD_episodes = 100;
    void *myrcfd;

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &myid);
    MPI_Comm_size(MPI_COMM_WORLD, &compute_node_count);

    if(compute_node_count != 32){

        Message0("Case must be run on 32 processes!\n");

        MPI_Finalize();

        return 0;
    }

    rcfd_open(argc, argv, MPI_COMM_WORLD, &myrcfd);

    user_register_functions(myrcfd);

    rcfd_init(myrcfd, 1);

    rcfd_read_db(myrcfd);

    for(i = 0; i < number_of_rCFD_episodes; ++i){

        rcfd_run(myrcfd);
    }

    rcfd_close(myrcfd);

    MPI_Finalize();

    return 0;
}


