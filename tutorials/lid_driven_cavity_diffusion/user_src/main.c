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

#include <stdio.h>
#include <mpi.h>

// helper macro for registering user defined functions
#define REGISTER_RCFD_UDF(funcName) \
        rcfd_register_user_function(handle, #funcName, (void(*)(void))funcName)

// substitute ANSYS Fluent macros/functions
#define RP_NODE  1

// user defined functions
#include "rCFD_user_val.h"

int main(int argc, char *argv[])
{
    int i;
    int myid = -1; // MPI rank
    int compute_node_count = 0;
    void *myrcfd;

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &myid);
    MPI_Comm_size(MPI_COMM_WORLD, &compute_node_count);

    if(compute_node_count != 8){

        if(myid == 0) printf("Case must be run on 8 processes!\n");

        MPI_Finalize();

        return 0;
    }

    rcfd_open(argc, argv, MPI_COMM_WORLD, &myrcfd);

    user_register_functions(myrcfd);

    rcfd_init(myrcfd, 1);

    rcfd_read_db(myrcfd);

    for(i = 0; i < 75; ++i){

        rcfd_run(myrcfd);
    }

    rcfd_close(myrcfd);

    MPI_Finalize();

    return 0;
}


