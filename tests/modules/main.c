/******************************************************************************
 * @file        main.c
 * @brief       Test application for transport-based rCFD lib.
 *
 * Run tests for a list of rCFD library modules.
 *
 * @copyright   (C) 2024
 *              Particulate Flow Modelling,
 *              Johannes Kepler University, Linz, Austria
 * @website     www.particulate-flow.at
 * @authors     Daniel Queteschiner
 *****************************************************************************/

#include <stdio.h>
#include <mpi.h>
#include "rCFD_library.h"


int main(int argc, char *argv[])
{
    int myid = -1; // MPI rank
    int compute_node_count = 0;
    void *myrcfd;

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &myid);
    MPI_Comm_size(MPI_COMM_WORLD, &compute_node_count);

    rcfd_open(argc, argv, MPI_COMM_WORLD, &myrcfd);

    rcfd_init(myrcfd, 1);

    int pass_test = 0;

    if(myid == 0) printf("\n");
    MPI_Barrier(MPI_COMM_WORLD);
    pass_test = rcfd_test_module(myrcfd, "parallel"); fflush(stdout);
    MPI_Barrier(MPI_COMM_WORLD);

    {
        if(pass_test != 0){
            printf("[%d] rCFD failed test 'parallel' failed with code %d\n", myid, pass_test);
        }
        else{
            printf("[%d] rCFD passed test 'parallel'\n", myid);
        }
        fflush(stdout);
    }

    if(myid == 0) printf("\n");
    MPI_Barrier(MPI_COMM_WORLD);
    pass_test = rcfd_test_module(myrcfd, "report"); fflush(stdout);
    MPI_Barrier(MPI_COMM_WORLD);

    {
        if(pass_test != 0){
            printf("[%d] rCFD failed test 'report' failed with code %d\n", myid, pass_test);
        }
        else{
            printf("[%d] rCFD passed test 'report'\n", myid);
        }
        fflush(stdout);
    }

    if(myid == 0) printf("\n");
    MPI_Barrier(MPI_COMM_WORLD);
    pass_test = rcfd_test_module(myrcfd, "memory"); fflush(stdout);
    MPI_Barrier(MPI_COMM_WORLD);

    {
        if(pass_test != 0){
            printf("[%d] rCFD failed test 'memory' failed with code %d\n", myid, pass_test);
        }
        else{
            printf("[%d] rCFD passed test 'memory'\n", myid);
        }
        fflush(stdout);
    }

    if(myid == 0) printf("\n");
    MPI_Barrier(MPI_COMM_WORLD);
    pass_test = rcfd_test_module(myrcfd, "topo"); fflush(stdout);
    MPI_Barrier(MPI_COMM_WORLD);

    {
        if(pass_test != 0){
            printf("[%d] rCFD failed test 'topo' failed with code %d\n", myid, pass_test);
        }
        else{
            printf("[%d] rCFD passed test 'topo'\n", myid);
        }
        fflush(stdout);
    }

    rcfd_close(myrcfd);

    MPI_Finalize();

    return 0;
}


