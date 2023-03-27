#ifndef RCFD_LIBRARY
#define RCFD_LIBRARY

/* (C) 2023
    Daniel Queteschiner
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

/*
   C-style library interface to rCFD
*/

#if defined(RCFD_LIB_MPI)
#include <mpi.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

// main flow control methods
#if defined(RCFD_LIB_MPI)
void rcfd_open(int argc, char **argv, MPI_Comm comm, void **ptr);
#endif
void rcfd_open_no_mpi(int argc, char **argv, void **ptr);
int  rcfd_register_user_function(void *handle, const char *udf, void (*callback)(void));
void rcfd_init(void *handle, int mode);
void rcfd_read_db(void *handle);
void rcfd_run(void *handle);
void rcfd_close(void *handle);

#ifdef __cplusplus
}
#endif

#endif // RCFD_LIBRARY
