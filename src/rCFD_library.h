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

// setter methods
// for _Dict_type
// layer,phase, data = -1 if not applicable
int rcfd_set_dict_property_i    (void *handle, const char *dict, int layer, int phase, int data, const char *key, int value);
int rcfd_set_dict_property_r    (void *handle, const char *dict, int layer, int phase, int data, const char *key, double value);
int rcfd_set_dict_property_r_3d (void *handle, const char *dict, int layer, int phase, int data, const char *key, double *value);
int rcfd_set_dict_property_s    (void *handle, const char *dict, int layer, int phase, int data, const char *key, const char *value);

#ifdef __cplusplus
}
#endif

#endif // RCFD_LIBRARY
