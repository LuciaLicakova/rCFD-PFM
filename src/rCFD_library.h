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

#ifdef __cplusplus
extern "C" {
#endif

int  rcfd_register_user_function(const char *udf, void (*callback)(void));

#ifdef __cplusplus
}
#endif

#endif // RCFD_LIBRARY
