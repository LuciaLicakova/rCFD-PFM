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

void rcfd_open();
int  rcfd_register_user_function(const char *udf, void (*callback)(void));
void rcfd_init(int mode);
void rcfd_read_db();
void rcfd_run();
void rcfd_close();

#ifdef __cplusplus
}
#endif

#endif // RCFD_LIBRARY
