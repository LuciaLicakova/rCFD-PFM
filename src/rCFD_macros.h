#ifndef RCFD_MACROS
#define RCFD_MACROS

#include "rCFD.h"

/* (C)  2021-22
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

#if 1   /* global definitions */

    #define     STR_HELPER(x) #x
    #define     STR(x) STR_HELPER(x)

    #define     RCFD_VERSION_MAJOR  24
    #define     RCFD_VERSION_MINOR  06
    #define     RCFD_VERSION_PATCH  0
    #define     RCFD_VERSION_STRING "rCFD " STR(RCFD_VERSION_MAJOR) "." STR(RCFD_VERSION_MINOR) "." STR(RCFD_VERSION_PATCH)

    #define     CLOCKTIME                       clock
    #define     REPORT_BUFFER_SIZE              1024
    #define     MAX_NODES_PER_CELL_RCFD         8
    #define     MAX_FACES_PER_POLY_CELL_RCFD    256

#endif

#if 1   /* indices */

    #define     _CELL_DICT(i_layer)             rcfd->Topo_Dict->Cell_Dict[i_layer]
    #define     _FACE_DICT(i_layer)             rcfd->Topo_Dict->Face_Dict[i_layer]
    #define     _NODE_DICT(i_layer)             rcfd->Topo_Dict->Node_Dict[i_layer]

    #define     _C(i_layer)                     rcfd->Topo->Cell[i_layer]
    #define     _F(i_layer)                     rcfd->Topo->Face[i_layer]
    #define     _N(i_layer)                     rcfd->Topo->Node[i_layer]

#endif

#if 1   /* macros for rCFD_prep (mostly Fluent - specific) */

    /* rCFD_write_Tracer_Positions */

    #define     NO_ROI_DEFINED                  (rcfd->Tracer_Dict->region_of_interest_exists == 0)

    #define     X_IN_ROI                        ((x[0] > rcfd->Tracer_Dict->ROI_x_min) && (x[0] < rcfd->Tracer_Dict->ROI_x_max))
    #define     Y_IN_ROI                        ((x[1] > rcfd->Tracer_Dict->ROI_y_min) && (x[1] < rcfd->Tracer_Dict->ROI_y_max))
    #define     Z_IN_ROI                        ((x[2] > rcfd->Tracer_Dict->ROI_z_min) && (x[2] < rcfd->Tracer_Dict->ROI_z_max))

    #define     CELL_IN_ROI                     ((X_IN_ROI) && (Y_IN_ROI) && (Z_IN_ROI))

    /* rCFD_update_Tracers */

    #define     TRACER_JUST_STARTED                 (p->user[p_just_started] > 0.0)
    #define     NOT_TRACER_START_INTERVAL           (((N_TIME + (int)(rcfd->Solver_Dict->time_steps_per_monitoring_interval/2)) % rcfd->Solver_Dict->time_steps_per_monitoring_interval) != 0)
    #define     TOO_EARLY_TO_START_TRACERS          (CURRENT_TIME < rcfd->Solver_Dict->start_time_for_monitoring)
    #define     TRACER_DATABASE_FULL                (rcfd->Tracer->frame_counter >= rcfd->Solver_Dict->number_of_frames)
    #define     TRACER_DATABASE_NOT_FULL            !(TRACER_DATABASE_FULL)
    #define     KILL_TRACER_BY_COARSE_GRAINING      (rand_real > (1./(double)rcfd->Tracer_Dict->coarse_graining))
    #define     EXCESS_TRACER_CELL_CROSSING_TIME    (_C(i_layer).crossing_time[i_phase][i_cell] > (2. * rcfd->Solver_Dict->global_time_step))
    #define     TRACER_HAS_CROSSED_CELL_BORDER      ((int)p->user[p_c_old] != i_cell)
    #define     TRACER_FROM_SLOW_CELL               (p->user[p_time_ratio] > 1.0)
    #define     TRACER_NOT_STORED_YET               (p->user[p_invalid] < 1.0)
    #define     TRACER_JUST_KILLED                  (p->user[p_invalid] > 0.0)
    #define     TRACER_INVALID                      (p->user[p_invalid] > 0.0)
    #define     TRACER_STILL_ALIVE                  (p->user[p_invalid] < 1.0)
    #define     TRACER_LIFETIME_EXPIRED             ((CURRENT_TIME - p->user[p_start_time]) >= rcfd->Solver_Dict->global_time_step)

    /* rCFD_write_Norms */

    #define     NORMS_WRITE_INTERVAL                ((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0)
    #define     NORM_DATABASE_FULL                  (rcfd->Norms->frame_counter >= rcfd->Solver_Dict->number_of_frames)
    #define     NORM_DATABASE_NOT_FULL              !(NORM_DATABASE_FULL)

#endif

    #define     REGISTER_RCFD_UDF_DEFAULT(funcName) rcfd->rCFD_UDF->_##funcName = funcName##_default;

    #define     WRITE_FILE_DICT         (1<<0)
    #define     WRITE_SOLVER_DICT       (1<<1)
    #define     WRITE_PHASE_DICT        (1<<2)
    #define     WRITE_TRACER_DICT       (1<<3)
    #define     WRITE_CALIBRATION_DICT  (1<<4)
    #define     WRITE_NORM_DICT         (1<<5)
    #define     WRITE_REC_DICT          (1<<6)
    #define     WRITE_DATA_DICT         (1<<7)
    #define     WRITE_BALANCE_DICT      (1<<8)
    #define     WRITE_CELL_DICT         (1<<9)
    #define     WRITE_FACE_DICT         (1<<10)
    #define     WRITE_TOPO_DICT         (1<<11)
    #define     WRITE_DUMP_DICT         (1<<12)

#endif
