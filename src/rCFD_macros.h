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

    #define     CLOCKTIME                       clock
    #define     REPORT_BUFFER_SIZE              1024

#endif

#define ALLOW_OLD_RCFD_MACROS
#ifdef ALLOW_OLD_RCFD_MACROS
#if 1   /* loops */

    #define     loop_cells                      for(i_cell = 0; i_cell < _Cell_Dict.number_of_cells; i_cell++)
    #define     loop_int_cells                  for(i_cell = 0; i_cell < _Cell_Dict.number_of_int_cells; i_cell++)

    #define     loop_data                       for(i_data = 0; i_data < rcfd->Phase_Dict[i_phase].number_of_data; i_data++)

    #define     loop_dim                        for(i_dim = 0; i_dim < 3; i_dim++)

    #define     loop_faces                      for(i_face = 0; i_face < _Face_Dict.number_of_faces; i_face++)

    #define     loop_frames                     for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++)

    #define     loop_nb_cells(i_cell)           for(i_nb = 0; i_nb < _C(i_layer).number_of_nb_cells[i_cell]; i_nb++)
    #define     loop_nnb_cells(i_cell)          for(i_nnb = 0; i_nnb < _C(i_layer).number_of_nnb_cells[i_cell]; i_nnb++)

    #define     loop_phases                     for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++)
#endif
#endif // ALLOW_OLD_RCFD_MACROS

#if 1   /* indices */

#ifdef ALLOW_OLD_RCFD_MACROS
    #define     _Cell_Dict                      rcfd->Topo_Dict->Cell_Dict[i_layer]
    #define     _Face_Dict                      rcfd->Topo_Dict->Face_Dict[i_layer]

    #define     _i_balance                      i_phase][i_data
#endif
    #define     _CELL_DICT(i_layer)             rcfd->Topo_Dict->Cell_Dict[i_layer]
    #define     _FACE_DICT(i_layer)             rcfd->Topo_Dict->Face_Dict[i_layer]

    #define     _C(i_layer)                     rcfd->Topo->Cell[i_layer]
    #define     _F(i_layer)                     rcfd->Topo->Face[i_layer]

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

#endif
