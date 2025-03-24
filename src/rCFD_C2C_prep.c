#include <stdio.h>

#include "udf.h"
#include "rCFD_library.h"
#include "rCFD_types.h"
#include "rCFD_macros.h"
#include "rCFD_fluent.h"
#include "rCFD_user.h"

/* (C)  2021
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/


/* Contents:

    rCFD_init_all

    rCFD_analyse_CFD

    rCFD_write_Tracer_Positions



    rcfd_init_tracers

    rCFD_update_Tracers

    rcfd_no_standard_drag

    rCFD_guide_Tracers

    rCFD_write_C2Cs


    rCFD_write_Norms

    rCFD_write_Rec

    rCFD_write_Topo

    rCFD_free_all
*/


// case-specific udf extensions
#if 1

    // #include "case-specific include files"

#if RP_NODE

#define DEBUG_CALIBRATION 0

#if DEBUG_CALIBRATION

    // in case of DEBUG_CALIBRATION intermediate fields (displacement, errors) are written to UDMIs

    enum{               // rCFD_user_vars

        u_cal_x,        // 0
        u_cal_y,
        u_cal_z,
        u_cal_dx,
        u_cal_dy,
        u_cal_dz,

        u_c2c0_x,       // 6
        u_c2c0_y,
        u_c2c0_z,
        u_c2c0_dx,
        u_c2c0_dy,
        u_c2c0_dz,

        u_c2c1_x,       // 12
        u_c2c1_y,
        u_c2c1_z,
        u_c2c1_dx,
        u_c2c1_dy,
        u_c2c1_dz,

        number_of_rCFD_user_vars
    };

#endif // DEBUG_CALIBRATION

    static int p_vars_used_by_case = 0;

    void case_specific_scalar_update(int i_fluent_cell, Thread *t, int initialize, Tracked_Particle *p){

        return;
    }

    double case_specific_body_forces(Tracked_Particle *p, int i){

        return 0.0;
    }

#endif // RP_NODE
#endif

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_init_all)
/*************************************************************************************/
{
    fluent_init_topo();

    rcfd_open_no_mpi(0, NULL, &myrcfd);

    rcfd_register_user_function(myrcfd, "user_init_cells",      (void(*)(void))fluent_init_cells);
    rcfd_register_user_function(myrcfd, "user_init_faces",      (void(*)(void))fluent_init_faces);
    rcfd_register_user_function(myrcfd, "user_init_cell_hosts", (void(*)(void))fluent_init_cell_hosts);

    user_register_functions(myrcfd);

    rcfd_init(myrcfd, 0);

    Message0("\n\n...rCFD_init_all_for_prep\n");
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_analyse_CFD)
/*************************************************************************************/
{
#if RP_NODE

#if 1   /* local vars */

    int         i_layer, i_phase, i_cell, i_fluent_cell, i_thread;

    int         time_steps_per_monitoring_interval, number_of_monitoring_steps;

    double      v_mag, dt_cross_min_global;

    double      *dt_cross_min, *dt_cross_max;

    Domain      *d = Get_Domain(1);

    Thread      *t = NULL, *t_phase = NULL;

#endif

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    i_layer = 0;

    /* 1. allocate & initialize dt_cross */
    {
        dt_cross_min = (double*)malloc(rcfd->Solver_Dict->number_of_phases * sizeof(double));
        dt_cross_max = (double*)malloc(rcfd->Solver_Dict->number_of_phases * sizeof(double));

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            dt_cross_min[i_phase] = 1.e10;
            dt_cross_max[i_phase] = -1.e10;
        }
    }

    /* 2. set C.average_velocity, C.crossing_time, dt_cross_min/max */
    thread_loop_c(t,d){ begin_c_loop_int(i_fluent_cell, t){

        i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

        i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            /* 2.1. set t_phase */
            {
                if(rcfd->Solver_Dict->number_of_phases == 1){

                    t_phase = t;
                }
                else if(THREAD_SUB_THREAD(t,i_phase) != NULL) {

                    t_phase = THREAD_SUB_THREAD(t,i_phase);
                }
                else{

                    Message("\nERROR myid %d rCFD_analyse_CFD THREAD_SUB_THREAD(t,i_phase) == NULL", myid);
                    return;
                }
            }

            /* 2.2. set C.average_velocity, C.crossing_time */
            {
                v_mag = sqrt( C_U(i_fluent_cell, t_phase) * C_U(i_fluent_cell, t_phase) +
                              C_V(i_fluent_cell, t_phase) * C_V(i_fluent_cell, t_phase) +
                              C_W(i_fluent_cell, t_phase) * C_W(i_fluent_cell, t_phase) );

                number_of_monitoring_steps = rcfd->Solver_Dict->analyse_CFD_count;

                _C(i_layer).average_velocity[i_phase][i_cell] = ((double)number_of_monitoring_steps * _C(i_layer).average_velocity[i_phase][i_cell] + v_mag) /
                    (double)(number_of_monitoring_steps + 1);

                if(_C(i_layer).average_velocity[i_phase][i_cell] > 0.0){

                    _C(i_layer).crossing_time[i_phase][i_cell] = _C(i_layer).grid_spacing[i_cell]/_C(i_layer).average_velocity[i_phase][i_cell];
                }
                else{

                    _C(i_layer).crossing_time[i_phase][i_cell] = 1.0e10; /* something large */
                }
            }

            /* 2.3 set dt_cross_min/max */
            {
                if((dt_cross_max[i_phase] < _C(i_layer).crossing_time[i_phase][i_cell]) && (_C(i_layer).crossing_time[i_phase][i_cell] < 1.e10)){

                    dt_cross_max[i_phase] = _C(i_layer).crossing_time[i_phase][i_cell];
                }

                if(dt_cross_min[i_phase] > _C(i_layer).crossing_time[i_phase][i_cell]){

                    dt_cross_min[i_phase] = _C(i_layer).crossing_time[i_phase][i_cell];
                }
            }
        }

    }end_c_loop_int(i_fluent_cell, t)}

    /* 3. recommend recurrence time-step width */
    {
        dt_cross_min_global = 1.e10;

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            dt_cross_max[i_phase] = PRF_GRHIGH1(dt_cross_max[i_phase]);
            dt_cross_min[i_phase] = PRF_GRLOW1(dt_cross_min[i_phase]);

            if(dt_cross_min[i_phase] < dt_cross_min_global){

                dt_cross_min_global = dt_cross_min[i_phase];
            }

            Message0("\n...rCFD_analyse_CFD: cell_crossing_time for phase %d (based on %d time-steps): [%e, %e] ... \n",
                i_phase, (rcfd->Solver_Dict->analyse_CFD_count + 1), dt_cross_min[i_phase], dt_cross_max[i_phase]);
        }

        time_steps_per_monitoring_interval = (int)(dt_cross_min_global * (double)rcfd->Solver_Dict->max_number_of_cells_per_time_step / CURRENT_TIMESTEP);

        if(time_steps_per_monitoring_interval < 1){

            time_steps_per_monitoring_interval = 1;

            Message0("\n... rCFD_analyse_CFD: WARNING: set monitoring interval = 1 ... \n");
        }

        Message0("\n...rCFD_analyse_CFD: Recommend %d time_steps_per_monitoring_interval (based on %d time-steps) ... \n",
            time_steps_per_monitoring_interval, (rcfd->Solver_Dict->analyse_CFD_count + 1));
    }

    /* 4. free local vars */
    {
        free(dt_cross_max);
        free(dt_cross_min);
    }

    rcfd->Solver_Dict->analyse_CFD_count++;

    rcfd->rCFD_UDF->_user_pre_proc(myrcfd);

#endif // RP_NODE
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_write_Tracer_Positions)
/*************************************************************************************/
{
#if RP_NODE
    Domain  *d=Get_Domain(1);
    Thread  *t;
    cell_t  c;

    int     number_of_start_positions, number_of_start_position_coords, total_number_of_start_postions;

    double  *start_position_coords = NULL, x[3];

    rCFD_type *rcfd = (rCFD_type*)myrcfd;
#endif // RP_NODE

    /* A: set Tracer_Dict, determine number of start_positions & allocate storage */
    {
#if RP_NODE

        number_of_start_positions = 0;

        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(c,t){

            C_CENTROID(x,c,t);

            if  (NO_ROI_DEFINED || CELL_IN_ROI){

                number_of_start_positions++;
            }

        }end_c_loop_int(c,t)}}

        number_of_start_positions *= rcfd->Solver_Dict->number_of_phases * rcfd->Tracer_Dict->number_of_Tracers_per_cell;

        total_number_of_start_postions = PRF_GISUM1(number_of_start_positions);

        number_of_start_position_coords = 3. * number_of_start_positions;

        start_position_coords = (double*)malloc( number_of_start_position_coords * sizeof(double));

        if(rcfd->Solver_Dict->report_priority == RP_NOTSET){

            Message("\nmyid %d number_of_start_positions %d", myid, number_of_start_positions);
        }
#endif // RP_NODE
    }

    /* B: determine position in cell, fill local start_position_coords */
    {
#if RP_NODE
        int i_arr, i_node, i_tracer, i_dim;
        double rand_real;
        int nodes_in_cell, n1_index, n2_index;
        double  x[3],n1[3],n2[3],x_n1[3],x_n2[3],p1[3],p2[3],p1_p2[3],p_start[3];
        Node *n;

        i_arr = 0;

        thread_loop_c(t,d){ if(FLUID_CELL_THREAD_P(t)){ begin_c_loop_int(c,t){

            C_CENTROID(x,c,t);

            if(NO_ROI_DEFINED || CELL_IN_ROI){

                for(i_tracer = 0; i_tracer < rcfd->Solver_Dict->number_of_phases * rcfd->Tracer_Dict->number_of_Tracers_per_cell; i_tracer++){

                    /* P1: Chose two nodes */
                    {
                        nodes_in_cell = 0;
                        c_node_loop(c,t,i_node) nodes_in_cell++;

                        rand_real = (double)rand()/(double)RAND_MAX;            /* [0..1] */
                        n1_index = (int)((double)(nodes_in_cell+1)*rand_real);  /* [0..nodes_in_cell] */
                        n2_index = n1_index;

                        while(n2_index == n1_index){

                            rand_real = (double)rand()/(double)RAND_MAX;
                            n2_index = (int)((double)(nodes_in_cell+1)*rand_real);
                        }

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            n1[i_dim]=0.; n2[i_dim]=0.;
                        }

                        c_node_loop(c,t,i_node){

                            if(i_node==n1_index) {n=C_NODE(c,t,i_node);n1[0]=NODE_X(n);n1[1]=NODE_Y(n);n1[2]=NODE_Z(n);}
                            if(i_node==n2_index) {n=C_NODE(c,t,i_node);n2[0]=NODE_X(n);n2[1]=NODE_Y(n);n2[2]=NODE_Z(n);}
                        }
                    }

                    /* P2: Chose two Points between Cell Center and Nodes (closer to nodes) */
                    {
                        NV_VV(x_n1,=,n1,-,x);
                        rand_real=(double)rand()/(double)RAND_MAX;
                        NV_V_VS(p1,=,x,+,x_n1,*,(1.-rand_real*rand_real));
                        NV_VV(x_n2,=,n2,-,x);
                        rand_real=(double)rand()/(double)RAND_MAX;
                        NV_V_VS(p2,=,x,+,x_n2,*,(1.-rand_real*rand_real));
                    }

                    /* P3: Chose final Point between P1 and P2 */
                    {
                        NV_VV(p1_p2,=,p2,-,p1);
                        rand_real=(double)rand()/(double)RAND_MAX;
                        NV_V_VS(p_start,=,p1,+,p1_p2,*,rand_real);

                        if(rcfd->Tracer_Dict->reverse_direction_on){

                            start_position_coords[i_arr] = x[0]; i_arr++;
                            start_position_coords[i_arr] = x[1]; i_arr++;
                            start_position_coords[i_arr] = x[2]; i_arr++;
                        }
                        else{

                            start_position_coords[i_arr] = p_start[0]; i_arr++;
                            start_position_coords[i_arr] = p_start[1]; i_arr++;
                            start_position_coords[i_arr] = p_start[2]; i_arr++;
                        }
                    }
                }
            }
        }end_c_loop_int(c,t)}}
#endif // RP_NODE
    }

    /* C: communicate to Node-0, which writes to file */
    {
#if RP_NODE

        if (myid > 0){

            PRF_CSEND_INT(node_zero, &number_of_start_position_coords, 1, myid);
            PRF_CSEND_REAL(node_zero, start_position_coords, number_of_start_position_coords, myid);

            free(start_position_coords);
        }

        if (myid == 0){

            int     i_node, number_of_lines, i_line;

            FILE    *f_out = fopen(rcfd->File_Dict->tracer_start_position_filename, "w");

            if(f_out == NULL){

                Message0("\n... ERROR: rCFD_write_tracer_start_pos: fo == NULL ...\n");
                return;
            }

            number_of_lines = number_of_start_position_coords/3;

            for(i_line = 0; i_line < number_of_lines; i_line++){

                fprintf(f_out,"(( ");
                fprintf(f_out,"%f %f %f", start_position_coords[i_line*3], start_position_coords[i_line*3+1], start_position_coords[i_line*3+2]);
                fprintf(f_out," 0. 0. 0. 1.e-6 273. 1.e-10 ))\n");
            }

            free(start_position_coords);

            compute_node_loop_not_zero(i_node){

                PRF_CRECV_INT(i_node, &number_of_start_position_coords, 1, i_node);

                start_position_coords=(double*)malloc(number_of_start_position_coords * sizeof(double));

                PRF_CRECV_REAL(i_node, start_position_coords, number_of_start_position_coords, i_node);

                number_of_lines = number_of_start_position_coords/3;

                for(i_line = 0; i_line < number_of_lines; i_line++){

                    fprintf(f_out,"(( ");
                    fprintf(f_out,"%f %f %f", start_position_coords[i_line*3], start_position_coords[i_line*3+1], start_position_coords[i_line*3+2]);
                    fprintf(f_out," 0. 0. 0. 1.e-6 273. 1.e-10 ))\n");
                }

                free(start_position_coords);
            }

            fclose(f_out);

            Message0("\n...rCFD_write_Tracer_Positions: wrote %d positions to %s ...\n",
                total_number_of_start_postions, rcfd->File_Dict->tracer_start_position_filename);
        }
#endif // RP_NODE
    }
}

/*************************************************************************************/
DEFINE_DPM_INJECTION_INIT(rcfd_init_tracers,I)
/*************************************************************************************/
{
#if RP_NODE

#if 1   /* local vars */

    Particle    *p;

    Domain      *d=Get_Domain(1);

    Thread      *t = NULL, *t_phase = NULL;

    cell_t      c;

    int         i_phase, i_phase_fluent, i_cell, i_fluent_cell, i_thread, i_fluent_thread;

    int         *number_of_valid_tracers = NULL, *number_of_invalid_tracers = NULL;

    double      rand_real;

#endif

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    /* 1. initialize particle vars */
    {
        int number_of_initialized_particles = 0;

        number_of_valid_tracers = (int*)malloc(rcfd->Solver_Dict->number_of_phases * sizeof(int));

        number_of_invalid_tracers = (int*)malloc(rcfd->Solver_Dict->number_of_phases * sizeof(int));

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            number_of_valid_tracers[i_phase] = 0;

            number_of_invalid_tracers[i_phase] = 0;
        }

        loop(p, I->p_init){

            p->user[p_just_started] =   1.0;

            p->user[p_start_time] =     CURRENT_TIME - CURRENT_TIMESTEP;

            p->user[p_invalid] =        0.0;

            t = P_CELL_THREAD(p);

            i_fluent_thread = THREAD_ID(t);

            i_fluent_cell = P_CELL(p);

            if(C_PART(i_fluent_cell, t) != myid){

                Message("\nWARNING: rcfd_init_tracers [%]: exterior start cell", myid);
            }

            i_thread = Fluent_Topo->global_cell_thread_id[i_fluent_thread];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

            p->user[p_c0] = (double)i_cell;

            p->user[p_node0] = (double)myid;

            /* set phase_id, phase_vof, in case vof==0 set tracer invalid */
            {
                i_phase = (number_of_initialized_particles % rcfd->Solver_Dict->number_of_phases);

                p->user[p_phase_id] = (double)i_phase;

                p->state.rho = rcfd->Phase_Dict[i_phase].density;

                if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof)){

                    c = P_CELL(p);

                    t = P_CELL_THREAD(p);

                    i_phase_fluent = fluent_get_phase_id(rcfd, i_phase);

                    t_phase = THREAD_SUB_THREAD(t, i_phase_fluent);

                    if(C_VOF(c, t_phase) > rcfd->Solver_Dict->vof_cutoff_limit){

                        p->user[p_phase_fraction] = C_VOF(c, t_phase);
                    }
                    else{

                        p->user[p_phase_fraction] = 0.0;

                        p->user[p_invalid] = 1.0;
                    }
                }
                else{

                    p->user[p_phase_fraction] = 1.0;
                }
            }

            /* in some cases (e.g. coarse graining, full database, monitoring hasn't started yet, ...),
               set tracers invalid */
            {
                rand_real = (double)rand()/(double)RAND_MAX;

                if((NOT_TRACER_START_INTERVAL) || (TOO_EARLY_TO_START_TRACERS) || (TRACER_DATABASE_FULL) || (KILL_TRACER_BY_COARSE_GRAINING)){

                    p->user[p_invalid] = 1.0;
                }

            }

            /* count valid and invalid tracers */
            {
                if(p->user[p_invalid] > 0.0){

                    number_of_invalid_tracers[i_phase]++;
                }
                else{

                    number_of_valid_tracers[i_phase]++;
                }
            }

            number_of_initialized_particles++;
        }
    }

    /* 2. upon first call, allocate Tracer.shifts */
    {

        int number_of_cells_in_partition;

        if(rcfd->Tracer->allocated == 0){

            number_of_cells_in_partition = 0;

            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(c,t){

                number_of_cells_in_partition++;

            }end_c_loop_int(c,t)}}

            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                /* allocate max. number of shifts,
                   multiply by 2  because of tracer splitting in slow cells
                   by default, each phase has the same number_of_shifts */

                rcfd->Tracer->number_of_shifts[i_phase] = 2 * compute_node_count * number_of_cells_in_partition * rcfd->Tracer_Dict->number_of_Tracers_per_cell;

                rcfd->Tracer->shifts[i_phase] = (C2C_shift_type*)malloc(rcfd->Tracer->number_of_shifts[i_phase] * sizeof(C2C_shift_type));

            }

            rcfd->Tracer->allocated = 1;

            Message0("\n... rCFD_init_tracers, allocated C2C shifts ...\n");
        }
        else{

            Message0("\n... rCFD_init_tracers, initialized particles  ...\n");
        }
    }

    /* 3. Transcript */
    {
        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            number_of_valid_tracers[i_phase] = PRF_GISUM1(number_of_valid_tracers[i_phase]);

            number_of_invalid_tracers[i_phase] = PRF_GISUM1(number_of_invalid_tracers[i_phase]);
        }

        if(CURRENT_TIMESTEP > rcfd->Solver_Dict->global_time_step){

            rcfd_report0(rcfd, RC_INIT_TRACERS, RP_INFO, "CURRENT_TIMESTEP (%e) > Solver_Dict.global_time_step (%e)",
                          CURRENT_TIMESTEP, rcfd->Solver_Dict->global_time_step);
        }

        rcfd_report0(rcfd, RC_INIT_TRACERS, RP_INFO, "rcfd_init_tracers at timestep %ld", N_TIME);

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            rcfd_report0(rcfd, RC_INIT_TRACERS, RP_INFO, "i_phase = %d: initialized %d valid and %d invalid tracers",
                         i_phase, number_of_valid_tracers[i_phase], number_of_invalid_tracers[i_phase]);
        }
    }

    /* 4. free local vars */
    {
        free(number_of_valid_tracers);

        free(number_of_invalid_tracers);
    }

#endif // RP_NODE
}

/*************************************************************************************/
DEFINE_DPM_SCALAR_UPDATE(rCFD_update_Tracers,i_fluent_cell,t,initialize,p)
/*************************************************************************************/
{
#if RP_NODE

    // rCFD tracers
    if(strcmp(p->injection->name,"rcfd_tracer") == 0){

#if 1  /*local vars */
        int     i_thread, i_cell, i_phase, i_tracer, i_layer = 0;

        double  rand_real = 0., time_ratio, random_walk_velocity, v_mag = -1.0;

        Thread  *t_phase = NULL;

        rCFD_type *rcfd = (rCFD_type*)myrcfd;
#endif

        /* 1. Remove invalid tracers & exit */
        if(TRACER_INVALID){

            MARK_TP(p, P_FL_REMOVED);
            return;
        }

        /* 2. Multiphase settings, Fluent to rCFD cell id */
        {
            if((rcfd->Solver_Dict->number_of_phases == 1) || (rcfd->Solver_Dict->single_phase_vof)){

                i_phase = 0;

                t_phase = t;
            }
            else{

                i_phase = (int)p->user[p_phase_id];

                t_phase = THREAD_SUB_THREAD(t, i_phase);
            }

            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];
        }

        /* 3. Initialize Tracers */
        if(TRACER_JUST_STARTED){

            rcfd->Tracer->monitoring_started = 1;

            // standard initialization
            {
                p->user[p_w0]       = C_VOLUME(i_fluent_cell,t) * p->user[p_phase_fraction];
                p->user[p_c_old]    = (double)i_cell;

                p->state.V[0] = C_U(i_fluent_cell,t_phase);
                p->state.V[1] = C_V(i_fluent_cell,t_phase);
                p->state.V[2] = C_W(i_fluent_cell,t_phase);

                p->user[p_time_ratio] = 1.0;

                p->user[p_just_started] = 0.;
            }

            /* tracer_splitting in slow cells */
            if(rcfd->Tracer_Dict->splitting_on){

                v_mag = sqrt( C_U(i_fluent_cell, t_phase) * C_U(i_fluent_cell, t_phase) +
                              C_V(i_fluent_cell, t_phase) * C_V(i_fluent_cell, t_phase) +
                              C_W(i_fluent_cell, t_phase) * C_W(i_fluent_cell, t_phase) );

                if(v_mag < _C(i_layer).grid_spacing[i_cell] / (100. * rcfd->Solver_Dict->global_time_step)){

                    _C(i_layer).crossing_time[i_phase][i_cell] = 100. * rcfd->Solver_Dict->global_time_step;
                }
                else{

                    _C(i_layer).crossing_time[i_phase][i_cell] = _C(i_layer).grid_spacing[i_cell] / v_mag;
                }

                if(EXCESS_TRACER_CELL_CROSSING_TIME){

                    time_ratio = _C(i_layer).crossing_time[i_phase][i_cell] / (2. * rcfd->Phase_Dict[i_phase].time_step);  /* (time_ratio > 1.) */

                    p->user[p_time_ratio] = time_ratio;

                    /* store c0_c0_tracer */
                    if((TRACER_DATABASE_NOT_FULL) && (p->user[p_w0] > 0.0)){

                        i_tracer = rcfd->Tracer->monitor_counter[i_phase];

                        if(i_tracer < (rcfd->Tracer->number_of_shifts[i_phase] - 1)){

                            rcfd->Tracer->shifts[i_phase][i_tracer].c0 =       i_cell;
                            rcfd->Tracer->shifts[i_phase][i_tracer].node0 =    myid;
                            rcfd->Tracer->shifts[i_phase][i_tracer].w0 =       (1.-1./time_ratio) * p->user[p_w0];
                            rcfd->Tracer->shifts[i_phase][i_tracer].c1 =       i_cell;
                            rcfd->Tracer->shifts[i_phase][i_tracer].node1 =    myid;

                            rcfd->Tracer->monitor_counter[i_phase]++;
                        }
                    }

                    /* init c0_c1_tracer */
                    {
                        p->user[p_w0] = (1./time_ratio) * p->user[p_w0];

                        p->state.V[0] = time_ratio * C_U(i_fluent_cell,t_phase);
                        p->state.V[1] = time_ratio * C_V(i_fluent_cell,t_phase);
                        p->state.V[2] = time_ratio * C_W(i_fluent_cell,t_phase);
                    }
                }
            }

            // random walk initialization
            {
                if(rcfd->Tracer_Dict->random_walk[i_phase]){

                    if(v_mag < 0.0){

                        v_mag = sqrt( C_U(i_fluent_cell, t_phase) * C_U(i_fluent_cell, t_phase) +
                              C_V(i_fluent_cell, t_phase) * C_V(i_fluent_cell, t_phase) +
                              C_W(i_fluent_cell, t_phase) * C_W(i_fluent_cell, t_phase) );
                    }

                    random_walk_velocity = rcfd->Tracer_Dict->random_walk_velocity_ratio[i_phase] * v_mag;

                    rand_real =         2.*((double)rand()/(double)RAND_MAX-0.5);
                    p->user[p_u_rwm] =  rand_real * random_walk_velocity;

                    rand_real =         2.*((double)rand()/(double)RAND_MAX-0.5);
                    p->user[p_v_rwm] =  rand_real * random_walk_velocity;

                    rand_real =         2.*((double)rand()/(double)RAND_MAX-0.5);
                    p->user[p_w_rwm] =  rand_real * random_walk_velocity;

                    p->state.V[0] += p->user[p_u_rwm];
                    p->state.V[1] += p->user[p_v_rwm];
                    p->state.V[2] += p->user[p_w_rwm];

                    p->user[p_vel_rwm_old] = random_walk_velocity;
                }
                else{

                    p->user[p_u_rwm] = 0.0;
                    p->user[p_v_rwm] = 0.0;
                    p->user[p_w_rwm] = 0.0;
                }
            }

            if(rcfd->Tracer_Dict->reverse_direction_on){

                p->user[p_time_ratio] *= -1.0;
            }
        }

        /* 4. Consider (i) RWM changes across cells  (ii) fast Tracer from slow cells */
        if(TRACER_HAS_CROSSED_CELL_BORDER){

            if(rcfd->Tracer_Dict->random_walk[i_phase]){

                v_mag = sqrt( C_U(i_fluent_cell, t_phase) * C_U(i_fluent_cell, t_phase) +
                              C_V(i_fluent_cell, t_phase) * C_V(i_fluent_cell, t_phase) +
                              C_W(i_fluent_cell, t_phase) * C_W(i_fluent_cell, t_phase) );

                random_walk_velocity = rcfd->Tracer_Dict->random_walk_velocity_ratio[i_phase] * v_mag;

                // this keeps the direction of fluctuation, just scales its magnitude,
                // most probably, this results in large diffusion
                p->user[p_u_rwm] *= random_walk_velocity / p->user[p_vel_rwm_old];
                p->user[p_v_rwm] *= random_walk_velocity / p->user[p_vel_rwm_old];
                p->user[p_w_rwm] *= random_walk_velocity / p->user[p_vel_rwm_old];

                p->user[p_vel_rwm_old] = random_walk_velocity;
            }

            if((rcfd->Tracer_Dict->splitting_on) && (TRACER_FROM_SLOW_CELL) && (TRACER_DATABASE_NOT_FULL) && (TRACER_NOT_STORED_YET)){

                i_tracer = rcfd->Tracer->monitor_counter[i_phase];

                if((i_tracer < (rcfd->Tracer->number_of_shifts[i_phase] - 1)) && (p->user[p_w0] > 0.0)){

                    rcfd->Tracer->shifts[i_phase][i_tracer].c0 =       (int)p->user[p_c0];
                    rcfd->Tracer->shifts[i_phase][i_tracer].node0 =    (int)p->user[p_node0];
                    rcfd->Tracer->shifts[i_phase][i_tracer].w0 =       p->user[p_w0];
                    rcfd->Tracer->shifts[i_phase][i_tracer].c1 =       i_cell;
                    rcfd->Tracer->shifts[i_phase][i_tracer].node1 =    myid;

                    rcfd->Tracer->monitor_counter[i_phase]++;
                }

                p->user[p_invalid] = 1.;
                p->state.mass = 0.;
                p->type = 2;

                MARK_TP(p, P_FL_REMOVED);
            }

            p->user[p_c_old] = (double)i_cell;
        }

        /* 5. store and kill tracers after lifetime */
        if((TRACER_LIFETIME_EXPIRED) && (TRACER_DATABASE_NOT_FULL)){

            i_tracer = rcfd->Tracer->monitor_counter[i_phase];

            if((i_tracer < (rcfd->Tracer->number_of_shifts[i_phase] - 1)) && (p->user[p_w0] > 0.0)){

                rcfd->Tracer->shifts[i_phase][i_tracer].c0 =       (int)p->user[p_c0];
                rcfd->Tracer->shifts[i_phase][i_tracer].node0 =    (int)p->user[p_node0];
                rcfd->Tracer->shifts[i_phase][i_tracer].w0 =       p->user[p_w0];
                rcfd->Tracer->shifts[i_phase][i_tracer].c1 =       i_cell;
                rcfd->Tracer->shifts[i_phase][i_tracer].node1 =    C_PART(i_fluent_cell, t);

                rcfd->Tracer->monitor_counter[i_phase]++;

                rcfd->Tracer->ready2write = 1;
            }

            p->user[p_invalid] = 2.;
            p->state.mass = 0.;
            p->type = 2;

            MARK_TP(p, P_FL_REMOVED);
        }
    }
    // case-specific user input
    else{

        case_specific_scalar_update(i_fluent_cell,t,initialize,p);
    }

    return;

#endif // RP_NODE
}

/*************************************************************************************/
DEFINE_DPM_DRAG(rcfd_no_standard_drag,p,i)
/*************************************************************************************/
{
    return 0.;
}

/*************************************************************************************/
DEFINE_DPM_BODY_FORCE(rCFD_guide_Tracers,p,i)
/*************************************************************************************/
{
#if RP_NODE

    // rCFD tracers
    if(strcmp(p->injection->name,"rcfd_tracer") == 0){

        rCFD_type *rcfd = (rCFD_type*)myrcfd;

        /* in case particle is declared dead: V[i], f[i] = 0 */
        if(p->user[p_invalid] > 0){

            p->state.V[i] = 0.0;

            return 0.0;
        }

        switch (rcfd->Tracer_Dict->format){

            case guide_by_force_format:
            {
                Thread* t = P_CELL_THREAD(p);
                cell_t  c = P_CELL(p);

                if(rcfd->Solver_Dict->number_of_phases == 1){

                    if(i==0)    return p->user[p_time_ratio] * (C_U(c,t) + p->user[p_u_rwm]) - p->state.V[0];
                    if(i==1)    return p->user[p_time_ratio] * (C_V(c,t) + p->user[p_v_rwm]) - p->state.V[1];
                    if(i==2)    return p->user[p_time_ratio] * (C_W(c,t) + p->user[p_w_rwm]) - p->state.V[2];
                }
                else{

                    Thread  *t_phase = NULL;

                    int i_phase = (int)p->user[p_phase_id];

                    t_phase = THREAD_SUB_THREAD(t, i_phase);

                    if(i==0)    return p->user[p_time_ratio] * (C_U(c,t_phase) + p->user[p_u_rwm]) - p->state.V[0];
                    if(i==1)    return p->user[p_time_ratio] * (C_V(c,t_phase) + p->user[p_v_rwm]) - p->state.V[1];
                    if(i==2)    return p->user[p_time_ratio] * (C_W(c,t_phase) + p->user[p_w_rwm]) - p->state.V[2];
                }

                break;
            }

            case guide_by_value_format:
            {
                Thread* t = P_CELL_THREAD(p);

                cell_t  c = P_CELL(p);

                if(rcfd->Solver_Dict->number_of_phases == 1){

                    if(i==0){

                        p->state.V[i] = p->user[p_time_ratio] * (C_U(c,t) + p->user[p_u_rwm]);
                    }

                    if(i==1){

                        p->state.V[i] = p->user[p_time_ratio] * (C_V(c,t) + p->user[p_v_rwm]);
                    }

                    if(i==2){

                        p->state.V[i] = p->user[p_time_ratio] * (C_W(c,t) + p->user[p_w_rwm]);
                    }

                    return 0.0;
                }
                else{

                    Thread  *t_phase = NULL;

                    int i_phase = (int)p->user[p_phase_id];

                    t_phase = THREAD_SUB_THREAD(t, i_phase);

                    if(i==0){

                        p->state.V[i] = p->user[p_time_ratio] * (C_U(c,t_phase) + p->user[p_u_rwm]);
                    }

                    if(i==1){

                        p->state.V[i] = p->user[p_time_ratio] * (C_V(c,t_phase) + p->user[p_v_rwm]);
                    }

                    if(i==2){

                        p->state.V[i] = p->user[p_time_ratio] * (C_W(c,t_phase) + p->user[p_w_rwm]);
                    }

                    return 0.0;
                }

                break;
            }
        }
    }
    // case-specific user input
    else{

        return case_specific_body_forces(p, i);
    }

#endif // RP_NODE

    return 0.0;
}

/*************************************************************************************/
void rCFD_generate_calibration_fields(rCFD_type *rcfd)
/*************************************************************************************/
{
#if RP_NODE

#if 1   // local vars

    int     i_dim, i_thread, i_fluent_cell, i_cell, i_phase, i_phase_fluent, udsi_per_phase;

    int     i_layer=rcfd->Solver->current_layer;

    double  x[3];

    Domain  *d = Get_Domain(1);

    Thread  *t = NULL, *t_phase = NULL;

    if(rcfd->Solver_Dict->local_diff_format == field_based_format)
        udsi_per_phase = 9;
    else
        udsi_per_phase = 3;

#endif

    if((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0){

        // read cfd field and store in _C(i_layer).cfd_displ[i_phase][i_cell][i_dim]
        //                      and in _C(i_layer).cfd_diff [i_phase][i_cell][i_dim]
        if((rcfd->Solver->cal_reset_counter > 0)){

            // set _C.vof
            if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof == 1)){

                fluent_set_vof(rcfd, i_layer);
            }

            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                thread_loop_c(t,d){

                    // set Fluent phase pointer (t_phase)
                    {
                        t_phase = t;    // default for single-phase

                        if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof)){

                            i_phase_fluent = fluent_get_phase_id(rcfd, i_phase);

                            t_phase = THREAD_SUB_THREAD(t, i_phase_fluent);
                        }
                    }

                    begin_c_loop(i_fluent_cell, t){

                        i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                        i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                        // valid vof cell
                        if(_C(i_layer).vof[0][i_cell][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                            for(i_dim = 0; i_dim < 3; i_dim++){

                                _C(i_layer).cfd_displ[i_phase][i_cell][i_dim] = C_UDSI(i_fluent_cell, t_phase,
                                                                                ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset));

                                if(rcfd->Solver_Dict->local_diff_format == field_based_format){

                                    _C(i_layer).cfd_diff [i_phase][i_cell][i_dim] =
                                            C_UDSI(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset + 3));
                                    _C(i_layer).cfd_diff [i_phase][i_cell][i_dim + 3] =
                                            C_UDSI(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset + 6));
                                }
#if DEBUG_CALIBRATION
                                C_UDMI(i_fluent_cell, t, (u_cal_x + i_dim)) = _C(i_layer).cfd_displ[i_phase][i_cell][i_dim];

                                if(rcfd->Solver_Dict->local_diff_format == field_based_format){

                                    C_UDMI(i_fluent_cell, t, (u_cal_dx + i_dim)) = _C(i_layer).cfd_diff[i_phase][i_cell][i_dim];
                                }
#endif // DEBUG_CALIBRATION
                            }
                        }
                        // invalid vof cell
                        else{

                            for(i_dim = 0; i_dim < 3; i_dim++){

                                _C(i_layer).cfd_displ[i_phase][i_cell][i_dim] = 0.0;

                                if(rcfd->Solver_Dict->local_diff_format == field_based_format){

                                    _C(i_layer).cfd_diff [i_phase][i_cell][i_dim] = 0.0;
                                    _C(i_layer).cfd_diff [i_phase][i_cell][i_dim + 3] = 0.0;
                                }
#if DEBUG_CALIBRATION

                                C_UDMI(i_fluent_cell, t, (u_cal_x + i_dim)) = 0.0;

                                C_UDMI(i_fluent_cell, t, (u_cal_dx + i_dim)) = 0.0;
#endif // DEBUG_CALIBRATION
                            }
                        }
                    }end_c_loop(i_fluent_cell, t)
                }

                rcfd_report0(rcfd, RC_CALIBRATION, RP_INFO, "rCFD_generate_calibration_fields: wrote calibration field for i_phase %d", i_phase);
            }
        }

        // reset calibration patterns
        {
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                thread_loop_c(t,d){

                    // set Fluent phase pointer (t_phase)
                    {
                        t_phase = t;

                        if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof)){

                            i_phase_fluent = fluent_get_phase_id(rcfd, i_phase);

                            t_phase = THREAD_SUB_THREAD(t, i_phase_fluent);
                        }
                    }

                    begin_c_loop(i_fluent_cell, t){

                        C_CENTROID(x, i_fluent_cell, t);

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            C_UDSI(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset    )) = x[i_dim];

                            // previous time step
                            if(THREAD_STORAGE(t_phase,SV_UDSI_M1(i_dim)) != NULL){

                                C_UDSI_M1(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset    )) = x[i_dim];
                            }

                            // second previous time step
                            if(THREAD_STORAGE(t_phase,SV_UDSI_M2(i_dim)) != NULL){

                                C_UDSI_M2(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset    )) = x[i_dim];
                            }

                            if(rcfd->Solver_Dict->local_diff_format == field_based_format){

                                C_UDSI(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset + 3)) = x[i_dim];
                                C_UDSI(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset + 6)) = x[i_dim] * x[i_dim];

                                // previous time step
                                if(THREAD_STORAGE(t_phase,SV_UDSI_M1(i_dim)) != NULL){

                                    C_UDSI_M1(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset + 3)) = x[i_dim];
                                    C_UDSI_M1(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset + 6)) = x[i_dim] * x[i_dim];
                                }

                                // second previous time step
                                if(THREAD_STORAGE(t_phase,SV_UDSI_M2(i_dim)) != NULL){

                                    C_UDSI_M2(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset + 3)) = x[i_dim];
                                    C_UDSI_M2(i_fluent_cell, t_phase, ((udsi_per_phase * i_phase) + i_dim + rcfd->Solver_Dict->uds_offset + 6)) = x[i_dim] * x[i_dim];
                                }
                            }
                        }

                    }end_c_loop(i_fluent_cell, t)
                }

                rcfd_report0(rcfd, RC_CALIBRATION, RP_INFO, "rCFD_generate_calibration_fields: reset_calibration_patterns for i_phase %d, reset_counter %d", i_phase, rcfd->Solver->cal_reset_counter);
            }
        }
    }
#endif // RP_NODE
}


/*
 * Here we define the boundary condition as a fixed gradient by using the boundary
 * cell C0 for each boundary face.
 * */
/*************************************************************************************/
DEFINE_PROFILE(rCFD_wall_bc, t, i_uds)
/*************************************************************************************/
{
#if RP_NODE
    int     i_face = 0, i_off, udsi_per_phase;

    // position-vectors for face- and cell-center
    double x_f[3], x_c[3];
    double val;

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    // The UDS in Fluent for rCFD do not necessarily need to start at ID 0
    i_off = i_uds - rcfd->Solver_Dict->uds_offset;

    if(rcfd->Solver_Dict->local_diff_format == field_based_format){

        udsi_per_phase = 9;
    }
    else{

        udsi_per_phase = 3;
    }

    // send error and abort udf if the boundary profile of the wrong UDS gets altered.
    if(i_off < 0 || i_off >= udsi_per_phase*rcfd->Solver_Dict->number_of_phases){

        rcfd_report0(rcfd, RC_CALIBRATION, RP_ERROR, "rCFD_wall_bc: boundary condition set for wrong UDS");
        return;
    }
    i_off %= udsi_per_phase;

    if (THREAD_STORAGE(F_C0_THREAD(i_face, t), SV_UDS_I(i_uds)) != NULL
            && ((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) != 0)){

        //calculate the boundary value for the fixed gradient BC and the neighboring cell center
        begin_f_loop_int(i_face, t){

            //get centroid positions
            C_CENTROID(x_c, F_C0(i_face, t), F_C0_THREAD(i_face, t));
            F_CENTROID(x_f, i_face, t);

            val = C_UDSI(F_C0(i_face, t), F_C0_THREAD(i_face, t), i_uds);

            switch(i_off){

                case 0: F_PROFILE(i_face, t, i_uds) = val + (x_f[0] - x_c[0]); break;  // x -> x0 + dx
                case 1: F_PROFILE(i_face, t, i_uds) = val + (x_f[1] - x_c[1]); break;  // y -> y0 + dy
                case 2: F_PROFILE(i_face, t, i_uds) = val + (x_f[2] - x_c[2]); break;  // z -> z0 + dz
                case 3: F_PROFILE(i_face, t, i_uds) = val + (x_f[0] - x_c[0]); break;  // x -> x0 + dx
                case 4: F_PROFILE(i_face, t, i_uds) = val + (x_f[1] - x_c[1]); break;  // y -> y0 + dy
                case 5: F_PROFILE(i_face, t, i_uds) = val + (x_f[2] - x_c[2]); break;  // z -> z0 + dz
                case 6: F_PROFILE(i_face, t, i_uds) = val + x_c[0] * (x_f[0] - x_c[0]) * 2; break;  // xx -> 2*x*dx
                case 7: F_PROFILE(i_face, t, i_uds) = val + x_c[1] * (x_f[1] - x_c[1]) * 2; break;  // yy -> 2*y*dy
                case 8: F_PROFILE(i_face, t, i_uds) = val + x_c[2] * (x_f[2] - x_c[2]) * 2; break;  // zz -> 2*z*dz
            }
        }end_f_loop_int(i_face, t)
    }
    else{

        // If the UDSI storage isn't allocated yet, or if it's then init the profile with standard values.
        begin_f_loop_int(i_face, t){

            F_CENTROID(x_f, i_face, t);

            switch(i_off){

                case 0: F_PROFILE(i_face, t, i_uds) = x_f[0]; break;  // x
                case 1: F_PROFILE(i_face, t, i_uds) = x_f[1]; break;  // y
                case 2: F_PROFILE(i_face, t, i_uds) = x_f[2]; break;  // z
                case 3: F_PROFILE(i_face, t, i_uds) = x_f[0]; break;  // x
                case 4: F_PROFILE(i_face, t, i_uds) = x_f[1]; break;  // y
                case 5: F_PROFILE(i_face, t, i_uds) = x_f[2]; break;  // z
                case 6: F_PROFILE(i_face, t, i_uds) = x_f[0] * x_f[0]; break;  // xx
                case 7: F_PROFILE(i_face, t, i_uds) = x_f[1] * x_f[1]; break;  // yy
                case 8: F_PROFILE(i_face, t, i_uds) = x_f[2] * x_f[2]; break;  // zz
            }
        }end_f_loop_int(i_face, t)
    }

#endif // RP_NODE
}

/*************************************************************************************/
DEFINE_PROFILE(rCFD_inlet_bc, t, i_uds)
/*************************************************************************************/
{
#if RP_NODE
    int     i_face, i_off, udsi_per_phase;
    double  x[3];

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    i_off = i_uds - rcfd->Solver_Dict->uds_offset;

    if(rcfd->Solver_Dict->local_diff_format == field_based_format)
        udsi_per_phase = 9;
    else
        udsi_per_phase = 3;

    // send error and abort udf if the boundary profile of the wrong UDS gets altered.
    if(i_off < 0 || i_off >= udsi_per_phase*rcfd->Solver_Dict->number_of_phases){

        rcfd_report0(rcfd, RC_CALIBRATION, RP_ERROR, "rCFD_inlet_bc: boundary condition set for wrong UDS");
        return;
    }

    // map from phase-specific dim index to basic dim index (all phases get the same values)
    i_off %= udsi_per_phase;

    begin_f_loop_int(i_face, t){

        F_CENTROID(x, i_face, t);

        if(i_off < 6){

            // Profiles depending on i_off = {0,1,2,3,4,5}: {x, y, z, x, y, z}
            F_PROFILE(i_face, t, i_uds) = x[i_off % 3];
        }
        else if(i_off < 9){

            // Profiles depending on i_off = {6,7,8}: {x*x, y*y, z*z}
            F_PROFILE(i_face, t, i_uds) = x[i_off % 3] * x[i_off % 3];
        }
    }end_f_loop_int(i_face, t)

#endif // RP_NODE
}

/*************************************************************************************/
void rCFD_generate_shifts_from_displacement(rCFD_type *rcfd)
/*************************************************************************************/
{
#if RP_NODE

#if 1
    int     i_phase;
    int     i_layer = rcfd->Solver->current_layer;

    int     primary_shift_count;
#endif

    if((rcfd->Solver->cal_reset_counter > 1) && ((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0)){

        // set _C.vof
        if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof == 1)){

            fluent_set_vof(rcfd, i_layer);
        }

        // generate primary shifts for all phases
        {
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                // generate primary shifts
                {
                    primary_shift_count = rcfd_shift_from_displacement_fields(rcfd, i_layer, i_phase);

                    rcfd->Tracer->monitor_counter[i_phase] = primary_shift_count;
                    primary_shift_count = PRF_GISUM1(primary_shift_count);
                }

                rcfd_report0(rcfd, RC_CALIBRATION, RP_INFO, "rCFD_generate_shifts_from_displacement (layer %d, phase %d): number of primary shifts: %d", i_layer, i_phase, primary_shift_count);
            }
        }
    }

#endif // RP_NODE
}

//TODO
/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_conserve_inter_node_fluxes_for_C2Cs)
/*************************************************************************************/
{
}

/*************************************************************************************/
void rCFD_test_displacement(rCFD_type *rcfd, int i_phase, int post)
/*************************************************************************************/
{
#if RP_NODE
    int i_dim, i_cell, i_tracer;
    int i_layer = rcfd->Solver->current_layer;
    double  total_error, total_volume;
    double  **test_displ = NULL;

    // alloc and init test_displ fields
    {
        test_displ = (double**)malloc(_CELL_DICT(i_layer).number_of_cells * sizeof(double*));

        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

            test_displ[i_cell] = (double*)malloc(3 * sizeof(double));

            for(i_dim = 0; i_dim < 3; i_dim++){

                test_displ[i_cell][i_dim] = 0.0;
            }

            _C(i_layer).weight_after_shift[i_cell] = 0.0;
        }
    }

    // loop C2Cs and set displacement field
    {
        int node0, node1, c0, c1;
        double w0;

        for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

            node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
            node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

            if(node0 == node1){

                w0 = rcfd->Tracer->shifts[i_phase][i_tracer].w0;

                if(fabs(w0) > 0.0){

                    c0 = rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                    c1 = rcfd->Tracer->shifts[i_phase][i_tracer].c1;

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        test_displ[c1][i_dim] =
                            (w0 * _C(i_layer).x[c0][i_dim] + _C(i_layer).weight_after_shift[c1] * test_displ[c1][i_dim])/
                            (w0 +  _C(i_layer).weight_after_shift[c1]);
                    }

                    _C(i_layer).weight_after_shift[c1] += w0;
                }
            }
        }
    }

    // analyze global error, set new displacement field
    {
        total_volume = 0.0;
        total_error =  0.0;

        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

            if(_C(i_layer).vof[0][i_cell][i_phase] > rcfd->Solver_Dict->vof_cutoff_limit){

                total_volume += _C(i_layer).volume[i_cell];

                for(i_dim = 0; i_dim < 3; i_dim++){

                    if(_C(i_layer).weight_after_shift[i_cell] > 0.0){

                        total_error += fabs(_C(i_layer).volume[i_cell]
                                            * (_C(i_layer).cfd_displ[i_phase][i_cell][i_dim] - test_displ[i_cell][i_dim])
                                            / (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim])); //error independent of bounding-box-size
                    }
                }
            }
        }

        total_volume = PRF_GRSUM1(total_volume);
        total_error =  PRF_GRSUM1(total_error);

        if(total_volume > 0.0) total_error /= total_volume;
    }

#if DEBUG_CALIBRATION
    // write debug information to UDMI
    {
        int i_fluent_cell, i_thread;
        Domain  *d = Get_Domain(1);
        Thread  *t;

        thread_loop_c(t,d){ begin_c_loop(i_fluent_cell, t){

            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

            for(i_dim = 0; i_dim < 3; i_dim++){

                if(_C(i_layer).weight_after_shift[i_cell] > 0.0){

                    C_UDMI(i_fluent_cell, t, ((post? u_c2c1_x  : u_c2c0_x ) + i_dim))  = test_displ[i_cell][i_dim];
                    C_UDMI(i_fluent_cell, t, ((post? u_c2c1_dx : u_c2c0_dx) + i_dim))  = _C(i_layer).x[i_cell][i_dim];
                    C_UDMI(i_fluent_cell, t, ((post? u_c2c1_dx : u_c2c0_dx) + i_dim)) -= test_displ[i_cell][i_dim];
                }
                else{

                    C_UDMI(i_fluent_cell, t, ((post? u_c2c1_x  : u_c2c0_x ) + i_dim)) = 0.0;
                    C_UDMI(i_fluent_cell, t, ((post? u_c2c1_dx : u_c2c0_dx) + i_dim)) = 0.0;
                }
            }

        }end_c_loop(i_fluent_cell, t)}
    }
#endif // DEBUG_CALIBRATION

    // free local vars
    {
        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

            free(test_displ[i_cell]);
        }

        free(test_displ);
    }

    rcfd_report0(rcfd, RC_CALIBRATION, RP_INFO, "rCFD_calibrate_C2Cs (layer %d phase %d):"
                                                " %s calibration error (intra-process approx.): %e (m/m3)",
                                                i_layer, i_phase, post?"post":"pre", total_error);
#endif // RP_NODE
}

/*************************************************************************************/
void rCFD_shiftcpy(C2C_shift_type *destination, const C2C_shift_type *source)
/*************************************************************************************/
{
    // shallow copy
    *destination = *source;
}

/*************************************************************************************/
int rCFD_calibrate_parallel_C2Cs(rCFD_type *rcfd, int i_layer, int i_phase, C2C_shift_type **shift_to_me)
/*************************************************************************************/
{
#if RP_NODE
    int i_dim, i_node, i_shift;
    int i_shift_new, i_shift_to_my_node, i_shift_from_my_node;
    int node0, node1, c1;
    int index_in_global_list, global_inter_node_shift_count;
    int number_of_shifts_wo_calibration, shift_to_my_node_count, shifts_from_my_node_count;
    int *list_of_int = NULL, *node_to_global_shift_count = NULL, *global_to_node_shift_count = NULL;
    double *shift_to_my_node_cal_coords = NULL, *global_inter_node_shift_cal_coords = NULL;
    double *shifts_from_my_node_cal_coords = NULL, *list_of_double = NULL, *list_of_w0 = NULL;
    C2C_shift_type *shift_to_my_node = NULL, *global_inter_node_shift = NULL, *shifts_from_my_node = NULL;

    number_of_shifts_wo_calibration = rcfd->Tracer->monitor_counter[i_phase];

    // allocate and collect shift_to_my_node, shift_to_my_node_cal_coords
    {
        // get number of per-node shift_to_my_node
        {
            i_shift_to_my_node = 0;

            for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                if((node1 == myid) && (node0 != myid)){

                    i_shift_to_my_node++;
                }
            }

            shift_to_my_node_count = i_shift_to_my_node;
        }

        // allocate lists of shift_to_my_node and shift_to_my_node_cal_coords
        if(shift_to_my_node_count > 0){
            // list of shift_to_my_node should also host new shifts after calibration (hence 4 x shift_to_my_node_count)
            shift_to_my_node = (C2C_shift_type*)malloc((4 * shift_to_my_node_count) * sizeof(C2C_shift_type));

            // shift_to_my_node_cal_coords is only needed for uncalibrated shifts (3 x because of 3-dim coords)
            shift_to_my_node_cal_coords = (double*)malloc((3 * shift_to_my_node_count) * sizeof(double));
        }

        // fill lists of shift_to_my_node and shift_to_my_node_cal_coords
        {
            i_shift_to_my_node = 0;

            for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                if((node1 == myid) && (node0 != myid)){

                    rCFD_shiftcpy(&shift_to_my_node[i_shift_to_my_node], &rcfd->Tracer->shifts[i_phase][i_shift]);

                    c1 = shift_to_my_node[i_shift_to_my_node].c1;

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        shift_to_my_node_cal_coords[(3 * i_shift_to_my_node + i_dim)] = _C(i_layer).cfd_displ[i_phase][c1][i_dim];
                    }

                    i_shift_to_my_node++;
                }
            }
        }
    }

    // nodes send shift_to_my_node to node-0
    if(myid > 0){

        PRF_CSEND_INT(node_zero, &shift_to_my_node_count, 1, myid);

        if(shift_to_my_node_count > 0){
            list_of_int = (int*)malloc(4 * shift_to_my_node_count * sizeof(int));

            list_of_w0 = (double*)malloc(shift_to_my_node_count * sizeof(double));

            for(i_shift = 0; i_shift < shift_to_my_node_count; i_shift++){

                list_of_int[(4* i_shift + 0)] = shift_to_my_node[i_shift].c0;
                list_of_int[(4* i_shift + 1)] = shift_to_my_node[i_shift].node0;
                list_of_int[(4* i_shift + 2)] = shift_to_my_node[i_shift].c1;
                list_of_int[(4* i_shift + 3)] = shift_to_my_node[i_shift].node1;

                list_of_w0[i_shift] = shift_to_my_node[i_shift].w0;
            }

            PRF_CSEND_INT(node_zero, list_of_int, 4 * shift_to_my_node_count, myid);

            PRF_CSEND_REAL(node_zero, shift_to_my_node_cal_coords, 3 * shift_to_my_node_count, myid);

            PRF_CSEND_REAL(node_zero, list_of_w0, shift_to_my_node_count, myid);

            free(list_of_int);

            free(list_of_w0);
        }
    }

    // node-0 receives shifts and collects them into global list
    if(myid == 0){

        // get node_to_global_shift_count
        {
            global_inter_node_shift_count = shift_to_my_node_count; // node-0

            node_to_global_shift_count = (int*)malloc(compute_node_count * sizeof(int));

            node_to_global_shift_count[0] = shift_to_my_node_count;

            for(i_node = 1; i_node < compute_node_count; i_node++){

                PRF_CRECV_INT(i_node, &node_to_global_shift_count[i_node], 1, i_node);

                global_inter_node_shift_count += node_to_global_shift_count[i_node];
            }
        }

        // allocate global lists
        if(global_inter_node_shift_count > 0){
            // assume calibration adds three new c2c shifts per existing shift (hence 4 x)
            global_inter_node_shift = (C2C_shift_type*)malloc((4 * global_inter_node_shift_count) * sizeof(C2C_shift_type));
            global_inter_node_shift_cal_coords = (double*)malloc((3 * global_inter_node_shift_count) * sizeof(double));
        }

        // fill node-0 shifts into global list
        {
            for(i_shift = 0; i_shift < node_to_global_shift_count[0]; i_shift++){

                rCFD_shiftcpy(&global_inter_node_shift[i_shift], &shift_to_my_node[i_shift]);

                for(i_dim = 0; i_dim < 3; i_dim++){

                    global_inter_node_shift_cal_coords[(3 * i_shift + i_dim)] = shift_to_my_node_cal_coords[(3 * i_shift + i_dim)];
                }
            }

            index_in_global_list = node_to_global_shift_count[0];
        }

        // loop nodes, receive shifts and fill global list
        {

            for(i_node = 1; i_node < compute_node_count; i_node++){

                if(node_to_global_shift_count[i_node] <= 0) continue;

                list_of_int = (int*)malloc(4 * node_to_global_shift_count[i_node] * sizeof(int));

                PRF_CRECV_INT(i_node, list_of_int, 4 * node_to_global_shift_count[i_node], i_node);

                PRF_CRECV_REAL(i_node, &global_inter_node_shift_cal_coords[3 * index_in_global_list], 3 * node_to_global_shift_count[i_node], i_node);

                list_of_w0 = (double*)malloc(node_to_global_shift_count[i_node] * sizeof(double));

                PRF_CRECV_REAL(i_node, list_of_w0, node_to_global_shift_count[i_node], i_node);

                for(i_shift = 0; i_shift < node_to_global_shift_count[i_node]; i_shift++){

                    global_inter_node_shift[(index_in_global_list + i_shift)].c0 =     list_of_int[(4* i_shift + 0)];
                    global_inter_node_shift[(index_in_global_list + i_shift)].node0 =  list_of_int[(4* i_shift + 1)];
                    global_inter_node_shift[(index_in_global_list + i_shift)].c1 =     list_of_int[(4* i_shift + 2)];
                    global_inter_node_shift[(index_in_global_list + i_shift)].node1 =  list_of_int[(4* i_shift + 3)];

                    global_inter_node_shift[(index_in_global_list + i_shift)].w0 =     list_of_w0[i_shift];

                }

                free(list_of_int);
                free(list_of_w0);

                index_in_global_list += node_to_global_shift_count[i_node];
            }
        }
    }

    // node-0 sends calibration requests to sending nodes
    if(myid == 0){

        // get global_to_node_shift_count list and allocate node-0 lists of shifts_from_my_node and shifts_from_my_node_cal_coords
        {
            global_to_node_shift_count = (int*)malloc(compute_node_count * sizeof(int));

            for(i_node = 0; i_node < compute_node_count; i_node++){

                global_to_node_shift_count[i_node] = 0;
            }

            for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                node0 = global_inter_node_shift[i_shift].node0;

                if((node0 < 0)||(node0 > node_last)){

                    rcfd_report0(rcfd, RC_CALIBRATION, RP_ERROR, "rCFD_calibrate_C2Cs [%d]: inter node shifts: node0 %d out of range", myid, node0);
                }
                else{

                    for(i_node = 0; i_node < compute_node_count; i_node++){

                        if(i_node == node0){

                            global_to_node_shift_count[i_node]++;
                        }
                    }
                }
            }

            shifts_from_my_node_count = global_to_node_shift_count[0];

            if(shifts_from_my_node_count > 0){

                shifts_from_my_node = (C2C_shift_type*)malloc((4 * shifts_from_my_node_count)* sizeof(C2C_shift_type));

                shifts_from_my_node_cal_coords = (double*)malloc(3 * shifts_from_my_node_count * sizeof(double));
            }
        }

        // generate new node-0 shifts
        {
            i_shift_from_my_node = 0;

            for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                if(global_inter_node_shift[i_shift].node0 == 0){

                    rCFD_shiftcpy(&shifts_from_my_node[i_shift_from_my_node], &global_inter_node_shift[i_shift]);

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        shifts_from_my_node_cal_coords[3 * i_shift_from_my_node + i_dim] = global_inter_node_shift_cal_coords[(3 * i_shift + i_dim)];
                    }

                    i_shift_from_my_node++;
                }
            }
        }

        // generate new node>0 shifts and send them
        {
            for(i_node = 1; i_node < compute_node_count; i_node++){

                PRF_CSEND_INT(i_node, &global_to_node_shift_count[i_node], 1, myid);

                if(global_to_node_shift_count[i_node] <= 0) continue;

                list_of_int = (int*)malloc(4 * global_to_node_shift_count[i_node] * sizeof(int));

                list_of_double = (double*)malloc(3 * global_to_node_shift_count[i_node] * sizeof(double));

                list_of_w0 = (double*)malloc(global_to_node_shift_count[i_node] * sizeof(double));

                i_shift_from_my_node = 0;

                for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                    if(global_inter_node_shift[i_shift].node0 == i_node){

                        list_of_int[(4 * i_shift_from_my_node + 0)] = global_inter_node_shift[i_shift].c0;
                        list_of_int[(4 * i_shift_from_my_node + 1)] = global_inter_node_shift[i_shift].node0;
                        list_of_int[(4 * i_shift_from_my_node + 2)] = global_inter_node_shift[i_shift].c1;
                        list_of_int[(4 * i_shift_from_my_node + 3)] = global_inter_node_shift[i_shift].node1;

                        list_of_w0[i_shift_from_my_node] = global_inter_node_shift[i_shift].w0;

                        for(i_dim = 0; i_dim < 3; i_dim++){

                            list_of_double[(3 * i_shift_from_my_node + i_dim)] = global_inter_node_shift_cal_coords[(3 * i_shift + i_dim)];
                        }

                        i_shift_from_my_node++;
                    }
                }

                PRF_CSEND_INT(i_node, list_of_int, 4 * global_to_node_shift_count[i_node], myid);

                PRF_CSEND_REAL(i_node, list_of_double, 3 * global_to_node_shift_count[i_node], myid);

                PRF_CSEND_REAL(i_node, list_of_w0, global_to_node_shift_count[i_node], myid);

                free(list_of_int);
                free(list_of_double);
                free(list_of_w0);
            }
        }
    }

    // nodes receive calibration requests
    if(myid > 0){

        PRF_CRECV_INT(node_zero, &shifts_from_my_node_count, 1, node_zero);

        if(shifts_from_my_node_count > 0){
            shifts_from_my_node = (C2C_shift_type*)malloc((4 * shifts_from_my_node_count)* sizeof(C2C_shift_type));

            shifts_from_my_node_cal_coords = (double*)malloc(3 * shifts_from_my_node_count * sizeof(double));

            list_of_int = (int*)malloc(4 * shifts_from_my_node_count * sizeof(int));

            list_of_w0 = (double*)malloc(shifts_from_my_node_count * sizeof(double));

            PRF_CRECV_INT(node_zero, list_of_int, 4 * shifts_from_my_node_count, node_zero);

            PRF_CRECV_REAL(node_zero, shifts_from_my_node_cal_coords, 3 * shifts_from_my_node_count, node_zero);

            PRF_CRECV_REAL(node_zero, list_of_w0, shifts_from_my_node_count, node_zero);

            for(i_shift = 0; i_shift < shifts_from_my_node_count; i_shift++){

                shifts_from_my_node[i_shift].c0 =     list_of_int[(4* i_shift + 0)];
                shifts_from_my_node[i_shift].node0 =  list_of_int[(4* i_shift + 1)];
                shifts_from_my_node[i_shift].c1 =     list_of_int[(4* i_shift + 2)];
                shifts_from_my_node[i_shift].node1 =  list_of_int[(4* i_shift + 3)];
                shifts_from_my_node[i_shift].w0 =     list_of_w0[i_shift];
            }

            free(list_of_int);
            free(list_of_w0);
        }
    }

    // all nodes produce new shifts (if they receive inter-node primary shifts)
    if(shifts_from_my_node_count > 0){
        //make list 2D for function parameter
        int i;
        double **shift_coords = (double**)malloc(shifts_from_my_node_count * sizeof(double*));
        for(i=0; i<shifts_from_my_node_count; i++){
            shift_coords[i] = &shifts_from_my_node_cal_coords[3*i];
        }

        int number_of_new_shifts = rcfd_calibrate_shifts(rcfd, i_layer, i_phase,
            shifts_from_my_node, shift_coords, shifts_from_my_node_count);

        if(number_of_new_shifts > 0){

            shifts_from_my_node_count += number_of_new_shifts;
        }

        free(shift_coords);
    }

    // nodes send new shifts to node-0
    if(myid > 0){

        PRF_CSEND_INT(node_zero, &shifts_from_my_node_count, 1, myid);

        if(shifts_from_my_node_count > 0){
            list_of_int = (int*)malloc(4 * shifts_from_my_node_count * sizeof(int));

            list_of_w0 = (double*)malloc(shifts_from_my_node_count * sizeof(double));

            for(i_shift = 0; i_shift < shifts_from_my_node_count; i_shift++){

                list_of_int[(4 * i_shift + 0)] = shifts_from_my_node[i_shift].c0;
                list_of_int[(4 * i_shift + 1)] = shifts_from_my_node[i_shift].node0;
                list_of_int[(4 * i_shift + 2)] = shifts_from_my_node[i_shift].c1;
                list_of_int[(4 * i_shift + 3)] = shifts_from_my_node[i_shift].node1;
                list_of_w0[i_shift] = shifts_from_my_node[i_shift].w0;
            }

            PRF_CSEND_INT(node_zero, list_of_int, 4 * shifts_from_my_node_count, myid);

            PRF_CSEND_REAL(node_zero, list_of_w0, shifts_from_my_node_count, myid);

            free(list_of_int);
            free(list_of_w0);
        }
    }

    // node-0 receives new shifts and collects them into new global list
    if(myid == 0){

        // node-0 fills global list
        for(i_shift = 0; i_shift < shifts_from_my_node_count; i_shift++){

            rCFD_shiftcpy(&global_inter_node_shift[i_shift], &shifts_from_my_node[i_shift]);
        }

        index_in_global_list = shifts_from_my_node_count;

        node_to_global_shift_count[0] = shifts_from_my_node_count;

        // node-0 receives shifts and fills global list
        for(i_node = 1; i_node < compute_node_count; i_node++){

            PRF_CRECV_INT(i_node, &node_to_global_shift_count[i_node], 1, i_node);

            if(node_to_global_shift_count[i_node] <= 0) continue;

            list_of_int = (int*)malloc(4 * node_to_global_shift_count[i_node] * sizeof(int));

            list_of_w0 = (double*)malloc(node_to_global_shift_count[i_node] * sizeof(double));

            PRF_CRECV_INT(i_node, list_of_int, 4 * node_to_global_shift_count[i_node], i_node);

            PRF_CRECV_REAL(i_node, list_of_w0, node_to_global_shift_count[i_node], i_node);

            for(i_shift = 0; i_shift < node_to_global_shift_count[i_node]; i_shift++){

                global_inter_node_shift[(index_in_global_list + i_shift)].c0    = list_of_int[(4 * i_shift + 0)];
                global_inter_node_shift[(index_in_global_list + i_shift)].node0 = list_of_int[(4 * i_shift + 1)];
                global_inter_node_shift[(index_in_global_list + i_shift)].c1    = list_of_int[(4 * i_shift + 2)];
                global_inter_node_shift[(index_in_global_list + i_shift)].node1 = list_of_int[(4 * i_shift + 3)];
                global_inter_node_shift[(index_in_global_list + i_shift)].w0    = list_of_w0[i_shift];
            }

            index_in_global_list += node_to_global_shift_count[i_node];

            free(list_of_int);
            free(list_of_w0);
        }

        global_inter_node_shift_count = index_in_global_list;
    }

    // node-0 sends new shifts to nodes
    if(myid == 0){

        for(i_node = 0; i_node < compute_node_count; i_node++){

            global_to_node_shift_count[i_node] = 0;
        }

        for(i_node = 0; i_node < compute_node_count; i_node++){

            for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                if(global_inter_node_shift[i_shift].node1 == i_node)

                    global_to_node_shift_count[i_node]++;
            }
        }

        shift_to_my_node_count = global_to_node_shift_count[0];

        // generate new node-0 shifts
        {
            i_shift_to_my_node = 0;

            for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                if(global_inter_node_shift[i_shift].node1 == 0){

                    rCFD_shiftcpy(&shift_to_my_node[i_shift_to_my_node], &global_inter_node_shift[i_shift]);

                    i_shift_to_my_node++;
                }
            }
        }

        // generate new node>0 shifts and send them
        {
            for(i_node = 1; i_node < compute_node_count; i_node++){

                PRF_CSEND_INT(i_node, &global_to_node_shift_count[i_node], 1, myid);

                if(global_to_node_shift_count[i_node] <= 0) continue;

                list_of_int = (int*)malloc(4 * global_to_node_shift_count[i_node] * sizeof(int));

                list_of_w0 = (double*)malloc(global_to_node_shift_count[i_node] * sizeof(double));

                i_shift_new = 0;

                for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                    if(global_inter_node_shift[i_shift].node1 == i_node){

                        list_of_int[(4 * i_shift_new + 0)] = global_inter_node_shift[i_shift].c0;
                        list_of_int[(4 * i_shift_new + 1)] = global_inter_node_shift[i_shift].node0;
                        list_of_int[(4 * i_shift_new + 2)] = global_inter_node_shift[i_shift].c1;
                        list_of_int[(4 * i_shift_new + 3)] = global_inter_node_shift[i_shift].node1;
                        list_of_w0[i_shift_new] = global_inter_node_shift[i_shift].w0;

                        i_shift_new++;
                    }
                }

                PRF_CSEND_INT(i_node, list_of_int, 4 * global_to_node_shift_count[i_node], myid);

                PRF_CSEND_REAL(i_node, list_of_w0, global_to_node_shift_count[i_node], myid);

                free(list_of_int);
                free(list_of_w0);
            }
        }
    }

    // nodes receive calibration requests
    if(myid > 0){

        PRF_CRECV_INT(node_zero, &shift_to_my_node_count, 1, node_zero);

        if(shift_to_my_node_count > 0){
            list_of_int = (int*)malloc(4 * shift_to_my_node_count * sizeof(int));

            list_of_w0 = (double*)malloc(shift_to_my_node_count * sizeof(double));

            PRF_CRECV_INT(node_zero, list_of_int, 4 * shift_to_my_node_count, node_zero);

            PRF_CRECV_REAL(node_zero, list_of_w0, shift_to_my_node_count, node_zero);

            for(i_shift = 0; i_shift < shift_to_my_node_count; i_shift++){

                shift_to_my_node[i_shift].c0 =     list_of_int[(4* i_shift + 0)];
                shift_to_my_node[i_shift].node0 =  list_of_int[(4* i_shift + 1)];
                shift_to_my_node[i_shift].c1 =     list_of_int[(4* i_shift + 2)];
                shift_to_my_node[i_shift].node1 =  list_of_int[(4* i_shift + 3)];
                shift_to_my_node[i_shift].w0 =     list_of_w0[i_shift];
            }

            free(list_of_int);
            free(list_of_w0);
        }
    }

    {

        free(shift_to_my_node_cal_coords);
        free(shifts_from_my_node);
        free(shifts_from_my_node_cal_coords);

        if(myid == 0){

            free(node_to_global_shift_count);
            free(global_to_node_shift_count);
            free(global_inter_node_shift);
            free(global_inter_node_shift_cal_coords);
        }
    }

    *shift_to_me = shift_to_my_node;

    return shift_to_my_node_count;
#endif // RP_NODE
    return 0;
}

/**
 * @brief This function calculates the standard deviation from the cell-center positions
 *        of a number of shifts and returns the corresponding diffusivity of these shifts
 *
 * @param new_shifts        array of C2C shifts whose standard deviation of the origin points should be calculated
 * @param len_new_shifts    length of new_shifts array
 * @param timestep_size     used as a scaling parameter in the calculation of diffusivity
 * @param cell_centers      list of all cell_centers that are used to calculate the standard deviation.
 * @return the diffusivity of the given array of cell-to-cell shifts via their standard deviation
 */
double get_interpolation_diffusivity(const C2C_shift_type *new_shifts, int len_new_shifts, double timestep_size, double **cell_centers)
{
    int i, i_dim;
    double diff = 0.0, n = 0.0;
    double avg_displ[3] = {0.0};

    // calc number of valid shifts and store in n
    for(i = 0; i < len_new_shifts; i++){

        if(new_shifts[i].w0 > 0.0){

            n++;
        }
    }

    //calc standard deviation of shift origins
    for(i_dim = 0; i_dim < 3; i_dim++){

        // calc average of shift origins
        for(i = 0; i < len_new_shifts; i++){

            if(new_shifts[i].w0 > 0.0){

                avg_displ[i_dim] += new_shifts[i].w0 * cell_centers[i][i_dim];
            }
        }

        // calc average deviation from average of shift origins
        for(i = 0; i < len_new_shifts; i++){

            if(new_shifts[i].w0 > 0.0){

                diff += new_shifts[i].w0 * (cell_centers[i][i_dim] - avg_displ[i_dim])
                                         * (cell_centers[i][i_dim] - avg_displ[i_dim]);
            }
        }
    }

    // return diffusivity
    if(n > 1)
        return (n / (n-1.0) * diff) / (2.0 * timestep_size);

    return 0;
}

int **malloc_outbound_cell_ids_per_node(int *requests, const C2C_shift_type *shifts, int len_shifts)
{
    int i_shift, j_shift, i_node, i_cell;
    int **outbound_cell_ids = (int**)malloc(compute_node_count * sizeof(int*));

    // get number of outbound requests for each node
    for(i_shift = 0; i_shift < len_shifts; i_shift++){

        if(shifts[i_shift].node0 == myid) continue;

        int is_duplicate = 0;

        for(j_shift = 0; j_shift < i_shift && !is_duplicate; j_shift++){

            if(shifts[i_shift].node0 == shifts[j_shift].node0 && shifts[i_shift].c0 == shifts[j_shift].c0)

                is_duplicate = 1;
        }

        if(!is_duplicate){

            requests[shifts[i_shift].node0]++;
        }
    }

    // allocate space for storing cell_ids
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(requests[i_node] == 0){

            outbound_cell_ids[i_node] = NULL;
            continue;
        }

        outbound_cell_ids[i_node] = (int*)malloc(requests[i_node] * sizeof(int));

        for(i_cell = 0; i_cell < requests[i_node]; i_cell++){

            outbound_cell_ids[i_node][i_cell] = -1;
        }
    }

    // get requested cell_ids for each node
    for(i_shift = 0; i_shift < len_shifts; i_shift++){

        int first_free_slot = 0;

        while(outbound_cell_ids[shifts[i_shift].node0][first_free_slot] >= 0
              && outbound_cell_ids[shifts[i_shift].node0][first_free_slot] != shifts[i_shift].c0){

            first_free_slot++;
        }

        if(outbound_cell_ids[shifts[i_shift].node0][first_free_slot] < 0){ // reduntant: && first_free_slot < requests[shifts[i_shift].node0]){

            outbound_cell_ids[shifts[i_shift].node0][first_free_slot] = shifts[i_shift].c0;
        }
    }

    return outbound_cell_ids;
}

int **malloc_inbound_cell_ids_per_node(const int *requests)
{
    int i_node;
    int **inbound_cell_ids = (int**)malloc(compute_node_count * sizeof(int*));

    // allocate space for storing cell_ids
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(requests[i_node] == 0){

            inbound_cell_ids[i_node] = NULL;
            continue;
        }

        inbound_cell_ids[i_node] = (int*)malloc(requests[i_node] * sizeof(int));
    }

    return inbound_cell_ids;
}

double ***malloc_cell_centers(const int *requests)
{
    int i_node, i_cell;
    double ***cell_centers_per_node = (double***)malloc(compute_node_count * sizeof(double**));

    // allocate space for storing cell_centers
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(requests[i_node] == 0){

            cell_centers_per_node[i_node] = NULL;
            continue;
        }

        double *temp = (double*)malloc(3 * requests[i_node] * sizeof(double));
        cell_centers_per_node[i_node] = (double**)malloc(requests[i_node] * sizeof(double*));

        for(i_cell = 0; i_cell < requests[i_node]; i_cell++){

            cell_centers_per_node[i_node][i_cell] = &temp[3 * i_cell];
        }
    }

    return cell_centers_per_node;
}

double **malloc_cell_centers_parallel(const C2C_shift_type *shifts, int len_shifts, double **local_cell_centers)
{
    int i_node, i_shift, i_cell, i_dim;

    //setup the cell_centers to be returned to the caller
    double **cell_centers;

    if(len_shifts > 0){

        cell_centers = (double**)malloc(len_shifts * sizeof(double*));

        double *temp = (double*)malloc(3*len_shifts * sizeof(double));

        for(i_shift = 0; i_shift < len_shifts; i_shift++){

            cell_centers[i_shift] = &temp[i_shift * 3];
        }
    }
    else{

        cell_centers = NULL;
    }

    // malloc and init requests_per_node
    int *inbound_requests_per_node = (int*)malloc(compute_node_count * sizeof(int));
    int *outbound_requests_per_node = (int*)malloc(compute_node_count * sizeof(int));

    for(i_node = 0; i_node < compute_node_count; i_node++){

        inbound_requests_per_node[i_node] = 0; //not necessary - overwritten by RECV
        outbound_requests_per_node[i_node] = 0;
    }

    //calculate the amount of outbound requests as well as the requested cell id's for each node
    int     **outbound_cell_ids     = malloc_outbound_cell_ids_per_node(outbound_requests_per_node, shifts, len_shifts);
    double ***outbound_cell_centers = malloc_cell_centers(outbound_requests_per_node);

    // send amout of requests for cell_centers to each node
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(i_node == myid)
            continue;

        PRF_ISEND_INT(i_node, &outbound_requests_per_node[i_node], 1, myid);
    }

    // receive amount of requests for cell_centers from each node
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(i_node == myid)
            continue;

        PRF_IRECV_INT(i_node, &inbound_requests_per_node[i_node], 1, i_node);
    }

    PRF_WAIT_ALL();

    // malloc space for the inbound cell_ids
    int     **inbound_cell_ids     = malloc_inbound_cell_ids_per_node(inbound_requests_per_node);
    double ***inbound_cell_centers = malloc_cell_centers(inbound_requests_per_node);

    // send outbound cell_ids
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(outbound_requests_per_node[i_node] == 0)
            continue;

        PRF_ISEND_INT(i_node, &outbound_cell_ids[i_node][0], outbound_requests_per_node[i_node], myid);
    }

    // receive inbound cell_ids
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(inbound_requests_per_node[i_node] == 0)
            continue;

        PRF_IRECV_INT(i_node, &inbound_cell_ids[i_node][0], inbound_requests_per_node[i_node], i_node);
    }

    PRF_WAIT_ALL();

    // setup cell_centers for sending them by using the local list of cell centers
    for(i_node = 0; i_node < compute_node_count; i_node++){

        for(i_cell = 0; i_cell < inbound_requests_per_node[i_node]; i_cell++){

            for(i_dim = 0; i_dim < 3; i_dim++){

                inbound_cell_centers[i_node][i_cell][i_dim] = local_cell_centers[inbound_cell_ids[i_node][i_cell]][i_dim];
            }
        }
    }

    // send cell_centers to nodes
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(inbound_requests_per_node[i_node] == 0)
            continue;

        PRF_ISEND_REAL(i_node, &inbound_cell_centers[i_node][0][0], inbound_requests_per_node[i_node] * 3, myid);
    }

    // receive cell_centers from nodes
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(outbound_requests_per_node[i_node] == 0)
            continue;

        PRF_IRECV_REAL(i_node, &outbound_cell_centers[i_node][0][0], outbound_requests_per_node[i_node] * 3, i_node);
    }

    PRF_WAIT_ALL();

    // store the cell centers from multiple nodes in a single list, whose entries contain the cell center of the corresponding i_shift
    for(i_node = 0; i_node < compute_node_count; i_node++){

        for(i_cell = 0; i_cell < outbound_requests_per_node[i_node]; i_cell++){

            for(i_shift = 0; i_shift < len_shifts; i_shift++){

                if(shifts[i_shift].c0 == outbound_cell_ids[i_node][i_cell] && shifts[i_shift].node0 == i_node){

                    for(i_dim = 0; i_dim < 3; i_dim++){

                        cell_centers[i_shift][i_dim] = outbound_cell_centers[i_node][i_cell][i_dim];
                    }
                }
            }
        }
    }

    // store local cell centers in the new list as well
    for(i_shift = 0; i_shift < len_shifts; i_shift++){

        if(shifts[i_shift].node0 == myid){

            for(i_dim = 0; i_dim < 3; i_dim++){

                cell_centers[i_shift][i_dim] = local_cell_centers[shifts[i_shift].c0][i_dim];
            }
        }
    }

    //free everything that was allocated except cell_centers
    for(i_node = 0; i_node < compute_node_count; i_node++){

        if(outbound_requests_per_node[i_node] > 0){

            free(outbound_cell_ids[i_node]);
            free(outbound_cell_centers[i_node][0]);
            free(outbound_cell_centers[i_node]);
        }

        if(inbound_requests_per_node[i_node] > 0){

            free(inbound_cell_ids[i_node]);
            free(inbound_cell_centers[i_node][0]);
            free(inbound_cell_centers[i_node]);
        }
    }

    free(outbound_cell_ids);
    free(inbound_cell_ids);
    free(outbound_cell_centers);
    free(inbound_cell_centers);

    free(outbound_requests_per_node);
    free(inbound_requests_per_node);

    return cell_centers;
}

void set_local_diffusion_field(double *local_diff, const C2C_shift_type *shifts, int len_shifts, double timestep_size, double **cell_centers, int is_parallel)
{
    int i_shift_prim, i_shift, shifts_to_cell_found;
    int cells_found = 0;

    C2C_shift_type *shifts_to_cell = (C2C_shift_type*)malloc(4 * sizeof(C2C_shift_type));
    double **cell_centers_to_cell = (double**)malloc(4 * sizeof(double*));
    int *f_cell_ids;

    if(len_shifts > 0){

        f_cell_ids = (int*)malloc(len_shifts * sizeof(int));
    }
    else{

        f_cell_ids = NULL;
    }

    // make a separate list of cell_ids in order to set them to -1 when they have already been used for the diffusion calculation
    for(i_shift = 0; i_shift < len_shifts; i_shift++){

        f_cell_ids[i_shift] = shifts[i_shift].c1;
    }

    // iterate the list via i_shift_prim, find interpolation shifts via i_shift with the same ID as i_shift_prim, put them in a list, set them to -1
    i_shift_prim = 0;

    while(i_shift_prim < len_shifts){

        if(f_cell_ids[i_shift_prim] == -1){

            i_shift_prim++;
            continue;
        }

        i_shift = i_shift_prim + 1;

        shifts_to_cell[0] = shifts[i_shift_prim];

        if(is_parallel){

            cell_centers_to_cell[0] = cell_centers[i_shift_prim];
        }
        else{

            cell_centers_to_cell[0] = cell_centers[shifts[i_shift_prim].c0];
        }

        shifts_to_cell_found = 1;
        f_cell_ids[i_shift_prim] = -1;

        while(i_shift < len_shifts && shifts_to_cell_found < 4){

            if(f_cell_ids[i_shift] == shifts[i_shift_prim].c1){

                shifts_to_cell[shifts_to_cell_found] = shifts[i_shift];

                if(is_parallel){

                    cell_centers_to_cell[shifts_to_cell_found] = cell_centers[i_shift];
                }
                else{

                    cell_centers_to_cell[shifts_to_cell_found] = cell_centers[shifts[i_shift].c0];
                }

                shifts_to_cell_found++;
                f_cell_ids[i_shift] = -1;
            }

            i_shift++;
        }

        local_diff[shifts[i_shift_prim].c1] = get_interpolation_diffusivity(shifts_to_cell, shifts_to_cell_found, timestep_size, cell_centers_to_cell);

        i_shift_prim++;
        cells_found++;
    }

    free(shifts_to_cell);
    free(cell_centers_to_cell);
}

/*************************************************************************************/
void rCFD_calibrate_C2Cs(rCFD_type *rcfd)
/*************************************************************************************/
{
#if RP_NODE

    /* known limitations:

        ->  single phase
        ->  single layer
    */

#if 1   // local vars
    int     i_dim, i_phase, i_shift;
    int     i_layer = rcfd->Solver->current_layer;
    int     i_per_node_shift;
    int     node0, node1, c1;
    int     number_of_shifts_wo_calibration, number_of_per_node_shifts, shift_to_my_node_count = 0;
    double  **per_node_shift_cal_coord = NULL;
    C2C_shift_type  *per_node_shift = NULL, *shift_to_my_node = NULL;
#endif

    if((rcfd->Solver->cal_reset_counter > 1) && ((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0)){

        // init _C.vof
        if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof == 1)){

            fluent_set_vof(rcfd, i_layer);
        }

        // generate calibration C2C shifts for all phases
        {
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                // propagate information to get initial displacement pattern (only intra-process)
                rCFD_test_displacement(rcfd, i_phase, 0);

                // create new c2c shifts by calibration
                {
                    // initializations, allocation of per_node_shift(_cal_coords)
                    {
                        number_of_shifts_wo_calibration = rcfd->Tracer->monitor_counter[i_phase];

                        i_per_node_shift = 0;

                        for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                            node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                            node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                            if(node0 == node1){

                                i_per_node_shift++;
                            }
                        }

                        number_of_per_node_shifts = i_per_node_shift;

                        if(number_of_per_node_shifts > 0){
                            // x 4 because of new calibration shifts
                            per_node_shift = (C2C_shift_type*)malloc(4 * number_of_per_node_shifts * sizeof(C2C_shift_type));

                            // x 3 because of 3-dim coords
                            int i;
                            double *temp = (double*)malloc(3 * number_of_per_node_shifts * sizeof(double));
                            per_node_shift_cal_coord = (double**)malloc(number_of_per_node_shifts * sizeof(double*));

                            for(i = 0; i < number_of_per_node_shifts; ++i){

                                per_node_shift_cal_coord[i] = &temp[3*i];
                            }
                        }
                    }

                    // consider per_node tracers (intra-process)
                    {
                        // fill per_node_shifts(_cal_coords)
                        {
                            i_per_node_shift = 0;

                            for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                                node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                                node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                                if(node0 == node1){

                                    rCFD_shiftcpy(&per_node_shift[i_per_node_shift], &rcfd->Tracer->shifts[i_phase][i_shift]);

                                    c1 = per_node_shift[i_per_node_shift].c1;

                                    for(i_dim = 0; i_dim < 3; i_dim++){

                                        per_node_shift_cal_coord[i_per_node_shift][i_dim] = _C(i_layer).cfd_displ[i_phase][c1][i_dim];    // real-world coord.
                                    }

                                    i_per_node_shift++;
                                }
                            }
                        }

                        // add new tracers by calibration
                        {
                            int number_of_new_shifts = rcfd_calibrate_shifts(rcfd, i_layer, i_phase,
                                per_node_shift, per_node_shift_cal_coord, number_of_per_node_shifts);

                            if(number_of_new_shifts > 0){

                                number_of_per_node_shifts += number_of_new_shifts;
                            }
                        }
                    }

                    // consider inter-process shifts
                    if(rcfd->Calibration_Dict->calibration_parallel_on){

                         shift_to_my_node_count = rCFD_calibrate_parallel_C2Cs(rcfd, i_layer, i_phase, &shift_to_my_node);
                    }

                    // refill rcfd->Tracer->shifts[i_phase] with per_node_shift and shift_to_my_node
                    {

                        for(i_shift = 0; i_shift < number_of_per_node_shifts; i_shift++){

                            rCFD_shiftcpy(&rcfd->Tracer->shifts[i_phase][i_shift], &per_node_shift[i_shift]);
                        }

                        if(rcfd->Calibration_Dict->calibration_parallel_on){

                            for(i_shift = 0; i_shift < shift_to_my_node_count; i_shift++){

                                rCFD_shiftcpy(&rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)], &shift_to_my_node[i_shift]);
                            }
                        }

                        rcfd->Tracer->monitor_counter[i_phase] = number_of_per_node_shifts + shift_to_my_node_count;
                    }

                    // free local vars
                    {
                        free(per_node_shift);
                        per_node_shift = NULL;

                        if(per_node_shift_cal_coord){
                            free(per_node_shift_cal_coord[0]);
                            free(per_node_shift_cal_coord);
                            per_node_shift_cal_coord = NULL;
                        }
                        free(shift_to_my_node);
                        shift_to_my_node = NULL;
                    }
                }

                // propagate information to get final displacement pattern (only intra-process)
                rCFD_test_displacement(rcfd, i_phase, 1);

                set_local_diffusion_field(_C(i_layer).local_diff[0][i_phase],
                                          rcfd->Tracer->shifts[i_phase],
                                          number_of_per_node_shifts,
                                          rcfd->Solver_Dict->global_time_step,
                                          _C(i_layer).x,
                                          0);

                double **cell_centers_parallel = malloc_cell_centers_parallel(&(rcfd->Tracer->shifts[i_phase][number_of_per_node_shifts]),
                                                                              shift_to_my_node_count,
                                                                              _C(i_layer).x);

                // no need to set a diffusion field or free cell_centers_parallel if there are no parallel shifts
                //(but the allocation process above uses parallel communication, so it always needs to happen)
                if(shift_to_my_node_count > 0){

                    set_local_diffusion_field(_C(i_layer).local_diff[0][i_phase],
                                              &(rcfd->Tracer->shifts[i_phase][number_of_per_node_shifts]),
                                              shift_to_my_node_count,
                                              rcfd->Solver_Dict->global_time_step,
                                              cell_centers_parallel,
                                              1);
                }

                if(cell_centers_parallel){

                    free(cell_centers_parallel[0]);
                    free(cell_centers_parallel);
                    cell_centers_parallel = NULL;
                }
            }
        }
    }
#endif // RP_NODE
}

/*************************************************************************************/
void rCFD_write_C2Cs(rCFD_type *rcfd)
/*************************************************************************************/
{
#if RP_NODE

    int write_C2C_now;

    // decide whether to write C2C shifts at this function call
    {
        write_C2C_now = 0;

        // no calibration (old version of tracer based C2Cs)
        if(rcfd->Solver_Dict->shifts_from_displacement_fields_on == 0){

            int shifts_ready2write = PRF_GIHIGH1(rcfd->Tracer->ready2write);

            if((shifts_ready2write) && (rcfd->Tracer->frame_counter < rcfd->Solver_Dict->number_of_frames)){

                write_C2C_now = 1;
            }
        }
        // displacement field based calibration
        else{

            if((rcfd->Solver->cal_reset_counter > 1) &&
               ((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0) &&
               (rcfd->Tracer->frame_counter < rcfd->Solver_Dict->number_of_frames)){

                write_C2C_now = 1;
            }
        }
    }

    if( write_C2C_now){

        int i_state, i_frame, i_phase, i_layer;
        int stored_C2C_count;

        i_state = rcfd->Solver->current_state;
        i_layer = rcfd->Solver->current_layer;
        i_frame = rcfd->Tracer->frame_counter;

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            stored_C2C_count = rcfd_shift_write(rcfd, i_state, i_frame, i_phase, i_layer);
            stored_C2C_count = PRF_GISUM1(stored_C2C_count);

            rcfd_report0(rcfd, RC_WRITE_C2C, RP_INFO, "rCFD_write_C2Cs: total number of shifts %d (i_state %d i_frame %d, i_phase %d i_layer %d)",
                stored_C2C_count, i_state, i_frame, i_phase, i_layer);
        }

        rcfd->Tracer->frame_counter++;

        rcfd->Tracer->ready2write = 0;
    }
    else{

       rcfd_report0(rcfd, RC_WRITE_C2C, RP_INFO, "rCFD_write_C2Cs: no Tracer frame written; already wrote %d frames", rcfd->Tracer->frame_counter);
    }

#endif // RP_NODE
}

/**
 * @brief Uses the first and second moment of the propagator of a field to calculate the cell-wise diffusion constant
 *        Uses the following approximation: diff_const = tr(diff_ij - displ_i * displ_j) / (2 * timestep_size)
 *
 * @param diff  6D vector of the displacement (first moment of the propagator) and
 *              the second moment of the propagator (xx, yy and zz components) for the current cell
 * @param timestep_size the time that passed for the first and second moment
 * @return the diffusion constant for the current cell
 */
double get_diff_const(const double *diff, double timestep_size)
{
    double diff_const = 0.0;
    int i_dim;

    // use the trace of diff to calculate the diff_const
    for(i_dim = 0; i_dim < 3; i_dim++){

        diff_const += diff[i_dim + 3] - diff[i_dim] * diff[i_dim];
    }

    return diff_const / (2 * timestep_size);
}

/**
 * @brief Extends the rcfd database by one frame when the rCFD time-step is reached.
 * @param rcfd the current rcfd data struct
 */
/*************************************************************************************/
void rCFD_write_fields(rCFD_type* rcfd)
/*************************************************************************************/
{
#if RP_NODE

#if 1   /*local vars */

    int     i_state, i_norm, i_phase, i_phase_fluent, i_cell, i_fluent_cell, i_thread, i_layer, i_rec_user;

    int     total_number_of_norms, total_number_of_cells;

    double  *_C_vof_tmp = NULL, *_C_local_diff_tmp = NULL;

    Domain  *d=Get_Domain(1);

    Thread  *t = NULL, *t_phase = NULL;

    FILE    *f_out = NULL;

    char    file_name[80];

#endif

    i_layer = 0;

    rcfd->Tracer->monitoring_started = PRF_GIHIGH1(rcfd->Tracer->monitoring_started);

    //if ((rcfd->Tracer->monitoring_started) && (NORMS_WRITE_INTERVAL) && (NORM_DATABASE_NOT_FULL)){
    if((rcfd->Solver->cal_reset_counter > 0) && (((N_TIME + (int)floor(rcfd->Solver_Dict->time_steps_per_monitoring_interval/2.0)) % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0)){

        /* 1. calc norms */
        {
            i_norm = 0;

            if(rcfd->Norm_Dict->format == standard){

                thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell,t){

                    if((i_fluent_cell % rcfd->Norm_Dict->coarse_graining) == 0){

                        if(rcfd->Solver_Dict->number_of_phases == 1){

                            rcfd->Norms->norm[i_norm] = sqrt(   C_U(i_fluent_cell,t) * C_U(i_fluent_cell,t) +
                                                                C_V(i_fluent_cell,t) * C_V(i_fluent_cell,t) +
                                                                C_W(i_fluent_cell,t) * C_W(i_fluent_cell,t) );
                        }
                        else{

                            t_phase = THREAD_SUB_THREAD(t, 0);

                            rcfd->Norms->norm[i_norm] = C_VOF(i_fluent_cell, t_phase);
                        }

                        i_norm++;
                    }

                }end_c_loop_int(i_fluent_cell,t)}}
            }
            else{

                rcfd->rCFD_UDF->_user_set_norm(myrcfd);
            }
        }

        /* 2. write norms */
        {
            i_state = rcfd->Solver->current_state;

            sprintf(file_name,"%s_%d_%d", rcfd->File_Dict->Norm_filename, i_state, myid);

            if(rcfd->Norms->frame_counter == 0){

                f_out = fopen(file_name, "w");
            }
            else{

                f_out = fopen(file_name, "a");
            }

            if(f_out == NULL){

                Message("\n... ERROR: rCFD_write_Norms: f_out == NULL ...\n");
                return;
            }

            fprintf(f_out,"%d \n", rcfd->Norms->number_of_norms);

            for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                fprintf(f_out,"%e \n", rcfd->Norms->norm[i_norm]);
            }

            fclose(f_out);

            total_number_of_norms = PRF_GISUM1(rcfd->Norms->number_of_norms);

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_UNKNOWN, "\n...rCFD_write_fields");

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "wrote norm frame # %d with %d values", rcfd->Norms->frame_counter, total_number_of_norms);
        }

        /* 3. write vof Files */
        if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof)){

            i_state = rcfd->Solver->current_state;

            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                // open file
                {
                    sprintf(file_name,"%s_%d_%d_%d", rcfd->File_Dict->vof_filename, i_state, i_phase, myid);

                    if(rcfd->Norms->frame_counter == 0){

                        f_out = fopen(file_name, "w");
                    }
                    else{

                        f_out = fopen(file_name, "a");
                    }

                    if(f_out == NULL){

                        Message("\n... ERROR: rCFD_write_Norms: vof: f_out == NULL ...\n");
                        return;
                    }
                }

                fprintf(f_out,"%d \n", _CELL_DICT(i_layer).number_of_cells);

                // transfer fluent vof to temporal rCFD_vof field
                {
                    _C_vof_tmp = (double*)malloc(_CELL_DICT(i_layer).number_of_cells * sizeof(double));

                    i_phase_fluent = fluent_get_phase_id(rcfd, i_phase);

                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){

                        t_phase = THREAD_SUB_THREAD(t, i_phase_fluent);

                        i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                        begin_c_loop_all(i_fluent_cell,t){

                            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                            _C_vof_tmp[i_cell] = C_VOF(i_fluent_cell, t_phase);

                        }end_c_loop_all(i_fluent_cell,t)

                    }}
                }

                // write rCFD field
                for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

                    fprintf(f_out,"%e \n", _C_vof_tmp[i_cell]);
                }

                // free temporal rCFD_vof field
                {
                    free(_C_vof_tmp);
                }

                fclose(f_out);

                total_number_of_cells = PRF_GISUM1(_CELL_DICT(i_layer).number_of_cells);

                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "wrote vof frame # %d of phase %d with %d values (incl. corona cells)",
                             rcfd->Norms->frame_counter, i_phase, total_number_of_cells);
            }
        }

        /* 4. write local_diff Files */
        if(rcfd->Solver_Dict->local_diff_on){

            i_state = rcfd->Solver->current_state;

            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                // open file
                {
                    sprintf(file_name,"%s_%d_%d_%d", rcfd->File_Dict->local_diff_filename, i_state, i_phase, myid);

                    if(rcfd->Norms->frame_counter == 0){

                        f_out = fopen(file_name, "w");
                    }
                    else{

                        f_out = fopen(file_name, "a");
                    }

                    if(f_out == NULL){

                        Message("\n... ERROR: rCFD_write_Norms: vof: f_out == NULL ...\n");
                        return;
                    }
                }

                fprintf(f_out,"%d \n", _CELL_DICT(i_layer).number_of_cells);

                // transfer fluent C_MU_EFF to temporal _C_local_diff field (sub-grid momentum diffusion)
                {
                    _C_local_diff_tmp = (double*)malloc(_CELL_DICT(i_layer).number_of_cells * sizeof(double));

                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){

                        if(rcfd->Solver_Dict->number_of_phases > 1){

                            t_phase = THREAD_SUB_THREAD(t, i_phase);
                        }
                        else{

                            t_phase = t;
                        }

                        i_thread =  Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                        begin_c_loop_all(i_fluent_cell, t){

                            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                            if(rcfd->Solver_Dict->local_diff_format == viscosity_based_format){

                                _C_local_diff_tmp[i_cell] = C_MU_EFF(i_fluent_cell, t_phase) / C_R(i_fluent_cell, t_phase)
                                        - _C(i_layer).local_diff[0][i_phase][i_cell];   // (m2/s)

                                if(_C_local_diff_tmp[i_cell] < 0.0){

                                    _C_local_diff_tmp[i_cell] = 0.0;
                                }
                            }

                        }end_c_loop_all(i_fluent_cell, t)

                    }}
                }

                // write rCFD field
                for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

                    if(rcfd->Solver_Dict->local_diff_format == viscosity_based_format){

                        fprintf(f_out,"%e \n", _C_local_diff_tmp[i_cell]);
                    }
                    else if(rcfd->Solver_Dict->local_diff_format == field_based_format){

                        double temp = get_diff_const(_C(i_layer).cfd_diff [i_phase][i_cell], rcfd->Solver_Dict->global_time_step)
                                        - _C(i_layer).local_diff[0][i_phase][i_cell];

                        if(temp < 0.0) temp = 0.0;

                        fprintf(f_out,"%e \n", temp);
                    }
                }

                // free temporal rCFD_vof field
                {
                    free(_C_local_diff_tmp);
                }

                fclose(f_out);

                total_number_of_cells = PRF_GISUM1(_CELL_DICT(i_layer).number_of_cells);

                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "wrote local_diff frame # %d of phase %d with %d values (incl. corona cells)",
                             rcfd->Norms->frame_counter, i_phase, total_number_of_cells);
            }
        }

        /* 5. write rec_user Files */
        if(_CELL_DICT(i_layer).number_of_rec_user_vars > 0){

            rcfd->rCFD_UDF->_user_set_rec_vars(myrcfd, i_layer);

            // open file
            {
                i_state = rcfd->Solver->current_state;

                sprintf(file_name,"%s_%d_%d", rcfd->File_Dict->rec_user_filename, i_state, myid);

                if(rcfd->Norms->frame_counter == 0){

                    f_out = fopen(file_name, "w");
                }
                else{

                    f_out = fopen(file_name, "a");
                }

                if(f_out == NULL){

                    Message("\nERROR: rCFD_write_fields(%d): rec_user: f_out == NULL ...\n");
                    return;
                }
            }

            // write rec_user field (int cells)
            {
                fprintf(f_out,"%d \n", _CELL_DICT(i_layer).number_of_int_cells);

                for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                    for(i_rec_user = 0; i_rec_user < _CELL_DICT(i_layer).number_of_rec_user_vars; i_rec_user++){

                        fprintf(f_out,"%e ", _C(i_layer).rec_user[0][i_cell][i_rec_user]);
                    }

                    fprintf(f_out,"\n");
                }
            }

            fclose(f_out);

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... rec_user frame # %d written ...", rcfd->Norms->frame_counter);
        }

        rcfd->Norms->frame_counter++;
    }
    else{

        rcfd_report0(rcfd, RC_WRITE_C2C, RP_INFO, "rCFD_write_fields: no field frame written; already wrote %d frames", rcfd->Tracer->frame_counter);
    }
#endif // RP_NODE
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_write_Rec)
/*************************************************************************************/
{
#if RP_NODE

    double  **Norm_Database;

    int     i_state, i_norm, i_cell, i_tmp, i_layer = 0;

    FILE    *f_in = NULL;

#endif // RP_NODE

    int     i_frame, i_frame2, i_island;

    int     number_of_jumps;

    double  norm, diff;

    char    file_name[80];

    rCFD_type  *rcfd = (rCFD_type*)myrcfd;

#if RP_HOST

    double  Rec_matrix[rcfd->Solver_Dict->number_of_frames][rcfd->Solver_Dict->number_of_frames];

    int     Rec_jump[rcfd->Solver_Dict->number_of_frames];

    double  Rec_jump_diff[rcfd->Solver_Dict->number_of_frames];

    FILE    *f_out = NULL;
#endif // RP_HOST

    /* read Norms */
    {
#if RP_NODE

#if 0
        Norm_Database = malloc_r_2d(rcfd->Solver_Dict->number_of_frames, rcfd->Norms->number_of_norms);
#else
        int i, n = 0;
        double *data = (double*)malloc(sizeof(double) * rcfd->Solver_Dict->number_of_frames * rcfd->Norms->number_of_norms);
        Norm_Database = (double**)malloc(sizeof(double*) * rcfd->Solver_Dict->number_of_frames);

        for(i = 0; i < rcfd->Solver_Dict->number_of_frames; ++i){

            Norm_Database[i] = &data[n];
            n += rcfd->Norms->number_of_norms;
        }
#endif

        i_state = rcfd->Solver->current_state;

        sprintf(file_name,"%s_%d_%d", rcfd->File_Dict->Norm_filename, i_state, myid);

        f_in = fopen(file_name,"r");

        if(f_in == NULL){

            rcfd_report0(rcfd, RC_WRITE_REC, RP_ERROR, "rCFD_write_Rec: could not open file %s", file_name);
        }
        else{

            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                fscanf(f_in, "%d \n", &i_tmp);

                for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                    fscanf(f_in, "%le \n", &Norm_Database[i_frame][i_norm]);
                }
            }

            fclose(f_in);
        }
#endif // RP_NODE
    }

    number_of_jumps = 0;

    for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

        /* calc Rec_Matrix */
        {
#if RP_NODE
            double  mean_norm, sum_of_all_norms = 0.0;

            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                    sum_of_all_norms += Norm_Database[i_frame][i_norm];
                }
            }

            mean_norm = PRF_GRSUM1(sum_of_all_norms) /
                (double) PRF_GISUM1(rcfd->Norms->number_of_norms) /
                (double) rcfd->Solver_Dict->number_of_frames;
#endif // RP_NODE

            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                for(i_frame2 = 0; i_frame2 < rcfd->Solver_Dict->number_of_frames; i_frame2++){
#if RP_NODE
                    norm = 0.0;

                    for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                        i_cell = i_norm * rcfd->Norm_Dict->coarse_graining;

                        if( _C(i_layer).island_id[i_cell] == i_island){

                            diff = fabs(Norm_Database[i_frame][i_norm] - Norm_Database[i_frame2][i_norm]);

                            if(rcfd->Norm_Dict->larger_than_mean_norm_only){

                                if(diff > mean_norm){

                                    norm += diff;
                                }
                            }
                            else{

                                norm += diff;
                            }
                        }
                    }

                    norm = PRF_GRSUM1(norm);
#endif // RP_NODE
                    node_to_host_real_1(norm);
#if RP_HOST
                    Rec_matrix[i_frame][i_frame2] = norm;
                    Rec_matrix[i_frame2][i_frame] = norm;
#endif // RP_HOST
                }
            }
        }

        /* calc jumps */
        {
#if RP_HOST
            switch (rcfd->Rec_Dict->format){

                case quarter_jumps_format:
                {

                    int N1_4=(int)floor((double)rcfd->Solver_Dict->number_of_frames/4.);
                    int N2_4=(int)floor((double)rcfd->Solver_Dict->number_of_frames/2.);
                    int N3_4=(int)floor((double)rcfd->Solver_Dict->number_of_frames*3./4.);

                    int j_frame, j_frame_min = 0;

                    for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                        diff = 1e10; /* something large */

                        if(i_frame <= N1_4){

                            for(j_frame = N2_4; j_frame < N3_4; j_frame++){

                                if(Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];

                                    j_frame_min = j_frame;
                                }
                            }
                        }
                        else if(i_frame <= N2_4){

                            for(j_frame = N3_4; j_frame < rcfd->Solver_Dict->number_of_frames; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];

                                    j_frame_min = j_frame;
                                }
                            }
                        }
                        else if(i_frame <= N3_4){

                            for(j_frame = 0; j_frame < N1_4; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];

                                    j_frame_min = j_frame;
                                }
                            }
                        }
                        else{

                            for(j_frame = N1_4; j_frame < N2_4; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];

                                    j_frame_min = j_frame;
                                }
                            }
                        }

                        Rec_jump[i_frame] = j_frame_min;

                        Rec_jump_diff[i_frame] = diff;
                    }

                    break;
                }

                case off_diagonal_band_format:
                {
                    int j_frame, j_frame_min = 0;

                    for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                        diff = 1e10;

                        if(i_frame > rcfd->Rec_Dict->off_diagonal_band_width){

                            for(j_frame = 0; j_frame < (i_frame - rcfd->Rec_Dict->off_diagonal_band_width); j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];

                                    j_frame_min = j_frame;
                                }
                            }
                        }

                        if(i_frame < (rcfd->Solver_Dict->number_of_frames - rcfd->Rec_Dict->off_diagonal_band_width)){

                            for(j_frame = (i_frame + rcfd->Rec_Dict->off_diagonal_band_width); j_frame < rcfd->Solver_Dict->number_of_frames; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

                                    diff = Rec_matrix[i_frame][j_frame];

                                    j_frame_min = j_frame;
                                }
                            }
                        }

                        Rec_jump[i_frame] = j_frame_min;

                        Rec_jump_diff[i_frame] = diff;
                    }

                    break;
                }

                case replay_format:
                {
                    for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                        if(i_frame < (rcfd->Solver_Dict->number_of_frames - 1)){

                            Rec_jump[i_frame] = i_frame + 1;

                            Rec_jump_diff[i_frame] = Rec_matrix[i_frame][(i_frame + 1)];
                        }
                        else{

                            Rec_jump[i_frame] = 0;

                            Rec_jump_diff[i_frame] = Rec_matrix[i_frame][0];
                        }
                    }
                    break;
                }
            }
#endif // RP_HOST
        }
        /* write matrix, jumps */
        {
#if RP_HOST
            /* Rec Matrix */
            {
                sprintf(file_name, "%s_%d_%d_%d", rcfd->File_Dict->Matrix_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    rcfd_report0(rcfd, RC_WRITE_REC, RP_ERROR, "rCFD_write_Rec: could not open file %s", file_name);
                    return;
                }

                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    for(i_frame2 = 0; i_frame2 < rcfd->Solver_Dict->number_of_frames; i_frame2++){

                        fprintf(f_out, "%e ", Rec_matrix[i_frame][i_frame2]);
                    }

                    fprintf(f_out, "\n");
                }

                fclose(f_out);
            }

            /* Rec Path */
            {
                sprintf(file_name, "%s_%d_%d_%d", rcfd->File_Dict->Jump_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    rcfd_report0(rcfd, RC_WRITE_REC, RP_ERROR, "rCFD_write_Rec: could not open file %s", file_name);
                    return;
                }

                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    fprintf(f_out, "%d \n", Rec_jump[i_frame]);
                }

                fclose(f_out);

                number_of_jumps ++;
            }

            /* Rec Path Diff */
            {
                sprintf(file_name, "%s_diff_%d_%d_%d", rcfd->File_Dict->Jump_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    rcfd_report0(rcfd, RC_WRITE_REC, RP_ERROR, "rCFD_write_Rec: could not open file %s", file_name);
                    return;
                }

                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    fprintf(f_out, "%e \n", Rec_jump_diff[i_frame]);
                }

                fclose(f_out);
            }
#endif // RP_HOST
        }
    }

    /* free local vars */
    {
#if RP_NODE
#if 0
        free_r_2d(Norm_Database);
#else
        if(Norm_Database){

            free(Norm_Database[0]);
            free(Norm_Database);
        }
#endif
#endif // RP_NODE
    }

    rcfd_report0(rcfd, RC_WRITE_REC, RP_INFO, "rCFD_write_Rec: wrote %d jump vector(s)", number_of_jumps);
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_write_Topo)
/*************************************************************************************/
{
#if RP_NODE
    int     write_cell_nodes = 1;
    int     i_thread, i_cell, i_fluent_cell, i_face, i_fluent_face, i_dim;
    int     number_of_cells, number_of_faces, number_of_nodes;
    char    file_name[80];
    FILE    *f_out          = NULL;
    int     *face_c0        = NULL;
    int     *face_c1        = NULL;
    double  **face_area     = NULL;
    int     *cell_host      = NULL;
    double  *cell_volume    = NULL;
    double  **cell_x        = NULL;
    int     *cell_type      = NULL;         /* cell type for each cell */
    int     *number_of_cell_faces = NULL;   /* number of faces for each cell */
    int     **cell_node_ids = NULL;         /* number of nodes + list of node ids for each cell */
    int     number_of_polyhedra = 0;
    int     **number_of_poly_face_nodes = NULL; /* [i_polyhedron][i_face] */

    Domain  *d = Get_Domain(1);
    Thread  *t = NULL, *ct0 = NULL, *ct1 = NULL;

    rCFD_type  *rcfd = (rCFD_type*)myrcfd;

    if(!rcfd || !Fluent_Topo){

        Message("\n... ERROR: rCFD_write_Topo: rCFD not initialized ...\n");
        return;
    }

    /* Topo Path */
    {
        snprintf(file_name, 80, "%s_%d", rcfd->File_Dict->Topo_filename, myid);

        f_out = fopen(file_name, "w");

        if(f_out == NULL){

            Message("\n... ERROR: rCFD_write_Topo: f_out == NULL , Topo Filename: %s ...\n", file_name);
            return;
        }
    }

    number_of_cells = Fluent_Topo->number_of_int_cells + Fluent_Topo->number_of_ext_cells;
    number_of_faces = Fluent_Topo->number_of_int_faces + Fluent_Topo->number_of_ext_faces;
    number_of_nodes = Fluent_Topo->number_of_nodes;

    fprintf(f_out, "%d %d %d \n", number_of_cells, number_of_faces, write_cell_nodes ? number_of_nodes : 0);

    /* allocate cell memory */
    {
        int i, n = 0;
        double *data = (double*)malloc(sizeof(double) * number_of_cells * 3);
        cell_x = (double**)malloc(sizeof(double*) * number_of_cells);

        for(i = 0; i < number_of_cells; ++i){

            cell_x[i] = &data[n];
            n += 3;
        }

        cell_volume = (double*) malloc(sizeof(double) * number_of_cells);
        cell_host   = (int*)    malloc(sizeof(int)    * number_of_cells);
    }

    /* extract Fluent based cell values (x, vol, part) */
    {
        double  x[3];

        thread_loop_c(t, d){if(FLUID_CELL_THREAD_P(t)){

            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

            begin_c_loop_all(i_fluent_cell, t){

                /* write _C(i_layer).x, _C(i_layer).volume, host */
                {
                    i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                    C_CENTROID(x, i_fluent_cell, t);

                    for(i_dim = 0; i_dim < 3; ++i_dim){

                        cell_x[i_cell][i_dim] = x[i_dim];
                    }

                    cell_volume[i_cell] = C_VOLUME  (i_fluent_cell, t);
                    cell_host[i_cell]   = C_PART    (i_fluent_cell, t);
                }

            }end_c_loop_all(i_fluent_cell,t)
        }}
    }

    /* write Fluent based cell values (x, vol, part) */
    {
        for(i_cell = 0; i_cell < number_of_cells; ++i_cell){

            fprintf(f_out, "%e %e %e %e %d \n",
                    cell_x[i_cell][0], cell_x[i_cell][1], cell_x[i_cell][2],
                    cell_volume[i_cell], cell_host[i_cell]);
        }
    }

    /* free cell memory */
    {
        if(cell_x){

            free(cell_x[0]);
            free(cell_x);
        }

        free(cell_volume);
        free(cell_host);
    }

    /* allocate face memory */
    {
        int i, n = 0;
        double *data = (double*)malloc(sizeof(double) * number_of_faces * 3);
        face_area = (double**)malloc(sizeof(double*) * number_of_faces);

        for(i = 0; i < number_of_faces; ++i){

            face_area[i] = &data[n];
            n += 3;
        }

        face_c0     = (int*)malloc(sizeof(int) * number_of_faces);
        face_c1   = (int*)malloc(sizeof(int) * number_of_faces);
    }

    /* extract Fluent based face values (c0, c1, area) */
    {
        int c0, c1;
        double  A[3];
        int i_face_int = 0;
        int i_face_ext = 0;

        thread_loop_f(t,d){if(THREAD_TYPE(t)==THREAD_F_INTERIOR){begin_f_loop(i_fluent_face, t){

            c0 = (int)F_C0(i_fluent_face, t);
            c1 = (int)F_C1(i_fluent_face, t);

            ct0 = F_C0_THREAD(i_fluent_face, t);
            ct1 = F_C1_THREAD(i_fluent_face, t);

            if((c0 >= 0) && (c1 >= 0)){

                if((C_PART(c0, ct0) == myid) && (C_PART(c1, ct1) == myid)){

                    i_face = i_face_int;

                    i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(ct0)];

                    i_cell = Fluent_Topo->global_cell_id[i_thread][c0];

                    face_c0[i_face] = i_cell;

                    i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(ct1)];

                    i_cell = Fluent_Topo->global_cell_id[i_thread][c1];

                    face_c1[i_face] = i_cell;

                    F_AREA(A, i_fluent_face, t);

                    for(i_dim = 0; i_dim < 3; ++i_dim){

                        face_area[i_face][i_dim] = A[i_dim];
                    }

                    i_face_int++;
                }
                else if((C_PART(c0, ct0) == myid) || (C_PART(c1, ct1) == myid)){

                    i_face = Fluent_Topo->number_of_int_faces + i_face_ext;

                    i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(ct0)];

                    i_cell = Fluent_Topo->global_cell_id[i_thread][c0];

                    face_c0[i_face] = i_cell;

                    i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(ct1)];

                    i_cell = Fluent_Topo->global_cell_id[i_thread][c1];

                    face_c1[i_face] = i_cell;

                    /* eventually swap c0/c1 such that c1 is always corona cell */
                    if(C_PART(c0, ct0) != myid){

                        i_cell = face_c0[i_face];

                        face_c0[i_face] = face_c1[i_face];

                        face_c1[i_face] = i_cell;
                    }

                    F_AREA(A, i_fluent_face, t);

                    for(i_dim = 0; i_dim < 3; ++i_dim){

                        face_area[i_face][i_dim] = A[i_dim];
                    }

                    i_face_ext++;
                }
            }
        }end_f_loop(i_fluent_face, t)}}
    }

    /* write Fluent based face values (c0 c1) */
    {
        for(i_face = 0; i_face < number_of_faces; ++i_face){

            fprintf(f_out, "%d %d %e %e %e \n",
                    face_c0[i_face], face_c1[i_face],
                    face_area[i_face][0], face_area[i_face][1], face_area[i_face][2]);
        }
    }

    /* free face memory */
    {
        if(face_area){

            free(face_area[0]);
            free(face_area);
        }

        free(face_c0);
        free(face_c1);
    }


    /* append node and cell type (for dump during run) of all cells */
    if(write_cell_nodes){

        int i_node;
        int node_local_id = 0;
        Node *node;

        /* write nodes */
        {
            /* init node properties for all nodes */
            thread_loop_c(t, d){if(FLUID_CELL_THREAD_P(t)){

                begin_c_loop_all(i_fluent_cell, t){

                    c_node_loop(i_fluent_cell,t,i_node){

                        node = C_NODE(i_fluent_cell,t,i_node);

                        N_UDMI(node, NODE_VSITED)   =  0.0; // not yet visited

                        N_UDMI(node, NODE_LOCAL_ID) = -1.0; // not yet set
                    }
                }end_c_loop_all(i_fluent_cell,t)
            }}

            /* write node positions and set local node IDs */
            thread_loop_c(t, d){if(FLUID_CELL_THREAD_P(t)){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                begin_c_loop_all(i_fluent_cell, t){

                    c_node_loop(i_fluent_cell,t,i_node){

                        node = C_NODE(i_fluent_cell,t,i_node);

                        if(N_UDMI(node, NODE_VSITED) == 0.0){

                            fprintf(f_out, "%e %e %e \n", NODE_X(node), NODE_Y(node), NODE_Z(node));

                            N_UDMI(node, NODE_VSITED)   = 1.0;

                            N_UDMI(node, NODE_LOCAL_ID) = node_local_id;

                            node_local_id++;
                        }
                    }
                }end_c_loop_all(i_fluent_cell,t)
            }}
        }

        /* allocate cell node memory */
        {

            cell_type = malloc(sizeof(int) * number_of_cells);
            cell_node_ids = malloc(sizeof(int*) * number_of_cells); /* contains number of nodes followed by node IDs */
            number_of_cell_faces = malloc(sizeof(int) * number_of_cells);
        }

        /* collect cell node count and cell node IDs */
        {
            thread_loop_c(t, d){if(FLUID_CELL_THREAD_P(t)){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                begin_c_loop_all(i_fluent_cell, t){

                    i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                    cell_type[i_cell] = C_TYPE(i_fluent_cell, t); /* cell shape type */

                    number_of_cell_faces[i_cell] = C_NFACES(i_fluent_cell, t); /* cell face count */

                    if(number_of_cell_faces[i_cell] > MAX_FACES_PER_POLY_CELL_RCFD){

                        Message("\n... WARNING: rCFD supports max. %d faces per polyhedron, %d were detected in mesh\n",
                                myid, MAX_FACES_PER_POLY_CELL_RCFD, number_of_cell_faces[i_cell]);
                    }

                    if(cell_type[i_cell] == POLY_CELL){

                        number_of_poly_face_nodes = realloc(number_of_poly_face_nodes, sizeof(int*) * (number_of_polyhedra + 1));
                        number_of_poly_face_nodes[number_of_polyhedra] = malloc(sizeof(int) * number_of_cell_faces[i_cell]);
                        /* Note that C_NNODES(i_fluent_cell, t) is different from the sum of all face nodes F_NNODES(i_fluent_face, tf) */
                        cell_node_ids[i_cell] = (int*)malloc(sizeof(int) * 1);
                        cell_node_ids[i_cell][0] = 0;

                        c_face_loop(i_fluent_cell,t,i_face){

                            int i_fluent_face = C_FACE(i_fluent_cell, t, i_face);
                            Thread *tf = C_FACE_THREAD(i_fluent_cell, t, i_face);
                            int number_of_face_nodes = F_NNODES(i_fluent_face, tf);

                            number_of_poly_face_nodes[number_of_polyhedra][i_face] = number_of_face_nodes;
                            cell_node_ids[i_cell] = realloc(cell_node_ids[i_cell], sizeof(int) * (1 + cell_node_ids[i_cell][0] + number_of_face_nodes));

                            f_node_loop(i_fluent_face, tf, i_node){

                                node = F_NODE(i_fluent_face, tf, i_node);
                                cell_node_ids[i_cell][1+cell_node_ids[i_cell][0]+i_node] = N_UDMI(node, NODE_LOCAL_ID);
                            }
                            cell_node_ids[i_cell][0] += number_of_face_nodes;
                        }

                        ++number_of_polyhedra;
                    }
                    else
                    {
                        cell_node_ids[i_cell] = malloc(sizeof(int) * (1 + C_NNODES(i_fluent_cell, t)));
                        cell_node_ids[i_cell][0] = C_NNODES(i_fluent_cell, t); /* cell node count */

                        c_node_loop(i_fluent_cell,t,i_node){

                            if(i_node == MAX_NODES_PER_CELL_RCFD) break;

                            node = C_NODE(i_fluent_cell,t,i_node);

                            cell_node_ids[i_cell][i_node+1] = N_UDMI(node, NODE_LOCAL_ID);
                        }
                    }
                }end_c_loop_all(i_fluent_cell,t)
            }}
        }

        /* write cell type and local node IDs */
        /* cf. Ansys Fluent User's Guide - Solution Mode - Reading and Manipulating Meshes - Face-Node Connectivity in Ansys Fluent */
        /* and VTK File Formats - Simple Legacy Formats */
        {
            number_of_polyhedra = 0;

            for(i_cell = 0; i_cell < number_of_cells; ++i_cell){

                /* convert node order to VTK convention */
                switch(cell_type[i_cell]){

                case TRI_CELL:
                    if(cell_node_ids[i_cell][0] != 3){
                        Message("\n... ERROR: rCFD_write_Topo: unexpected number of nodes for cell type %d", cell_type[i_cell]);
                    }
                    // Fluent = VTK
                    fprintf(f_out, "%d %d %d %d \n", CT_TRIANGLE,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][2], cell_node_ids[i_cell][3]);
                    break;
                case TET_CELL:
                case QUAD_CELL:
                    if(cell_node_ids[i_cell][0] != 4){
                        Message("\n... ERROR: rCFD_write_Topo: unexpected number of nodes for cell type %d", cell_type[i_cell]);
                    }
#if RP_2D
                    // Fluent = VTK
                    fprintf(f_out, "%d %d %d %d %d \n", CT_QUADRILATERAL,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][2], cell_node_ids[i_cell][3], cell_node_ids[i_cell][4]);
#else // RP_3D
                    // Fluent =/= VTK
                    fprintf(f_out, "%d %d %d %d %d \n", CT_TETRAHEDRON,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][3], cell_node_ids[i_cell][2], cell_node_ids[i_cell][4]);
#endif // RP_2D
                    break;
                case PYRAMID_CELL:
                    if(cell_node_ids[i_cell][0] != 5){
                        Message("\n... ERROR: rCFD_write_Topo: unexpected number of nodes for cell type %d", cell_type[i_cell]);
                    }
                    // Fluent =/= VTK
                    fprintf(f_out, "%d %d %d %d %d %d \n", CT_PYRAMID,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][4], cell_node_ids[i_cell][3],
                            cell_node_ids[i_cell][2], cell_node_ids[i_cell][5]);
                    break;
                case WEDGE_CELL:
                    if(cell_node_ids[i_cell][0] != 6){
                        Message("\n... ERROR: rCFD_write_Topo: unexpected number of nodes for cell type %d", cell_type[i_cell]);
                    }
                    // Fluent = VTK
                    fprintf(f_out, "%d %d %d %d %d %d %d \n", CT_WEDGE,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][2], cell_node_ids[i_cell][3],
                            cell_node_ids[i_cell][4], cell_node_ids[i_cell][5], cell_node_ids[i_cell][6]);
                    break;
                case HEX_CELL:
                    if(cell_node_ids[i_cell][0] != 8){
                        Message("\n... ERROR: rCFD_write_Topo: unexpected number of nodes for cell type %d", cell_type[i_cell]);
                    }
                    // Fluent =/= VTK
                    fprintf(f_out, "%d %d %d %d %d %d %d %d %d \n", CT_HEXAHEDRON,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][4], cell_node_ids[i_cell][3], cell_node_ids[i_cell][2],
                            cell_node_ids[i_cell][5], cell_node_ids[i_cell][8], cell_node_ids[i_cell][7], cell_node_ids[i_cell][6]);
                    break;
                case POLY_CELL:
                    /* write cell type and face count */
                    fprintf(f_out, "%d %d ", CT_POLYHEDRON, number_of_cell_faces[i_cell]);
                    /* write the node count for each face */
                    for(i_face = 0; i_face < number_of_cell_faces[i_cell]; ++i_face){
                        fprintf(f_out, "%d ", number_of_poly_face_nodes[number_of_polyhedra][i_face]);
                    }
                    /* write all face nodes */
                    for(i_node = 1; i_node <= cell_node_ids[i_cell][0]; ++i_node){
                        fprintf(f_out, "%d ", cell_node_ids[i_cell][i_node]);
                    }
                    fprintf(f_out, "\n");
                    ++number_of_polyhedra;
                    break;
                default:
                    /* store any unsupported cell type as vertex */
                    Message("\n... WARNING: rCFD_write_Topo: unsupported cell type %d", cell_type[i_cell]);
                    fprintf(f_out, "%d %d \n", CT_VERTEX, cell_node_ids[i_cell][1]);
                    break;
                }
            }
        }

        /* free cell node memory */
        {
            if(number_of_poly_face_nodes){

                for(i_cell = 0; i_cell < number_of_polyhedra; ++i_cell){
                    free(number_of_poly_face_nodes[i_cell]);
                }
                free(number_of_poly_face_nodes);
            }

            if(cell_node_ids){

                for(i_cell = 0; i_cell < number_of_cells; ++i_cell){
                    free(cell_node_ids[i_cell]);
                }
                free(cell_node_ids);
            }

            free(cell_type);
            free(number_of_cell_faces);
        }
    }

    Message("\n...rCFD_write_Topo: wrote %s ...\n", file_name);
    fclose(f_out);
#endif // RP_NODE
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_free_all)
/*************************************************************************************/
{
    rcfd_close(myrcfd);
    fluent_free_topo();
}


/**
 * Meta function, which is called from fluent via execute-at-end and which calls all other
 * functions depending on the rcfd->Solver_Dict flags.
 */
/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_execute_at_end)
/*************************************************************************************/
{
    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    rCFD_write_fields(rcfd);

    if(rcfd->Solver_Dict->calibration_on){

        rCFD_generate_calibration_fields(rcfd);

        if(rcfd->Solver_Dict->shifts_from_displacement_fields_on){

            rCFD_generate_shifts_from_displacement(rcfd);
        }

        rCFD_calibrate_C2Cs(rcfd);
    }

    if((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0){

        rcfd->Solver->cal_reset_counter++;
    }

    rCFD_write_C2Cs(rcfd);
}
