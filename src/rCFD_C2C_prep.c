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

    enum{

        // first three uds are reserved for calibration
        uds_cal_x,
        uds_cal_y,
        uds_cal_z,

        // event additional user uds comes here

        _number_of_Fluent_uds
    };

#define _debug_calibration 1

#if _debug_calibration

    // in case of debug_calibration intermediate fields (displacement, errors) are written to UDMIs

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

        _number_of_rCFD_user_vars
    };

#endif

    static int p_vars_used_by_case = 0;

    void case_specific_scalar_update(int i_fluent_cell, Thread *t, int initialize, Tracked_Particle *p){

        return;
    }

    double case_specific_body_forces(Tracked_Particle *p, int i){

        return 0.0;
    }

#endif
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

        //loop_phases
        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            dt_cross_min[i_phase] = 1.e10;
            dt_cross_max[i_phase] = -1.e10;
        }
    }

    /* 2. set C.average_velocity, C.crossing_time, dt_cross_min/max */
    thread_loop_c(t,d){ begin_c_loop_int(i_fluent_cell, t){

        i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

        i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

        //loop_phases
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

        //loop_phases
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

#endif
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
#endif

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
#endif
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
#endif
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
#endif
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

        //loop_phases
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

            if(C_PART(i_fluent_cell, t) != myid) Message("\nWARNING: rcfd_init_tracers [%]: exterior start cell", myid);

            i_thread = Fluent_Topo->global_cell_thread_id[i_fluent_thread];

            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

            p->user[p_c0] = (double)i_cell;

            p->user[p_node0] = (double)myid;

            /* set phase_id, phase_vof, in case vof==0 set tracer invalid */
            {
                i_phase = (number_of_initialized_particles % rcfd->Solver_Dict->number_of_phases);

                p->user[p_phase_id] = (double)i_phase;

                p->state.rho = rcfd->Phase_Dict[i_phase].density;

                if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Phase_Dict[0].single_phase_vof)){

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

            //loop_phases
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                /* allocate max. number of shifts,
                   multiply by 2  because of tracer splitting in slow cells
                   by default, each phase has the same number_of_shifts */

                rcfd->Tracer->number_of_shifts[i_phase] = 2 * (node_last + 1) * number_of_cells_in_partition * rcfd->Tracer_Dict->number_of_Tracers_per_cell;

                /*if(rcfd->Solver_Dict->calibration_on){

                    // each cell is hit only once and then additional C2Cs are added by calibration
                    rcfd->Tracer->number_of_shifts[i_phase] = rcfd->Calibration_Dict->max_number_of_aligned_nb_cells * number_of_cells_in_partition;
                }*/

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
        //loop_phases
        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            number_of_valid_tracers[i_phase] = PRF_GISUM1(number_of_valid_tracers[i_phase]);

            number_of_invalid_tracers[i_phase] = PRF_GISUM1(number_of_invalid_tracers[i_phase]);
        }

        if(CURRENT_TIMESTEP > rcfd->Solver_Dict->global_time_step){

            rcfd_report0(rcfd, RC_INIT_TRACERS, RP_INFO, "CURRENT_TIMESTEP (%e) > Solver_Dict.global_time_step (%e)",
                          CURRENT_TIMESTEP, rcfd->Solver_Dict->global_time_step);
        }

        rcfd_report0(rcfd, RC_INIT_TRACERS, RP_INFO, "rcfd_init_tracers at timestep %ld", N_TIME);

        //loop_phases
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

#endif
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
            if((rcfd->Solver_Dict->number_of_phases == 1) || (rcfd->Phase_Dict[0].single_phase_vof)){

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
                //p->user[p_c0]       = (double)i_cell;
                //p->user[p_node0]    = (double)myid;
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

#endif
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

        case_specific_body_forces(p, i);
    }

#endif

    return 0.0;
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_generate_calibration_fields)
/*************************************************************************************/
{
#if RP_NODE

#if 1   // local vars

    int     i_dim, i_thread, i_fluent_cell, i_cell, i_layer, i_phase, i_phase_fluent;
    
    int     success_set_vof;

    double  x[3];

    Domain  *d = Get_Domain(1);

    Thread  *t = NULL, *t_phase = NULL;

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

#endif

    // sanity check
    {
        if(rcfd->Solver_Dict->calibration_on == 0){
            
            rcfd_report0(rcfd, RC_WRITE_C2C, RP_WARNING, "rCFD_generate_calibration_fields: Solver_Dict->calibration_on not set");

            return;
        }
    }

    if((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0){

        // write calibration field to _C(i_layer).cal_displ[i_phase][i_cell][i_dim]
        {
 
            // set i_layer, _C.vof
            {
                i_layer = rcfd->Solver->current_layer;
                
                if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof == 1)){
                    
                    success_set_vof = fluent_set_vof(rcfd, i_layer);
                    
                    if(!success_set_vof){
                    
                        rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_ERROR, "rCFD_generate_calibration_fields: could not set _C(i_layer).vof)");
                        
                        return;
                    }
                }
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
                            

                            for(i_dim = 0; i_dim < 3; i_dim ++){

                                _C(i_layer).cal_displ[i_phase][i_cell][i_dim] = C_UDSI(i_fluent_cell, t_phase, ((3 * i_phase) + uds_cal_x + i_dim));

#if _debug_calibration

                                C_UDMI(i_fluent_cell, t, (u_cal_x + i_dim)) = _C(i_layer).cal_displ[i_phase][i_cell][i_dim];

                                C_UDMI(i_fluent_cell, t, (u_cal_dx + i_dim)) = _C(i_layer).x[i_cell][i_dim];

                                C_UDMI(i_fluent_cell, t, (u_cal_dx + i_dim)) -= _C(i_layer).cal_displ[i_phase][i_cell][i_dim] * 
                                
                                    (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim]) + _C(i_layer).x_min_global[i_dim];
#endif
                            }
                        }
                        
                        // invalid vof cell
                        else{
                            
                            for(i_dim = 0; i_dim < 3; i_dim ++){

                                _C(i_layer).cal_displ[i_phase][i_cell][i_dim] = 0.0;

#if _debug_calibration

                                C_UDMI(i_fluent_cell, t, (u_cal_x + i_dim)) = 0.0;

                                C_UDMI(i_fluent_cell, t, (u_cal_dx + i_dim)) = 0.0;
#endif
                            }

                        }

                    }end_c_loop(i_fluent_cell, t)
                
                }

                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "rCFD_generate_calibration_fields: wrote calibration field for i_phase %d", i_phase);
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

                        for(i_dim = 0; i_dim < 3; i_dim ++){

                            C_UDSI(i_fluent_cell, t_phase, ((3 * i_phase) + uds_cal_x + i_dim)) = 
                            
                                (x[i_dim] - _C(i_layer).x_min_global[i_dim]) / (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim]);

                            if(THREAD_STORAGE(t_phase,SV_UDSI_M1(i_dim)) != NULL) C_UDSI_M1(i_fluent_cell, t_phase, ((3 * i_phase) + uds_cal_x + i_dim)) = 
                            
                                C_UDSI(i_fluent_cell, t_phase, ((3 * i_phase) + uds_cal_x + i_dim));
                                
                            if(THREAD_STORAGE(t_phase,SV_UDSI_M2(i_dim)) != NULL) C_UDSI_M2(i_fluent_cell, t_phase, ((3 * i_phase) + uds_cal_x + i_dim)) = 
                            
                                C_UDSI(i_fluent_cell, t_phase, ((3 * i_phase) + uds_cal_x + i_dim));
                        }

                    }end_c_loop(i_fluent_cell, t)
                }
                
                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "rCFD_generate_calibration_fields: reset_calibration_patterns for i_phase %d, reset_counter %d", i_phase, rcfd->Solver->cal_reset_counter);            
            }

            rcfd->Solver->cal_reset_counter++;
        }

    }

#endif
}

/*************************************************************************************/
DEFINE_PROFILE(rCFD_calibration_bc, t, i_uds)
/*************************************************************************************/
{
#if RP_NODE

    int     i_face, i_layer;

    double  x[3];

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    i_layer = rcfd->Solver->current_layer;

    begin_f_loop_int(i_face, t){

        F_CENTROID(x, i_face, t);

        switch (i_uds)
        {
            case uds_cal_x:
            {
                F_PROFILE(i_face, t, i_uds) = (x[0] - _C(i_layer).x_min_global[0]) / (_C(i_layer).x_max_global[0] - _C(i_layer).x_min_global[0]);

                break;
            }

            case uds_cal_y:
            {
                F_PROFILE(i_face, t, i_uds) = (x[1] - _C(i_layer).x_min_global[1]) / (_C(i_layer).x_max_global[1] - _C(i_layer).x_min_global[1]);

                break;
            }

            case uds_cal_z:
            {
                F_PROFILE(i_face, t, i_uds) = (x[2] - _C(i_layer).x_min_global[2]) / (_C(i_layer).x_max_global[2] - _C(i_layer).x_min_global[2]);

                break;
            }

            default: break;
        }

    }end_f_loop_int(i_face, t)

#endif
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_generate_shifts_from_displacement)
/*************************************************************************************/
{
#if RP_NODE

#if 1

    int     i_layer, i_phase, i_cell, i_dim;

    int     success_set_vof, primary_shift_count;

    double  **cal_coord = NULL;

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

#endif

    // sanity check
    {
        if(rcfd->Solver_Dict->calibration_on == 0){
            
            rcfd_report0(rcfd, RC_WRITE_C2C, RP_WARNING, "rCFD_generate_shifts_from_displacement: Solver_Dict->calibration_on not set");

            return;
        }
        
        if(rcfd->Solver_Dict->shifts_from_displacement_fields_on == 0){
            
            rcfd_report0(rcfd, RC_WRITE_C2C, RP_WARNING, "rCFD_generate_shifts_from_displacement: Solver_Dict->shifts_from_displacement_fields_on not set");

            return;
        }
    }

    if((rcfd->Solver->cal_reset_counter > 1) && ((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0)){

        // set i_layer, _C.vof
        {
            i_layer = rcfd->Solver->current_layer;
            
            if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof == 1)){
                
                success_set_vof = fluent_set_vof(rcfd, i_layer);
                
                if(!success_set_vof){
                
                    rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_ERROR, "rCFD_generate_shifts_from_displacement: could not set _C(i_layer).vof)");
                    
                    return;
                }
            }
        }
    
        // generate primary shifts for all phases
        {
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){   
                
                // allocate & set displacement field (real world coords)
                {
                    cal_coord = (double**)malloc(_CELL_DICT(i_layer).number_of_int_cells * sizeof(double*));

                    for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                        cal_coord[i_cell] = (double*)malloc(3 * sizeof(double));

                        for(i_dim = 0; i_dim < 3; i_dim++){
                            
                            cal_coord[i_cell][i_dim] = _C(i_layer).cal_displ[i_phase][i_cell][i_dim] *

                                                (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim]) + _C(i_layer).x_min_global[i_dim];     // real world coords
                        }
                    }
                    
                }

                // generate primary shifts
                {
                    primary_shift_count = rcfd_shift_from_displacement_fields(rcfd, i_layer, i_phase, cal_coord);

                    primary_shift_count = PRF_GISUM1(primary_shift_count);
                }

                // free local vars
                {
                    for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                        free(cal_coord[i_cell]);
                    }

                    free(cal_coord);
                }

                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "rCFD_generate_shifts_from_displacement (layer %d, phase %d): number of primary shifts: %d", i_layer, i_phase, primary_shift_count);
            }
        }
        
    }

#endif
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_reverse_C2Cs)
/*************************************************************************************/
{
#if RP_NODE

#define _local_debug_flag   0

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    rcfd->Tracer->ready2write = PRF_GIHIGH1(rcfd->Tracer->ready2write);

    if((rcfd->Tracer->ready2write == 1) && (TRACER_DATABASE_NOT_FULL) && (rcfd->Tracer_Dict->reverse_direction_on)){

#if 1   /* local vars */

        int     i_phase, i_tracer, i_tracer_rev, i_node, i_C2C, i_tmp;

        int     c0, c1, node0, node1, index_in_global_list, index_in_list;

        int     number_of_internal_stuck_C2Cs, number_of_internal_cross_cell_C2Cs, number_of_external_C2Cs, total_number_of_external_C2Cs = 0;

        int     *number_of_external_C2Cs_per_node = NULL, *list_of_int = NULL;

        //double  w0;

        C2C_shift_type  *global_external_C2Cs = NULL, *reverted_external_C2Cs = NULL;


#endif

        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            /* reverse C2C shifts */
            {

                // get numbers of internal stuck C2Cs, cross-cell internal C2Cs, and cross-proc C2Cs
                // share numbers with Node-0
                {
                    number_of_internal_stuck_C2Cs = 0;

                    number_of_internal_cross_cell_C2Cs = 0;

                    number_of_external_C2Cs = 0;

                    for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                        c0 =    rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                        node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                        c1 =    rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                        node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                        if((c0 == c1) && (node0 == node1)){

                            number_of_internal_stuck_C2Cs ++;
                        }

                        if((c0 != c1) && (node0 == node1)){

                            number_of_internal_cross_cell_C2Cs ++;
                        }

                        if(node0 != node1){

                            number_of_external_C2Cs ++;
                        }

                    }

                    if(_local_debug_flag){

                        Message("\nrCFD_write_C2Cs (%d): number_of_internal_stuck_C2Cs %d, number_of_internal_cross_cell_C2Cs %d, number_of_external_C2Cs %d",

                            myid, number_of_internal_stuck_C2Cs, number_of_internal_cross_cell_C2Cs, number_of_external_C2Cs);
                    }

                    if(myid > 0){

                        PRF_CSEND_INT(node_zero, &number_of_external_C2Cs, 1, myid);
                    }

                    if(myid == 0){

                        number_of_external_C2Cs_per_node = (int*)malloc((node_last + 1) * sizeof(int));

                        number_of_external_C2Cs_per_node[0] = number_of_external_C2Cs;

                        total_number_of_external_C2Cs = number_of_external_C2Cs;

                        compute_node_loop_not_zero(i_node){

                            PRF_CRECV_INT(i_node, &number_of_external_C2Cs_per_node[i_node], 1, i_node);

                            total_number_of_external_C2Cs += number_of_external_C2Cs_per_node[i_node];
                        }
                    }

                    if((myid == 0) && (_local_debug_flag)){

                        Message0("\nrCFD_write_C2Cs (%d): number_of_external_C2Cs_per_node\n", myid);

                        for(i_tmp = 0; i_tmp < (node_last + 1); i_tmp++){

                            Message0("%d\n", number_of_external_C2Cs_per_node[i_tmp]);
                        }

                        Message0("\nrCFD_write_C2Cs (%d): total_number_of_external_C2Cs %d\n", myid, total_number_of_external_C2Cs);
                    }

                }

                // send cross proc C2Cs to Node-0, Node-0 collects them into global list
                {
                    if(myid == 0){

                        // allocate and initialize global_external_C2Cs
                        {
                            global_external_C2Cs = (C2C_shift_type*)malloc(total_number_of_external_C2Cs * sizeof(C2C_shift_type));

                            for(i_C2C = 0; i_C2C < total_number_of_external_C2Cs; i_C2C++){

                                global_external_C2Cs[i_C2C].c0 = -1;
                                global_external_C2Cs[i_C2C].node0 = -1;
                                global_external_C2Cs[i_C2C].c1 = -1;
                                global_external_C2Cs[i_C2C].node1 = -1;
                            }
                        }

                        // add own external C2Cs to global list
                        {
                            index_in_global_list = 0;

                            for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                                node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                                node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                                if(node0 != node1){

                                    global_external_C2Cs[index_in_global_list].c0 = rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                                    global_external_C2Cs[index_in_global_list].node0 = node0;
                                    global_external_C2Cs[index_in_global_list].c1 = rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                                    global_external_C2Cs[index_in_global_list].node1 = node1;

                                    index_in_global_list++;
                                }
                            }
                        }

                        // add other node's external C2Cs to global list
                        compute_node_loop_not_zero(i_node){

                            list_of_int = (int*)malloc(4 * number_of_external_C2Cs_per_node[i_node] * sizeof(int));

                            PRF_CRECV_INT(i_node, list_of_int, 4 * number_of_external_C2Cs_per_node[i_node], i_node);

                            for(i_C2C = 0; i_C2C < number_of_external_C2Cs_per_node[i_node]; i_C2C++){

                                global_external_C2Cs[index_in_global_list].c0 =     list_of_int[(4* i_C2C + 0)];
                                global_external_C2Cs[index_in_global_list].node0 =  list_of_int[(4* i_C2C + 1)];
                                global_external_C2Cs[index_in_global_list].c1 =     list_of_int[(4* i_C2C + 2)];
                                global_external_C2Cs[index_in_global_list].node1 =  list_of_int[(4* i_C2C + 3)];

                                index_in_global_list++;
                            }

                            free(list_of_int);
                        }
                    }

                    if(myid > 0){

                        list_of_int = (int*)malloc(4 * number_of_external_C2Cs * sizeof(int));

                        index_in_list = 0;

                        for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                            node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                            node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                            if(node0 != node1){

                                list_of_int[(4 * index_in_list + 0)] = rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                                list_of_int[(4 * index_in_list + 1)] = node0;
                                list_of_int[(4 * index_in_list + 2)] = rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                                list_of_int[(4 * index_in_list + 3)] = node1;

                                index_in_list++;
                            }
                        }

                        PRF_CSEND_INT(node_zero, list_of_int, 4 * number_of_external_C2Cs, myid);

                        free(list_of_int);
                    }

                }

                // Node-0 reverts global list of external C2Cs, sends new numbers of external C2Cs to nodes
                {
                    if(myid == 0){

                        // revert global list
                        for(i_C2C = 0; i_C2C < total_number_of_external_C2Cs; i_C2C++){

                            i_tmp = global_external_C2Cs[i_C2C].c0;

                            global_external_C2Cs[i_C2C].c0 = global_external_C2Cs[i_C2C].c1;

                            global_external_C2Cs[i_C2C].c1 = i_tmp;

                            i_tmp = global_external_C2Cs[i_C2C].node0;

                            global_external_C2Cs[i_C2C].node0 = global_external_C2Cs[i_C2C].node1;

                            global_external_C2Cs[i_C2C].node1 = i_tmp;
                        }

                        // get new number_of_external_C2Cs_per_node
                        {
                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                number_of_external_C2Cs_per_node[i_node] = 0;
                            }

                            for(i_C2C = 0; i_C2C < total_number_of_external_C2Cs; i_C2C++){

                                node1 = global_external_C2Cs[i_C2C].node1;

                                number_of_external_C2Cs_per_node[node1] ++;
                            }

                            number_of_external_C2Cs = number_of_external_C2Cs_per_node[0];
                        }

                        compute_node_loop_not_zero(i_node){

                            PRF_CSEND_INT(i_node, &number_of_external_C2Cs_per_node[i_node], 1, node_zero);
                        }
                    }

                    if(myid > 0){

                        PRF_CRECV_INT(node_zero, &number_of_external_C2Cs, 1, node_zero);
                    }

                    if(_local_debug_flag){

                        Message("\nrCFD_write_C2Cs (%d): number_of_external_C2Cs %d", myid, number_of_external_C2Cs);
                    }
                }

                // all nodes create list of reverted external C2Cs
                {
                    reverted_external_C2Cs = (C2C_shift_type*)malloc(number_of_external_C2Cs * sizeof(C2C_shift_type));

                    if(myid == 0){

                        index_in_list = 0;

                        for(i_C2C = 0; i_C2C < total_number_of_external_C2Cs; i_C2C++){

                            node1 = global_external_C2Cs[i_C2C].node1;

                            if(node1 == 0){

                                reverted_external_C2Cs[index_in_list].c0 =      global_external_C2Cs[i_C2C].c0;
                                reverted_external_C2Cs[index_in_list].node0 =   global_external_C2Cs[i_C2C].node0;
                                reverted_external_C2Cs[index_in_list].c1 =      global_external_C2Cs[i_C2C].c1;
                                reverted_external_C2Cs[index_in_list].node1 =   global_external_C2Cs[i_C2C].node1;

                                index_in_list ++;
                            }
                        }

                        // send reverted lists to nodes
                        compute_node_loop_not_zero(i_node){

                            list_of_int = (int*)malloc(4 * number_of_external_C2Cs_per_node[i_node] * sizeof(int));

                            index_in_list = 0;

                            for(i_C2C = 0; i_C2C < total_number_of_external_C2Cs; i_C2C++){

                                node1 = global_external_C2Cs[i_C2C].node1;

                                if(node1 == i_node){

                                    list_of_int[(4 * index_in_list + 0)] =  global_external_C2Cs[i_C2C].c0;
                                    list_of_int[(4 * index_in_list + 1)] =  global_external_C2Cs[i_C2C].node0;
                                    list_of_int[(4 * index_in_list + 2)] =  global_external_C2Cs[i_C2C].c1;
                                    list_of_int[(4 * index_in_list + 3)] =  global_external_C2Cs[i_C2C].node1;

                                    index_in_list++;
                                }
                            }

                            PRF_CSEND_INT(i_node, list_of_int, 4 * number_of_external_C2Cs_per_node[i_node], node_zero);

                            free(list_of_int);
                        }
                    }

                    if(myid > 0){

                        list_of_int = (int*)malloc(4 * number_of_external_C2Cs * sizeof(int));

                        PRF_CRECV_INT(node_zero, list_of_int, 4 * number_of_external_C2Cs, node_zero);

                        index_in_list = 0;

                        for(i_C2C = 0; i_C2C < number_of_external_C2Cs; i_C2C++){

                            reverted_external_C2Cs[index_in_list].c0 =      list_of_int[(4* i_C2C + 0)];
                            reverted_external_C2Cs[index_in_list].node0 =   list_of_int[(4* i_C2C + 1)];
                            reverted_external_C2Cs[index_in_list].c1 =      list_of_int[(4* i_C2C + 2)];
                            reverted_external_C2Cs[index_in_list].node1 =   list_of_int[(4* i_C2C + 3)];

                            index_in_list++;
                        }

                        free(list_of_int);
                    }

                }

                // all nodes write reverted (!) cross-cell internal C2Cs and reverted cross-proc C2Cs
                {
                    //fprintf(f_out, "%d\n", (number_of_internal_cross_cell_C2Cs + number_of_external_C2Cs));
                    rcfd->Tracer->monitor_counter[i_phase] =

                        number_of_internal_stuck_C2Cs + number_of_internal_cross_cell_C2Cs + number_of_external_C2Cs;

                    i_tracer_rev = 0;

                    for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                        c0 =    rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                        node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                        c1 =    rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                        node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                        if(node0 == node1){

                            // revert !!
                            //fprintf(f_out, "%d %d %d %d %e\n", c1, node1, c0, node0, w0);
                            rcfd->Tracer->shifts[i_phase][i_tracer_rev].c0 = c1;
                            rcfd->Tracer->shifts[i_phase][i_tracer_rev].node0 = node1;
                            rcfd->Tracer->shifts[i_phase][i_tracer_rev].w0 = 1.0;
                            rcfd->Tracer->shifts[i_phase][i_tracer_rev].c1 = c0;
                            rcfd->Tracer->shifts[i_phase][i_tracer_rev].node1 = node0;

                            i_tracer_rev++;
                        }
                    }

                    for(i_C2C = 0; i_C2C < number_of_external_C2Cs; i_C2C++){

                        rcfd->Tracer->shifts[i_phase][i_tracer_rev].c0 =    reverted_external_C2Cs[i_C2C].c0;
                        rcfd->Tracer->shifts[i_phase][i_tracer_rev].node0 = reverted_external_C2Cs[i_C2C].node0;
                        rcfd->Tracer->shifts[i_phase][i_tracer_rev].w0 =    1.0;
                        rcfd->Tracer->shifts[i_phase][i_tracer_rev].c1 =    reverted_external_C2Cs[i_C2C].c1;
                        rcfd->Tracer->shifts[i_phase][i_tracer_rev].node1 = reverted_external_C2Cs[i_C2C].node1;

                        i_tracer_rev ++;

                        // already reverted !!
                        //fprintf(f_out, "%d %d %d %d %e\n", c0, node0, c1, node1, w0);
                    }
                }

                // free local vars
                {
                    free(number_of_external_C2Cs_per_node);

                    free(global_external_C2Cs);

                    free(reverted_external_C2Cs);
                }

            }

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... reverted C2Cs frame %d for phase %d ...\n", rcfd->Tracer->frame_counter, i_phase);
        }

    }
    else{

       Message0("\n... no Tracers reverted ...");
    }

#undef _local_debug_flag

#endif
}

//TODO
/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_remove_lock_cells_from_C2Cs)
/*************************************************************************************/
{
#if 0

        int     i_shift, i_cell, i_fluent_cell, i_thread, i_face, i_fluent_face, i_node, i_node2;

        int     total_number_of_stored_C2Cs, number_of_unhit_cells, number_of_fill_loops, number_of_lock_cells;

        int     c0, c1, c, node0, node1;

        double  w0, average_density, local_flux, local_shift_volume = 0.0;

        double  *_C_vof_tmp = NULL, **CFD_p2p_fluxes = NULL, **rCFD_p2p_fluxes = NULL;

        FILE    *f_out = NULL;

        char    file_name[80];

        Domain  *d = Get_Domain(1);

        Thread  *t = NULL, *t_phase = NULL, *ct0 = NULL, *ct1 = NULL, *ct0_phase = NULL, *ct1_phase = NULL, *ft = NULL, *ft_phase = NULL;

#endif

#if 0  // old code (conservative_cross_partition_shifts_on, avoid_information_lock_cells_on)

                // initializations (_C(i_layer).hit_by_other_cell, _C(i_layer).weight_after_shift, number_of_lock_cells)
                {
                    // initialize _C(i_layer).hit_by_other_cell = 1 (all cells)
                    thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop(i_fluent_cell,t){

                        i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                        i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                        _C(i_layer).hit_by_other_cell[i_cell] = 1;

                    }end_c_loop(i_fluent_cell,t)}};

                    // _C(i_layer).weight_after_shift (per phase, used for identifying unhit cells)
                    for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

                        _C(i_layer).weight_after_shift[i_cell] = 0.0;
                    }

                    number_of_lock_cells = 0;
                }

                // make part2part fluxes mass conservative
                if(rcfd->Tracer_Dict->conservative_cross_partition_shifts_on){

                    // CFD fluxes
                    {
                        // allocate & initialize CFD_p2p_fluxes
                        {
#if 0
                            CFD_p2p_fluxes = malloc_r_2d((node_last + 1), (node_last + 1));
#else
                            int i, n = 0;
                            double *data = (double*)malloc(sizeof(double) * compute_node_count * compute_node_count);
                            CFD_p2p_fluxes = (double**)malloc(sizeof(double*) * compute_node_count);

                            for(i = 0; i < compute_node_count; ++i){
                                CFD_p2p_fluxes[i] = &data[n];
                                n += compute_node_count;
                            }
#endif

                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    CFD_p2p_fluxes[i_node][i_node2] = 0.0;
                                }
                            }
                        }

                        // loop faces and accumulate fluxes
                        {
                            thread_loop_f(ft,d){if(THREAD_TYPE(ft)==THREAD_F_INTERIOR){begin_f_loop(i_fluent_face, ft){

                                // neighboring cells
                                {
                                    c0 = (int)F_C0(i_fluent_face, ft);

                                    c1 = (int)F_C1(i_fluent_face, ft);

                                    ct0 = F_C0_THREAD(i_fluent_face, ft);

                                    ct1 = F_C1_THREAD(i_fluent_face, ft);

                                    if(rcfd->Solver_Dict->number_of_phases > 1){

                                        ct0_phase = THREAD_SUB_THREAD(ct0, i_phase);

                                        ct1_phase = THREAD_SUB_THREAD(ct1, i_phase);

                                        ft_phase = THREAD_SUB_THREAD(ft, i_phase);
                                    }
                                    else{

                                        ct0_phase = ct0;

                                        ct1_phase = ct1;

                                        ft_phase = ft;
                                    }
                                }

                                if((c0 >= 0)&&(c1 >= 0)){

                                    if( ((C_PART(c0, ct0) == myid) && (C_PART(c1, ct1) != myid)) ||

                                        ((C_PART(c0, ct0) != myid) && (C_PART(c1, ct1) == myid))){

                                        average_density = (C_R(c0, ct0_phase) + C_R(c1, ct1_phase)) / 2.0;

                                        local_flux = F_FLUX(i_fluent_face, ft_phase) / average_density;         // (m3/s)

                                        local_shift_volume = local_flux * CURRENT_TIMESTEP;                     // (m3)
                                    }

                                    if((C_PART(c0, ct0) == myid) && (C_PART(c1, ct1) != myid)){

                                        if(myid < C_PART(c1, ct1)){

                                            if(local_shift_volume > 0.0){

                                                CFD_p2p_fluxes[myid][C_PART(c1, ct1)] += local_shift_volume;    // from myid to node_of_c1
                                            }
                                            else if(local_shift_volume < 0.0){

                                                CFD_p2p_fluxes[C_PART(c1, ct1)][myid] -= local_shift_volume;    // from node_of_c1 to myid
                                            }
                                        }
                                    }

                                    else if((C_PART(c0, ct0) != myid) && (C_PART(c1, ct1) == myid)){

                                        if(myid < C_PART(c0, ct0)){

                                            if(local_shift_volume > 0.0){

                                                CFD_p2p_fluxes[myid][C_PART(c0, ct0)] += local_shift_volume;    // from myid to node_of_c0
                                            }
                                            else if(local_shift_volume < 0.0){

                                                CFD_p2p_fluxes[C_PART(c0, ct0)][myid] -= local_shift_volume;    // from node_of_c0 to myid
                                            }
                                        }
                                    }

                                }

                            }end_f_loop(i_fluent_face, ft)}}
                        }

                        // global sum of fluxes
                        {
                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    CFD_p2p_fluxes[i_node][i_node2] = PRF_GRSUM1(CFD_p2p_fluxes[i_node][i_node2]);
                                }
                            }
                        }

                        // debug CFD fluxes
                        if(local_debug){

                            Message0("\n\n CFD-fluxes: i_phase = %d\n", i_phase);

                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    Message0("%1.1e ", CFD_p2p_fluxes[i_node][i_node2]);
                                }
                                Message0("\n");
                            }

                            Message0("\n\n");
                        }

                    }

                    // rCFD fluxes
                    {
                        // allocate & initialize rCFD_p2p_fluxes
                        {
#if 0
                            rCFD_p2p_fluxes = malloc_r_2d((node_last + 1), (node_last + 1));
#else
                            int i, n = 0;
                            double *data = (double*)malloc(sizeof(double) * compute_node_count * compute_node_count);
                            rCFD_p2p_fluxes = (double**)malloc(sizeof(double*) * compute_node_count);

                            for(i = 0; i < compute_node_count; ++i){
                                rCFD_p2p_fluxes[i] = &data[n];
                                n += compute_node_count;
                            }
#endif

                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    rCFD_p2p_fluxes[i_node][i_node2] = 0.0;
                                }
                            }
                        }

                        // loop tracers and accumulate fluxes
                        {
                            for(i_shift = 0; i_shift < rcfd->Tracer->monitor_counter[i_phase]; i_shift++){

                                node0 =     rcfd->Tracer->shifts[i_phase][i_shift].node0;
                                node1 =     rcfd->Tracer->shifts[i_phase][i_shift].node1;
                                w0 =        rcfd->Tracer->shifts[i_phase][i_shift].w0;

                                if(node0 != node1){

                                    rCFD_p2p_fluxes[node0][node1] += w0;    // (m3)
                                }
                            }
                        }

                        // global sum of fluxes
                        {
                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    rCFD_p2p_fluxes[i_node][i_node2] = PRF_GRSUM1(rCFD_p2p_fluxes[i_node][i_node2]);
                                }
                            }
                        }

                        // debug rCFD fluxes
                        if(local_debug){

                            Message0("\n\n rCFD-fluxes: i_phase = %d\n\n", i_phase);

                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    Message0("%1.1e ", rCFD_p2p_fluxes[i_node][i_node2]);
                                }
                                Message0("\n");
                            }

                            Message0("\n\n");
                        }

                    }

                    // check, if C2C shifts can represent all CFD fluxes
                    if(myid == 0){

                        for(i_node = 0; i_node < (node_last + 1); i_node++){

                            for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                if((CFD_p2p_fluxes[i_node][i_node2] > 0.0) && (rCFD_p2p_fluxes[i_node][i_node2] == 0.0)){

                                    Message0("\nWARNING rCFD_write_C2Cs: no rCFD representation of fluxes from node %d to node %d",

                                        i_node, i_node2);
                                }
                            }
                        }
                    }

                    // adapt C2C shifts and re-calculate adapted rCFD fluxes
                    {
                        // loop tracers and adapt w0
                        for(i_shift = 0; i_shift < rcfd->Tracer->monitor_counter[i_phase]; i_shift++){

                            node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                            node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                            if(node0 != node1){

                                if(rCFD_p2p_fluxes[node0][node1] > 0.0){

                                    rcfd->Tracer->shifts[i_phase][i_shift].w0 *= CFD_p2p_fluxes[node0][node1] / rCFD_p2p_fluxes[node0][node1];
                                }
                            }
                        }

                        // initialize rCFD_p2p_fluxes (again)
                        {
                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    rCFD_p2p_fluxes[i_node][i_node2] = 0.0;
                                }
                            }
                        }

                        // loop tracers and accumulate adapted fluxes
                        {
                            for(i_shift = 0; i_shift < rcfd->Tracer->monitor_counter[i_phase]; i_shift++){

                                node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                                node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;
                                w0 =    rcfd->Tracer->shifts[i_phase][i_shift].w0;

                                if(node0 != node1){

                                    rCFD_p2p_fluxes[node0][node1] += w0;    // (m3)
                                }
                            }
                        }

                        // global sum of fluxes
                        {
                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    rCFD_p2p_fluxes[i_node][i_node2] = PRF_GRSUM1(rCFD_p2p_fluxes[i_node][i_node2]);
                                }
                            }
                        }

                        // debug adapted rCFD fluxes
                        if(local_debug){

                            Message0("\n\n rCFD-fluxes (adapted): i_phase = %d\n\n", i_phase);

                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                                    Message0("%1.1e ", rCFD_p2p_fluxes[i_node][i_node2]);
                                }
                                Message0("\n");
                            }

                            Message0("\n\n");
                        }

                    }

                    // free fluxes
                    {
#if 0
                        free_r_2d( CFD_p2p_fluxes);

                        free_r_2d( rCFD_p2p_fluxes);
#else
                        if (CFD_p2p_fluxes){

                            free(CFD_p2p_fluxes[0]);
                            free(CFD_p2p_fluxes);
                        }

                        if (rCFD_p2p_fluxes){

                            free(rCFD_p2p_fluxes[0]);
                            free(rCFD_p2p_fluxes);
                        }
#endif
                    }

                }

                // avoid cells which point to themselves but do not receive information from other cells)
                if(rcfd->Tracer_Dict->avoid_information_lock_cells_on){

                    number_of_lock_cells = 0;

                    // initialize _C(i_layer).hit_by_other_cell = 0 (all cells)
                    for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

                        _C(i_layer).hit_by_other_cell[i_cell] = 0;
                    }

                    // loop tracers and event. set _C(i_layer).hit_by_other_cell = 1
                    for(i_shift = 0; i_shift < rcfd->Tracer->monitor_counter[i_phase]; i_shift++){

                        c0 =    rcfd->Tracer->shifts[i_phase][i_shift].c0;
                        node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                        c1 =    rcfd->Tracer->shifts[i_phase][i_shift].c1;
                        node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                        if((c0 != c1) || (node0 != node1)){

                            _C(i_layer).hit_by_other_cell[c1] += 1;
                        }
                    }

                    // loop tracers and count lock cells
                    {
                        number_of_lock_cells = 0;

                        for(i_shift = 0; i_shift < rcfd->Tracer->monitor_counter[i_phase]; i_shift++){

                            c1 = rcfd->Tracer->shifts[i_phase][i_shift].c1;

                            if(_C(i_layer).hit_by_other_cell[c1] == 0){

                                number_of_lock_cells++;
                            }
                        }
                    }
                }

#endif


#if 0   // old code

        /* check for unhit cells, message & transcript (old code) */
        if(rcfd->Solver_Dict->calibration_on == 0){

            /* check for large regions of unhit cells, which cannot be repaired by fill_holes */
            {

                /* C3: adapted version of fill holes */
                {
                    number_of_unhit_cells = 1;

                    number_of_fill_loops = 0;

                    for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                        _C(i_layer).weight_after_swap[i_cell] = 0.0;
                    }

                    // transfer fluent vars to temporal rCFD field
                    if(rcfd->Solver_Dict->number_of_phases > 1){

                        _C_vof_tmp = (double*)malloc(_CELL_DICT(i_layer).number_of_cells * sizeof(double));

                        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){

                            t_phase = THREAD_SUB_THREAD(t, i_phase);

                            i_thread =  Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                            begin_c_loop_all(i_fluent_cell,t){

                                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                                _C_vof_tmp[i_cell] = C_VOF(i_fluent_cell, t_phase);

                            }end_c_loop_all(i_fluent_cell,t)

                        }}
                    }

                    while((number_of_unhit_cells > 0) && (number_of_fill_loops < rcfd->Solver_Dict->max_fill_loops)){

                        number_of_fill_loops++;

                        /* fill holes by face swaps */
                        for(i_face = 0; i_face < _FACE_DICT(i_layer).number_of_faces; i_face++){

                            c0 = _F(i_layer).c0[i_face];
                            c1 = _F(i_layer).c1[i_face];

                            if((_C(i_layer).weight_after_shift[c0] > 0.)&&(_C(i_layer).weight_after_shift[c1] == 0.0)){

                                c = c0; c0 = c1; c1 = c;
                            }

                            if((_C(i_layer).weight_after_shift[c1] > 0.)&&(_C(i_layer).weight_after_shift[c0] == 0.0)){

                                 _C(i_layer).weight_after_swap[c0] += _C(i_layer).weight_after_shift[c1];
                            }
                        }

                        number_of_unhit_cells = 0;

                        //loop_int_cells
                        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_int_cells; i_cell++){

                            if(_C(i_layer).weight_after_swap[i_cell] > 0.0){

                                _C(i_layer).weight_after_shift[i_cell] = _C(i_layer).weight_after_swap[i_cell];

                                _C(i_layer).weight_after_swap[i_cell] = 0.0;
                            }

                            if(rcfd->Solver_Dict->number_of_phases == 1){

                                if(_C(i_layer).weight_after_shift[i_cell] == 0.0){

                                    number_of_unhit_cells++;
                                }
                            }
                            else{

                                if((_C(i_layer).weight_after_shift[i_cell] == 0.0) && (_C_vof_tmp[i_cell] > rcfd->Solver_Dict->vof_cutoff_limit)){

                                    number_of_unhit_cells++;
                                }

                            }
                        }

                    }

                    number_of_unhit_cells = PRF_GISUM1(number_of_unhit_cells);

                    // free temporal rCFD field
                    if(rcfd->Solver_Dict->number_of_phases > 1){

                        free(_C_vof_tmp);
                    }

                }
            }

            total_number_of_stored_C2Cs = PRF_GISUM1(total_number_of_stored_C2Cs);

            if(i_phase == 0){

                rcfd_report0(rcfd, RC_WRITE_C2C, RP_UNKNOWN, "\n...rCFD_write_C2Cs");
            }

            rcfd_report0(rcfd, RC_WRITE_C2C, RP_INFO, "wrote C2C frame # %d for phase %d with %d shifts",
                         rcfd->Tracer->frame_counter, i_phase, total_number_of_stored_C2Cs);

            if(number_of_unhit_cells > 0){

                rcfd_report0(rcfd, RC_WRITE_C2C, RP_WARNING, "%d unhit cells after filling the holes",
                                number_of_unhit_cells);

                rcfd_report0(rcfd, RC_WRITE_C2C, RP_WARNING, "consider increasing Solver_Dict.max_fill_loops (current value = %d)",
                                rcfd->Solver_Dict->max_fill_loops);
            }
        }
#endif

}

//TODO
/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_conserve_inter_node_fluxes_for_C2Cs)
/*************************************************************************************/
{
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_calibrate_C2Cs)
/*************************************************************************************/
{
#if RP_NODE

    /* known limitations:

        ->  single phase
        ->  single layer
    */
    
#if 1   // local vars

    int     i_dim, i_cell, i_layer, i_phase, i_tracer;

    int     i_per_node_shift, i_shift, i_shift_new, i_shift_from_my_node, i_shift_to_my_node, i_node;

    int     node0, node1, c0, c1;

    int     success_set_vof, number_of_shifts_wo_calibration, number_of_per_node_shifts, shift_to_my_node_count, shifts_from_my_node_count;

    int     index_in_global_list, global_inter_node_shift_count, number_of_new_shifts;

    int     *list_of_int = NULL, *node_to_global_shift_count = NULL, *global_to_node_shift_count = NULL;

    double  total_error, total_volume, w0, data0;

    double  *per_node_shift_cal_coord = NULL, *shift_to_my_node_cal_coords = NULL, *global_inter_node_shift_cal_coords = NULL;

    double  *shifts_from_my_node_cal_coords = NULL, *list_of_double = NULL, *list_of_w0 = NULL;

    double  **test_displ = NULL;
    
    rCFD_type       *rcfd = (rCFD_type*)myrcfd;

    C2C_shift_type  *per_node_shift = NULL, *shift_to_my_node = NULL, *global_inter_node_shift = NULL, *shifts_from_my_node = NULL;

#if _debug_calibration
    
    int     i_fluent_cell, i_thread;
    
    Domain  *d = Get_Domain(1);

    Thread  *t;
#endif  

#endif

    // sanity check
    {
        if(rcfd->Solver_Dict->calibration_on == 0){
            
            rcfd_report0(rcfd, RC_WRITE_C2C, RP_WARNING, "rCFD_calibrate_C2Cs [%d]: Solver_Dict->calibration_on not set");

            return;
        }
    }
    
    if((rcfd->Solver->cal_reset_counter > 1) && ((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0)){

        // init i_layer, _C.vof,
        {
            i_layer = rcfd->Solver->current_layer;
            
            if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Solver_Dict->single_phase_vof == 1)){
                
                success_set_vof = fluent_set_vof(rcfd, i_layer);
                
                if(!success_set_vof){
                    
                    rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_ERROR, "rCFD_calibrate_C2Cs: could not set _C(%d).vof)", i_layer);
                    
                    return;
                }
            }
        }
        
        // generate calibration C2C shifts for all phases
        {
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){
                
                // propagate information to get first displacement pattern (only seriell)
                {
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
                        for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                            node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                            node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                            if(node0 == node1){
                                
                                w0 = rcfd->Tracer->shifts[i_phase][i_tracer].w0;

                                if(fabs(w0) > 0.0){

                                    c0 = rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                                    c1 = rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                                
                                    for(i_dim = 0; i_dim < 3; i_dim++){

                                        data0 = (_C(i_layer).x[c0][i_dim] - _C(i_layer).x_min_global[i_dim]) / (_C(i_layer).x_max_global[i_dim] -_C(i_layer).x_min_global[i_dim]);

                                        test_displ[c1][i_dim] =

                                            (w0 * data0 + _C(i_layer).weight_after_shift[c1] * test_displ[c1][i_dim])/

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

                                        total_error += fabs(_C(i_layer).volume[i_cell] * (_C(i_layer).cal_displ[i_phase][i_cell][i_dim] - test_displ[i_cell][i_dim]));
                                    }
                                }
                            }
                        }

                        total_volume = PRF_GRSUM1(total_volume);
                        total_error =  PRF_GRSUM1(total_error);

                        if(total_volume > 0.0) total_error /= total_volume;
                    }

#if _debug_calibration
                    // in case of debug_calibration, write to UDMI
                    {
                        
                        thread_loop_c(t,d){ begin_c_loop(i_fluent_cell, t){

                            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                            for(i_dim = 0; i_dim < 3; i_dim ++){
                                
                                if(_C(i_layer).weight_after_shift[i_cell] > 0.0){

                                    C_UDMI(i_fluent_cell, t, (u_c2c0_x + i_dim)) = test_displ[i_cell][i_dim];
                                    
                                    C_UDMI(i_fluent_cell, t, (u_c2c0_dx + i_dim)) = _C(i_layer).x[i_cell][i_dim];
                                    
                                    C_UDMI(i_fluent_cell, t, (u_c2c0_dx + i_dim)) -= test_displ[i_cell][i_dim] * 
                                    
                                        (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim]) + _C(i_layer).x_min_global[i_dim];
                                }
                                else{
                                    
                                    C_UDMI(i_fluent_cell, t, (u_c2c0_x + i_dim)) = 0.0;
                                    
                                    C_UDMI(i_fluent_cell, t, (u_c2c0_dx + i_dim)) = 0.0;
                                }
                            }

                        }end_c_loop(i_fluent_cell, t)}  
                    }
#endif              

                    // free local vars
                    {
                        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){
                            
                            free(test_displ[i_cell]);
                        }
                        
                        free(test_displ);
                    }

                    rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "rCFD_calibrate_C2Cs (layer %d phase %d): before calibration error (seriell approx.): %e (m/m3)", i_layer, i_phase, total_error);
                }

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

                        // x 4 because of new calibration shifts
                        per_node_shift = (C2C_shift_type*)malloc(4 * number_of_per_node_shifts * sizeof(C2C_shift_type));

                        // x 3 because of 3-dim coords
                        per_node_shift_cal_coord = (double*)malloc(3 * number_of_per_node_shifts * sizeof(double));

                    }

                    // consider per_node tracers (seriell)
                    {
                        // fill per_node_shifts(_cal_coords)
                        {

                            i_per_node_shift = 0;

                            for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                                node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                                node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                                if(node0 == node1){

                                    per_node_shift[i_per_node_shift].c0 =    rcfd->Tracer->shifts[i_phase][i_shift].c0;
                                    per_node_shift[i_per_node_shift].w0 =    rcfd->Tracer->shifts[i_phase][i_shift].w0;
                                    per_node_shift[i_per_node_shift].node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                                    per_node_shift[i_per_node_shift].c1 =    rcfd->Tracer->shifts[i_phase][i_shift].c1;
                                    per_node_shift[i_per_node_shift].node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                                    c1 = per_node_shift[i_per_node_shift].c1;

                                    for(i_dim = 0; i_dim < 3; i_dim++){

                                        per_node_shift_cal_coord[(3 * i_per_node_shift + i_dim)] = _C(i_layer).cal_displ[i_phase][c1][i_dim] *

                                            (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim]) + _C(i_layer).x_min_global[i_dim];    // real-world coord.
                                    }

                                    i_per_node_shift++;
                                }
                            }
                        }

                        // add new tracers by calibration
                        {
                            number_of_new_shifts = rcfd_calibrate_shifts(rcfd, i_layer, i_phase,

                                per_node_shift, per_node_shift_cal_coord, number_of_per_node_shifts);

                            number_of_per_node_shifts += number_of_new_shifts;
                        }

                    }

                    // consider inter_node shifts
                    if(rcfd->Calibration_Dict->calibration_parallel_on){

                        // allocate and collect shift_to_my_node, shift_to_my_node_cal_coords
                        {

                            // get number of per-node shift_to_my_node
                            {
                                i_shift_to_my_node = 0;

                                for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                                    node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                                    node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                                    if(node0 != node1){

                                        i_shift_to_my_node++;
                                    }
                                }

                                shift_to_my_node_count = i_shift_to_my_node;
                            }

                            // allocate lists of shift_to_my_node and shift_to_my_node_cal_coords
                            {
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

                                        shift_to_my_node[i_shift_to_my_node].c0 =    rcfd->Tracer->shifts[i_phase][i_shift].c0;
                                        shift_to_my_node[i_shift_to_my_node].node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                                        shift_to_my_node[i_shift_to_my_node].w0 =    rcfd->Tracer->shifts[i_phase][i_shift].w0;
                                        shift_to_my_node[i_shift_to_my_node].c1 =    rcfd->Tracer->shifts[i_phase][i_shift].c1;
                                        shift_to_my_node[i_shift_to_my_node].node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                                        c1 = shift_to_my_node[i_shift_to_my_node].c1;

                                        for(i_dim = 0; i_dim < 3; i_dim++){

                                            shift_to_my_node_cal_coords[(3 * i_shift_to_my_node + i_dim)] = _C(i_layer).cal_displ[i_phase][c1][i_dim] *

                                                (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim]) + _C(i_layer).x_min_global[i_dim];    // real-world coord.
                                        }

                                        i_shift_to_my_node++;
                                    }
                                }
                            }

                        }

                        // nodes send shift_to_my_node to node-0
                        if(myid > 0){

                            PRF_CSEND_INT(node_zero, &shift_to_my_node_count, 1, myid);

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

                        // node-0 receives shifts and collects them into global list
                        if(myid == 0){

                            // get node_to_global_shift_count
                            {
                                global_inter_node_shift_count = shift_to_my_node_count; // node-0

                                node_to_global_shift_count = (int*)malloc((node_last + 1) * sizeof(int));

                                node_to_global_shift_count[0] = shift_to_my_node_count;

                                for(i_node = 1; i_node < (node_last + 1); i_node++){

                                    PRF_CRECV_INT(i_node, &node_to_global_shift_count[i_node], 1, i_node);

                                    global_inter_node_shift_count += node_to_global_shift_count[i_node];
                                }
                            }

                            // allocate global lists
                            {
                                // assume calibration adds three new c2c shifts per existing shift (hence 4 x)

                                global_inter_node_shift = (C2C_shift_type*)malloc((4 * global_inter_node_shift_count) * sizeof(C2C_shift_type));

                                global_inter_node_shift_cal_coords = (double*)malloc((3 * global_inter_node_shift_count) * sizeof(double));
                            }

                            // fill node-0 shifts into global list
                            {
                                for(i_shift = 0; i_shift < node_to_global_shift_count[0]; i_shift++){

                                    global_inter_node_shift[i_shift].c0 =    shift_to_my_node[i_shift].c0;
                                    global_inter_node_shift[i_shift].node0 = shift_to_my_node[i_shift].node0;
                                    global_inter_node_shift[i_shift].w0 =    shift_to_my_node[i_shift].w0;
                                    global_inter_node_shift[i_shift].c1 =    shift_to_my_node[i_shift].c1;
                                    global_inter_node_shift[i_shift].node1 = shift_to_my_node[i_shift].node1;

                                    for(i_dim = 0; i_dim < 3; i_dim++){

                                        global_inter_node_shift_cal_coords[(3 * i_shift + i_dim)] = shift_to_my_node_cal_coords[(3 * i_shift + i_dim)];
                                    }
                                }

                                index_in_global_list = node_to_global_shift_count[0];
                            }

                            // loop nodes, receive shifts and fill global list
                            {

                                for(i_node = 1; i_node < (node_last + 1); i_node++){

                                    list_of_int = (int*)malloc(4 * node_to_global_shift_count[i_node] * sizeof(int));

                                    PRF_CRECV_INT(i_node, list_of_int, 4 * node_to_global_shift_count[i_node], i_node);

                                    list_of_double = (double*)malloc(3 * node_to_global_shift_count[i_node] * sizeof(double));

                                    PRF_CRECV_REAL(i_node, list_of_double, 3 * node_to_global_shift_count[i_node], i_node);

                                    list_of_w0 = (double*)malloc(node_to_global_shift_count[i_node] * sizeof(double));

                                    PRF_CRECV_REAL(i_node, list_of_w0, node_to_global_shift_count[i_node], i_node);

                                    for(i_shift = 0; i_shift < node_to_global_shift_count[i_node]; i_shift++){

                                        global_inter_node_shift[(index_in_global_list + i_shift)].c0 =     list_of_int[(4* i_shift + 0)];
                                        global_inter_node_shift[(index_in_global_list + i_shift)].node0 =  list_of_int[(4* i_shift + 1)];
                                        global_inter_node_shift[(index_in_global_list + i_shift)].c1 =     list_of_int[(4* i_shift + 2)];
                                        global_inter_node_shift[(index_in_global_list + i_shift)].node1 =  list_of_int[(4* i_shift + 3)];

                                        for(i_dim = 0; i_dim < 3; i_dim++){

                                            global_inter_node_shift_cal_coords[(3 * (index_in_global_list + i_shift) + i_dim)] = list_of_double[(3 * i_shift + i_dim)];
                                        }

                                        global_inter_node_shift[(index_in_global_list + i_shift)].w0 =     list_of_w0[i_shift];

                                    }

                                    free(list_of_int);

                                    free(list_of_double);

                                    free(list_of_w0);

                                    index_in_global_list += node_to_global_shift_count[i_node];
                                }
                            }

                        }

                        // node-0 sends calibration requests to sending nodes
                        if(myid == 0){

                            // get global_to_node_shift_count list and allocate node-0 lists of shifts_from_my_node and shifts_from_my_node_cal_coords
                            {
                                global_to_node_shift_count = (int*)malloc((node_last + 1) * sizeof(int));

                                for(i_node = 0; i_node < (node_last + 1); i_node++){

                                    global_to_node_shift_count[i_node] = 0;
                                }

                                for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                                    node0 = global_inter_node_shift[i_shift].node0;

                                    if((node0 < 0)||(node0 > node_last))

                                        rcfd_report0(rcfd, RC_WRITE_C2C, RP_ERROR, "rCFD_calibrate_C2Cs [%d]: inter node shifts: node0 %d out of range", myid, node0);

                                    else{

                                        for(i_node = 0; i_node < (node_last + 1); i_node++){

                                            if(i_node == node0) global_to_node_shift_count[i_node]++;
                                        }

                                    }
                                }

                                shifts_from_my_node_count = global_to_node_shift_count[0];

                                shifts_from_my_node = (C2C_shift_type*)malloc((4 * shifts_from_my_node_count)* sizeof(C2C_shift_type));

                                shifts_from_my_node_cal_coords = (double*)malloc((3 * shifts_from_my_node_count) * sizeof(double));
                            }

                            // generate new node-0 shifts
                            {
                                i_shift_from_my_node = 0;

                                for(i_shift = 0; i_shift < global_inter_node_shift_count; i_shift++){

                                    if(global_inter_node_shift[i_shift].node0 == 0){

                                        shifts_from_my_node[i_shift_from_my_node].c0 =    global_inter_node_shift[i_shift].c0;
                                        shifts_from_my_node[i_shift_from_my_node].node0 = global_inter_node_shift[i_shift].node0;
                                        shifts_from_my_node[i_shift_from_my_node].w0 =    global_inter_node_shift[i_shift].w0;
                                        shifts_from_my_node[i_shift_from_my_node].c1 =    global_inter_node_shift[i_shift].c1;
                                        shifts_from_my_node[i_shift_from_my_node].node1 = global_inter_node_shift[i_shift].node1;

                                        for(i_dim = 0; i_dim < 3; i_dim++){

                                            shifts_from_my_node_cal_coords[(3 * i_shift_from_my_node + i_dim)] = global_inter_node_shift_cal_coords[(3 * i_shift + i_dim)];
                                        }

                                        i_shift_from_my_node ++;
                                    }
                                }
                            }

                            // generate new node>0 shifts and send them
                            {
                                for(i_node = 1; i_node < (node_last + 1); i_node++){

                                    PRF_CSEND_INT(i_node, &global_to_node_shift_count[i_node], 1, myid);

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

                                            i_shift_from_my_node ++;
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

                            shifts_from_my_node = (C2C_shift_type*)malloc((4 * shifts_from_my_node_count)* sizeof(C2C_shift_type));

                            shifts_from_my_node_cal_coords = (double*)malloc((3 * shifts_from_my_node_count) * sizeof(double));

                            list_of_int = (int*)malloc(4 * shifts_from_my_node_count * sizeof(int));

                            list_of_double = (double*)malloc(3 * shifts_from_my_node_count * sizeof(double));

                            list_of_w0 = (double*)malloc(shifts_from_my_node_count * sizeof(double));

                            PRF_CRECV_INT(node_zero, list_of_int, 4 * shifts_from_my_node_count, node_zero);

                            PRF_CRECV_REAL(node_zero, list_of_double, 3 * shifts_from_my_node_count, node_zero);

                            PRF_CRECV_REAL(node_zero, list_of_w0, shifts_from_my_node_count, node_zero);

                            for(i_shift = 0; i_shift < shifts_from_my_node_count; i_shift++){

                                shifts_from_my_node[i_shift].c0 =     list_of_int[(4* i_shift + 0)];
                                shifts_from_my_node[i_shift].node0 =  list_of_int[(4* i_shift + 1)];
                                shifts_from_my_node[i_shift].c1 =     list_of_int[(4* i_shift + 2)];
                                shifts_from_my_node[i_shift].node1 =  list_of_int[(4* i_shift + 3)];

                                for(i_dim = 0; i_dim < 3; i_dim++){

                                    shifts_from_my_node_cal_coords[(3 * i_shift + i_dim)] = list_of_double[(3* i_shift + i_dim)];
                                }

                                shifts_from_my_node[i_shift].w0 =     list_of_w0[i_shift];
                            }

                            free(list_of_int);

                            free(list_of_double);

                            free(list_of_w0);
                        }

                        // all nodes produce new shifts
                        {
                            number_of_new_shifts = rcfd_calibrate_shifts(rcfd, i_layer, i_phase,

                                shifts_from_my_node, shifts_from_my_node_cal_coords, shifts_from_my_node_count);

                            shifts_from_my_node_count += number_of_new_shifts;
                        }


                        // nodes send new shifts to node-0
                        if(myid > 0){

                            PRF_CSEND_INT(node_zero, &shifts_from_my_node_count, 1, myid);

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

                        // node-0 receives new shifts and collects them into new global list
                        if(myid == 0){

                            // node-0 fills global list
                            for(i_shift = 0; i_shift < shifts_from_my_node_count; i_shift++){

                                global_inter_node_shift[i_shift].c0    = shifts_from_my_node[i_shift].c0;
                                global_inter_node_shift[i_shift].node0 = shifts_from_my_node[i_shift].node0;
                                global_inter_node_shift[i_shift].w0    = shifts_from_my_node[i_shift].w0;
                                global_inter_node_shift[i_shift].c1    = shifts_from_my_node[i_shift].c1;
                                global_inter_node_shift[i_shift].node1 = shifts_from_my_node[i_shift].node1;
                            }

                            index_in_global_list = shifts_from_my_node_count;

                            node_to_global_shift_count[0] = shifts_from_my_node_count;

                            // node-0 receives shifts and fills global list
                            for(i_node = 1; i_node < (node_last + 1); i_node++){

                                PRF_CRECV_INT(i_node, &node_to_global_shift_count[i_node], 1, i_node);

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

                            for(i_node = 0; i_node < (node_last + 1); i_node++){

                                global_to_node_shift_count[i_node] = 0;
                            }

                            for(i_node = 0; i_node < (node_last + 1); i_node++){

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

                                        shift_to_my_node[i_shift_to_my_node].c0 =    global_inter_node_shift[i_shift].c0;
                                        shift_to_my_node[i_shift_to_my_node].node0 = global_inter_node_shift[i_shift].node0;
                                        shift_to_my_node[i_shift_to_my_node].w0 =    global_inter_node_shift[i_shift].w0;
                                        shift_to_my_node[i_shift_to_my_node].c1 =    global_inter_node_shift[i_shift].c1;
                                        shift_to_my_node[i_shift_to_my_node].node1 = global_inter_node_shift[i_shift].node1;

                                        i_shift_to_my_node ++;
                                    }
                                }
                            }

                            // generate new node>0 shifts and send them
                            {
                                for(i_node = 1; i_node < (node_last + 1); i_node++){

                                    PRF_CSEND_INT(i_node, &global_to_node_shift_count[i_node], 1, myid);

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

                                            i_shift_new ++;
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

                    // refill rcfd->Tracer->shifts[i_phase] with per_node_shift and shift_to_my_node
                    {

                        for(i_shift = 0; i_shift < number_of_per_node_shifts; i_shift++){

                            rcfd->Tracer->shifts[i_phase][i_shift].c0 =    per_node_shift[i_shift].c0;
                            rcfd->Tracer->shifts[i_phase][i_shift].node0 = per_node_shift[i_shift].node0;
                            rcfd->Tracer->shifts[i_phase][i_shift].w0 =    per_node_shift[i_shift].w0;
                            rcfd->Tracer->shifts[i_phase][i_shift].c1 =    per_node_shift[i_shift].c1;
                            rcfd->Tracer->shifts[i_phase][i_shift].node1 = per_node_shift[i_shift].node1;
                        }

                        if(rcfd->Calibration_Dict->calibration_parallel_on){

                            for(i_shift = 0; i_shift < shift_to_my_node_count; i_shift++){

                                rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].c0 =    shift_to_my_node[i_shift].c0;
                                rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].node0 = shift_to_my_node[i_shift].node0;
                                rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].w0 =    shift_to_my_node[i_shift].w0;
                                rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].c1 =    shift_to_my_node[i_shift].c1;
                                rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].node1 = shift_to_my_node[i_shift].node1;
                            }
                        }

                        rcfd->Tracer->monitor_counter[i_phase] = number_of_per_node_shifts + shift_to_my_node_count;
                    }

                    // free local vars
                    {
                        free(per_node_shift);

                        free(per_node_shift_cal_coord);

                        if(rcfd->Calibration_Dict->calibration_parallel_on){

                            free(shift_to_my_node);

                            free(shift_to_my_node_cal_coords);

                            free(shifts_from_my_node);

                            free(shifts_from_my_node_cal_coords);

                            if(myid == 0){

                                free(node_to_global_shift_count);

                                free(global_inter_node_shift);

                                free(global_inter_node_shift_cal_coords);

                                free(global_to_node_shift_count);
                            }
                        }
                    }
                }

                // propagate information to get post-cal displacement pattern
                {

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
                        for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                            node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                            node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                            if(node0 == node1){
                                
                                w0 = rcfd->Tracer->shifts[i_phase][i_tracer].w0;

                                if(fabs(w0) > 0.0){

                                    c0 = rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                                    c1 = rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                                
                                    for(i_dim = 0; i_dim < 3; i_dim++){

                                        data0 = (_C(i_layer).x[c0][i_dim] - _C(i_layer).x_min_global[i_dim]) / (_C(i_layer).x_max_global[i_dim] -_C(i_layer).x_min_global[i_dim]);

                                        test_displ[c1][i_dim] =

                                            (w0 * data0 + _C(i_layer).weight_after_shift[c1] * test_displ[c1][i_dim])/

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

                                        total_error += fabs(_C(i_layer).volume[i_cell] * (_C(i_layer).cal_displ[i_phase][i_cell][i_dim] - test_displ[i_cell][i_dim]));
                                    }
                                }
                            }
                        }

                        total_volume = PRF_GRSUM1(total_volume);
                        total_error =  PRF_GRSUM1(total_error);

                        if(total_volume > 0.0) total_error /= total_volume;
                    }

#if _debug_calibration
                    // in case of debug_calibration, write to UDMI
                    {
                        
                        thread_loop_c(t,d){ begin_c_loop(i_fluent_cell, t){

                            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                            for(i_dim = 0; i_dim < 3; i_dim ++){
                                
                                if(_C(i_layer).weight_after_shift[i_cell] > 0.0){

                                    C_UDMI(i_fluent_cell, t, (u_c2c1_x + i_dim)) = test_displ[i_cell][i_dim];
                                    
                                    C_UDMI(i_fluent_cell, t, (u_c2c1_dx + i_dim)) = _C(i_layer).x[i_cell][i_dim];
                                    
                                    C_UDMI(i_fluent_cell, t, (u_c2c1_dx + i_dim)) -= test_displ[i_cell][i_dim] * 
                                    
                                        (_C(i_layer).x_max_global[i_dim] - _C(i_layer).x_min_global[i_dim]) + _C(i_layer).x_min_global[i_dim];
                                }
                                else{
                                    
                                    C_UDMI(i_fluent_cell, t, (u_c2c1_x + i_dim)) = 0.0;
                                    
                                    C_UDMI(i_fluent_cell, t, (u_c2c1_dx + i_dim)) = 0.0;
                                }
                            }

                        }end_c_loop(i_fluent_cell, t)}  
                    }
#endif      

                    // free local vars
                    {
                        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){
                            
                            free(test_displ[i_cell]);
                        }
                        
                        free(test_displ);
                    }

                    rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "rCFD_calibrate_C2Cs (layer %d phase %d):  after calibration error (seriell approx.): %e (m/m3)", i_layer, i_phase, total_error);
                }
                
            }
        }
    
    }

#endif
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_write_C2Cs)
/*************************************************************************************/
{
#if RP_NODE

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    int write_C2C_now;

    // decide whether to write C2C shifts at this function call
    {
        write_C2C_now = 0;

        // no calibration (old version of tracer based C2Cs)
        if(rcfd->Solver_Dict->shifts_from_displacement_fields_on == 0){

            int shifts_ready2write = PRF_GIHIGH1(rcfd->Tracer->ready2write);

            if((shifts_ready2write) && (rcfd->Tracer->frame_counter < rcfd->Solver_Dict->number_of_frames))

                write_C2C_now = 1;
        }

        // displacement field based calibration
        else{

            if((rcfd->Solver->cal_reset_counter > 1) &&

               ((N_TIME % rcfd->Solver_Dict->time_steps_per_monitoring_interval) == 0) &&

               (rcfd->Tracer->frame_counter < rcfd->Solver_Dict->number_of_frames))

                write_C2C_now = 1;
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


#endif
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_write_fields)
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
    rCFD_type *rcfd = (rCFD_type*)myrcfd;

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

                            rcfd->Norms->norm[i_norm] = sqrt(C_U(i_fluent_cell,t) * C_U(i_fluent_cell,t) +

                                C_V(i_fluent_cell,t) * C_V(i_fluent_cell,t) +

                                C_W(i_fluent_cell,t) * C_W(i_fluent_cell,t));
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

            //loop_norms
            for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                fprintf(f_out,"%e \n", rcfd->Norms->norm[i_norm]);
            }

            fclose(f_out);

            total_number_of_norms = PRF_GISUM1(rcfd->Norms->number_of_norms);

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_UNKNOWN, "\n...rCFD_write_fields");

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "wrote norm frame # %d with %d values", rcfd->Norms->frame_counter, total_number_of_norms);
        }

        /* 3. write vof Files */
        if((rcfd->Solver_Dict->number_of_phases > 1) || (rcfd->Phase_Dict[0].single_phase_vof)){

            i_state = rcfd->Solver->current_state;

            //loop_phases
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
                //loop_cells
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

            //loop_phases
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

                            _C_local_diff_tmp[i_cell] = C_MU_EFF(i_fluent_cell, t_phase)/C_R(i_fluent_cell, t_phase);   // (m2/s)

                        }end_c_loop_all(i_fluent_cell, t)

                    }}
                }

                // write rCFD field
                //loop_cells
                for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

                    fprintf(f_out,"%e \n", _C_local_diff_tmp[i_cell]);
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

                //loop_int_cells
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
#endif
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_write_Rec)
/*************************************************************************************/
{
#if RP_NODE

    double  **Norm_Database;

    int     i_state, i_norm, i_cell, i_tmp, i_layer = 0;

    FILE    *f_in = NULL;

#endif

    int     i_frame, i_frame2, i_island;

    double  norm, diff;

    char    file_name[80];

    rCFD_type  *rcfd = (rCFD_type*)myrcfd;

#if RP_HOST

    double  Rec_matrix[rcfd->Solver_Dict->number_of_frames][rcfd->Solver_Dict->number_of_frames];

    int     Rec_jump[rcfd->Solver_Dict->number_of_frames];

    double  Rec_jump_diff[rcfd->Solver_Dict->number_of_frames];

    FILE    *f_out = NULL;
#endif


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

            Message("\n... ERROR: rCFD_read_Norms: f_in == NULL ...\n");
        }
        else{

            //loop_frames
            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                fscanf(f_in, "%d \n", &i_tmp);

                //loop_norms
                for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                    fscanf(f_in, "%le \n", &Norm_Database[i_frame][i_norm]);
                }
            }

            fclose(f_in);
        }
#endif
    }

    //loop_islands
    for(i_island = 0; i_island < rcfd->Solver_Dict->number_of_islands; i_island++){

        /* calc Rec_Matrix */
        {
#if RP_NODE
            double  mean_norm, sum_of_all_norms = 0.0;

            //loop_frames
            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                //loop_norms
                for(i_norm = 0; i_norm < rcfd->Norms->number_of_norms; i_norm++){

                    sum_of_all_norms += Norm_Database[i_frame][i_norm];
                }
            }

            mean_norm = PRF_GRSUM1(sum_of_all_norms) /

                (double) PRF_GISUM1(rcfd->Norms->number_of_norms) /

                (double) rcfd->Solver_Dict->number_of_frames;
#endif

            //loop_frames
            for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                //loop_frames2
                for(i_frame2 = 0; i_frame2 < rcfd->Solver_Dict->number_of_frames; i_frame2++){
#if RP_NODE
                    norm = 0.0;

                    //loop_norms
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
#endif
                    node_to_host_real_1(norm);
#if RP_HOST
                    Rec_matrix[i_frame][i_frame2] = norm;
                    Rec_matrix[i_frame2][i_frame] = norm;
#endif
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

                    //loop_frames
                    for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                        diff = 1e10; /* something large */

                        if(i_frame <= N1_4){

                            for(j_frame = N2_4; j_frame < N3_4; j_frame++){

                                if (Rec_matrix[i_frame][j_frame] < diff){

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

                    //loop_frames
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
                    //loop_frames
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
#endif
        }

        /* write matrix, jumps */
        {
#if RP_HOST
            /* Rec Matrix */
            {
                sprintf(file_name, "%s_%d_%d_%d", rcfd->File_Dict->Matrix_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    Message("\n... ERROR: rCFD_write_Rec: f_out == NULL , Rec_Matrix Filename: %s ...\n", file_name);

                    return;
                }

                //loop_frames
                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    //loop_frames2
                    for(i_frame2 = 0; i_frame2 < rcfd->Solver_Dict->number_of_frames; i_frame2++){

                        fprintf(f_out, "%e ", Rec_matrix[i_frame][i_frame2]);
                    }

                    fprintf(f_out, "\n");
                }

                Message("\n...rCFD_write_Rec: wrote %s ...\n", file_name);

                fclose(f_out);
            }

            /* Rec Path */
            {
                sprintf(file_name, "%s_%d_%d_%d", rcfd->File_Dict->Jump_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    Message("\n... ERROR: rCFD_write_Rec: f_out == NULL , Rec_Path Filename: %s ...\n", file_name);

                    return;
                }

                //loop_frames
                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    fprintf(f_out, "%d \n", Rec_jump[i_frame]);
                }

                Message("\n...rCFD_write_Rec: wrote %s ...\n", file_name);

                fclose(f_out);
            }

            /* Rec Path Diff */
            {
                sprintf(file_name, "%s_diff_%d_%d_%d", rcfd->File_Dict->Jump_filename, rcfd->Solver->current_state, rcfd->Solver->current_state, i_island);

                f_out = fopen(file_name, "w");

                if(f_out == NULL){

                    Message("\n... ERROR: rCFD_write_Rec: f_out == NULL , Rec_Path Filename: %s ...\n", file_name);

                    return;
                }

                //loop_frames
                for(i_frame = 0; i_frame < rcfd->Solver_Dict->number_of_frames; i_frame++){

                    fprintf(f_out, "%e \n", Rec_jump_diff[i_frame]);
                }

                Message("\n...rCFD_write_Rec: wrote %s ...\n", file_name);

                fclose(f_out);
            }

#endif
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
#endif
    }

    Message0("\n\n...rCFD_write_Rec");
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_write_Topo)
/*************************************************************************************/
{
#if RP_NODE
    int     i_thread, i_cell, i_fluent_cell, i_face, i_fluent_face, i_dim;
    int     number_of_cells, number_of_faces;
    char    file_name[80];
    FILE    *f_out      = NULL;
    int     *face_c0    = NULL;
    int     *face_c1    = NULL;
    double  **face_area = NULL;
    int     *cell_host  = NULL;
    double  *cell_volume= NULL;
    double  **cell_x    = NULL;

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
    fprintf(f_out, "%d %d \n", number_of_cells, number_of_faces);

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

    Message("\n...rCFD_write_Topo: wrote %s ...\n", file_name);

    fclose(f_out);

#endif
}

/*************************************************************************************/
DEFINE_ON_DEMAND(rCFD_free_all)
/*************************************************************************************/
{
    rcfd_close(myrcfd);

    fluent_free_topo();
}

