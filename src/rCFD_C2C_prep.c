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

                        start_position_coords[i_arr] = p_start[0]; i_arr++;
                        start_position_coords[i_arr] = p_start[1]; i_arr++;
                        start_position_coords[i_arr] = p_start[2]; i_arr++;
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

    int         i_phase, i_phase_fluent;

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

            /* allocate max. number of shifts,
               multiply by 2  because of tracer splitting in slow cells
               by default, each phase has the same number_of_shifts */

            //loop_phases
            for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

                rcfd->Tracer->number_of_shifts[i_phase] = 2 * (node_last + 1) * number_of_cells_in_partition * rcfd->Tracer_Dict->number_of_Tracers_per_cell;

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

#define _tracer_splitting_on 1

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
                p->user[p_c0]       = (double)i_cell;
                p->user[p_node0]    = (double)myid;
                p->user[p_w0]       = C_VOLUME(i_fluent_cell,t) * p->user[p_phase_fraction];
                p->user[p_c_old]    = (double)i_cell;

                p->state.V[0] = C_U(i_fluent_cell,t_phase);
                p->state.V[1] = C_V(i_fluent_cell,t_phase);
                p->state.V[2] = C_W(i_fluent_cell,t_phase);

                p->user[p_time_ratio] = 1.0;
            }

            /* tracer_splitting in slow cells */
            if(_tracer_splitting_on){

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

            p->user[p_just_started] = 0.;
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

            if((TRACER_FROM_SLOW_CELL) && (TRACER_DATABASE_NOT_FULL) && (TRACER_NOT_STORED_YET)){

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
                rcfd->Tracer->shifts[i_phase][i_tracer].node1 =    myid;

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
DEFINE_EXECUTE_AT_END(rCFD_write_C2Cs)
/*************************************************************************************/
{
#if RP_NODE

#define _local_debug_flag   0

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    rcfd->Tracer->ready2write = PRF_GIHIGH1(rcfd->Tracer->ready2write);

    if((rcfd->Tracer->ready2write == 1) && (TRACER_DATABASE_NOT_FULL)){

#if 1   /* local vars */

        int     i_phase, i_state, i_tracer, i_cell, i_fluent_cell, i_thread, i_layer, i_face, i_fluent_face, i_node, i_node2;

        int     total_number_of_stored_C2Cs, number_of_unhit_cells, number_of_fill_loops, number_of_lock_cells;

        int     c0, c1, c, node0, node1;

        double  w0, average_density, local_flux, local_shift_volume;

        double  *_C_vof_tmp = NULL, **CFD_p2p_fluxes = NULL, **rCFD_p2p_fluxes = NULL;

        FILE    *f_out = NULL;

        char    file_name[80];

        Domain  *d = Get_Domain(1);

        Thread  *t = NULL, *t_phase = NULL, *ct0 = NULL, *ct1 = NULL, *ct0_phase = NULL, *ct1_phase = NULL, *ft = NULL, *ft_phase = NULL;
#endif

        i_layer = 0;

        //loop_phases
        for(i_phase = 0; i_phase < rcfd->Solver_Dict->number_of_phases; i_phase++){

            /* open f_out */
            {
                i_state = rcfd->Solver->current_state;

                sprintf(file_name,"%s_%d_%d_%d", rcfd->File_Dict->C2C_filename, i_state, i_phase, myid);

                if(rcfd->Tracer->frame_counter == 0){

                    f_out = fopen(file_name,"w");
                }
                else{

                    f_out = fopen(file_name,"a");
                }

                if(f_out == NULL){

                    Message("\n... ERROR: rCFD_write_C2Cs: f_out == NULL  ...\n");

                    return;
                }
            }

            /* write C2C shifts */
            {
                if(rcfd->Tracer->monitor_counter[i_phase] > 0){

                    // initializations (_C(i_layer).hit_by_other_cell, _C(i_layer).weight_after_shift, number_of_lock_cells)
                    {
                        // initialize _C(i_layer).hit_by_other_cell = 1 (all cells)
                        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop(i_fluent_cell,t){

                            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                            _C(i_layer).hit_by_other_cell[i_cell] = 1;

                        }end_c_loop(i_fluent_cell,t)}};

                        // _C(i_layer).weight_after_shift (per phase, used for identifying unhit cells)
                        //loop_cells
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
                            if(_local_debug_flag){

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
                                for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                                    node0 =     rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                                    node1 =     rcfd->Tracer->shifts[i_phase][i_tracer].node1;
                                    w0 =        rcfd->Tracer->shifts[i_phase][i_tracer].w0;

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
                            if(_local_debug_flag){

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
                            for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                                node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                                node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                                if(node0 != node1){

                                    if(rCFD_p2p_fluxes[node0][node1] > 0.0){

                                        rcfd->Tracer->shifts[i_phase][i_tracer].w0 *= CFD_p2p_fluxes[node0][node1] / rCFD_p2p_fluxes[node0][node1];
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
                                for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                                    node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                                    node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;
                                    w0 =    rcfd->Tracer->shifts[i_phase][i_tracer].w0;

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
                            if(_local_debug_flag){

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
                        //loop_cells
                        for(i_cell = 0; i_cell < _CELL_DICT(i_layer).number_of_cells; i_cell++){

                            _C(i_layer).hit_by_other_cell[i_cell] = 0;
                        }

                        // loop tracers and event. set _C(i_layer).hit_by_other_cell = 1
                        for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                            c0 =    rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                            node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                            c1 =    rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                            node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                            if((c0 != c1) || (node0 != node1)){

                                _C(i_layer).hit_by_other_cell[c1] += 1;
                            }
                        }

                        // loop tracers and count lock cells
                        {
                            number_of_lock_cells = 0;

                            for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                                c1 = rcfd->Tracer->shifts[i_phase][i_tracer].c1;

                                if(_C(i_layer).hit_by_other_cell[c1] == 0){

                                    number_of_lock_cells++;
                                }
                            }
                        }
                    }

                    /* write valid c2c shifts, update _C(i_layer).weight_after_shift */
                    {
                        fprintf(f_out,"%d \n", (rcfd->Tracer->monitor_counter[i_phase] - number_of_lock_cells));

                        for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                            c0 =    rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                            node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                            c1 =    rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                            node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;
                            w0 =    rcfd->Tracer->shifts[i_phase][i_tracer].w0;

                            if(_C(i_layer).hit_by_other_cell[c1]){

                                fprintf(f_out,"%d %d %d %d %e\n", c0, node0, c1, node1, w0);

                                _C(i_layer).weight_after_shift[c1] += w0; // set per phase
                            }
                        }
                    }

                    total_number_of_stored_C2Cs = rcfd->Tracer->monitor_counter[i_phase];

                    rcfd->Tracer->monitor_counter[i_phase] = 0;
                }
                else{

                    fprintf(f_out,"%d \n", rcfd->Tracer->monitor_counter[i_phase]);

                    total_number_of_stored_C2Cs = 0;
                }

                fclose(f_out);
            }

            /* check for unhit cells, message & transcript */
            {
                /* check for large regions of unhit cells, which cannot be repaired by fill_holes */
                {

                    /* C3: adapted version of fill holes */
                    {
                        number_of_unhit_cells = 1;

                        number_of_fill_loops = 0;

                        //loop_int_cells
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
                            //loop_faces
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

        }

        rcfd->Tracer->frame_counter++;

        rcfd->Tracer->ready2write = 0;
    }
    else{

       Message0("\n... no Tracer frame written; already wrote %d frames ...", rcfd->Tracer->frame_counter);
    }

#undef _local_debug_flag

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

    if ((rcfd->Tracer->monitoring_started) && (NORMS_WRITE_INTERVAL) && (NORM_DATABASE_NOT_FULL)){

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

        Message0("\n... no Norm frame written; already wrote %d frames...", rcfd->Norms->frame_counter);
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
    int     write_cell_nodes = 0;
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
    int     **cell_node_ids = NULL;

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
            // contains number of nodes followed by node IDs
            int i, n = 0;
            int *data = (int*)malloc(sizeof(int) * number_of_cells * (1 + MAX_NODES_PER_CELL_RCFD));
            cell_node_ids = (int**)malloc(sizeof(int*) * number_of_cells);

            for(i = 0; i < number_of_cells; ++i){
                cell_node_ids[i] = &data[n];
                n += (1 + MAX_NODES_PER_CELL_RCFD);
            }
        }

        /* collect cell node count and cell node IDs */
        {
            thread_loop_c(t, d){if(FLUID_CELL_THREAD_P(t)){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                begin_c_loop_all(i_fluent_cell, t){

                    i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                    cell_node_ids[i_cell][0] = C_NNODES(i_fluent_cell, t);

                    c_node_loop(i_fluent_cell,t,i_node){

                        if(i_node == MAX_NODES_PER_CELL_RCFD) break;

                        node = C_NODE(i_fluent_cell,t,i_node);

                        cell_node_ids[i_cell][i_node+1] = N_UDMI(node, NODE_LOCAL_ID);
                    }
                }end_c_loop_all(i_fluent_cell,t)
            }}
        }

        /* write cell type and local node IDs */
        {
            for(i_cell = 0; i_cell < number_of_cells; ++i_cell){

                // detect cell type based on node count, convert node order to VTK convention
                switch(cell_node_ids[i_cell][0]){

                case 3:
                    // Fluent = VTK
                    fprintf(f_out, "%d %d %d %d \n", CT_TRIANGLE,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][2], cell_node_ids[i_cell][3]);
                    break;
                case 4:
#if RP_2D
                    // Fluent = VTK
                    fprintf(f_out, "%d %d %d %d %d \n", CT_QUADRILATERAL,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][2], cell_node_ids[i_cell][3], cell_node_ids[i_cell][4]);
#else // RP_3D
                    // Fluent =/= VTK
                    fprintf(f_out, "%d %d %d %d %d \n", CT_TETRAHEDRON,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][3], cell_node_ids[i_cell][2], cell_node_ids[i_cell][4]);
#endif
                    break;
                case 5:
                    // Fluent =/= VTK
                    fprintf(f_out, "%d %d %d %d %d %d \n", CT_PYRAMID,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][4], cell_node_ids[i_cell][3],
                            cell_node_ids[i_cell][2], cell_node_ids[i_cell][5]);
                    break;
                case 6:
                    // Fluent = VTK
                    fprintf(f_out, "%d %d %d %d %d %d %d \n", CT_WEDGE,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][2], cell_node_ids[i_cell][3],
                            cell_node_ids[i_cell][4], cell_node_ids[i_cell][5], cell_node_ids[i_cell][6]);
                    break;
                case 8:
                    // Fluent =/= VTK
                    fprintf(f_out, "%d %d %d %d %d %d %d %d %d \n", CT_HEXAHEDRON,
                            cell_node_ids[i_cell][1], cell_node_ids[i_cell][4], cell_node_ids[i_cell][3], cell_node_ids[i_cell][2],
                            cell_node_ids[i_cell][5], cell_node_ids[i_cell][8], cell_node_ids[i_cell][7], cell_node_ids[i_cell][6]);
                    break;
                default:
                    fprintf(f_out, "%d %d \n", CT_VERTEX, cell_node_ids[i_cell][1]);
                    // ERROR CT_POLYHEDRON NOT SUPPORTED
                    break;
                }
            }
        }

        /* free cell node memory */
        {
            if(cell_node_ids){
                free(cell_node_ids[0]);
                free(cell_node_ids);
            }
        }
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

