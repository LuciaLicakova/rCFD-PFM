#include <stdio.h>

#include "udf.h"
#include "rCFD_library.h"
#include "rCFD_types.h"
#include "rCFD_macros.h"
#include "rCFD_fluent.h"
#include "rCFD_user.h"
#include "rCFD_utilities.h"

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

    rCFD_write_Topo (still missing)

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


#define _tracer_reverse_direction_on 1

#define _tracer_splitting_on 0

#define _calibration_on 1

#define _calibration_max_number_of_aligned_nb_cells 500

#define _calibration_small_value 1.0e-6
#define _calibration_large_value 1.0e10

enum{
    _calibration_nearest_aligned_nb_cells_format,
    _calibration_Cart_cell_format,
    _calibration_arbitrary_cell_format,
    _calibration_weighted_distances_format
};

#define _calibration_format _calibration_nearest_aligned_nb_cells_format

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

        loop_phases{

            dt_cross_min[i_phase] = 1.e10;
            dt_cross_max[i_phase] = -1.e10;
        }
    }

    /* 2. set C.average_velocity, C.crossing_time, dt_cross_min/max */
    thread_loop_c(t,d){ begin_c_loop_int(i_fluent_cell, t){

        i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

        i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

        loop_phases{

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

                _C.average_velocity[i_phase][i_cell] = ((double)number_of_monitoring_steps * _C.average_velocity[i_phase][i_cell] + v_mag) /

                    (double)(number_of_monitoring_steps + 1);

                if(_C.average_velocity[i_phase][i_cell] > 0.0){

                    _C.crossing_time[i_phase][i_cell] = _C.grid_spacing[i_cell]/_C.average_velocity[i_phase][i_cell];
                }
                else{

                    _C.crossing_time[i_phase][i_cell] = 1.0e10; /* something large */
                }
            }

            /* 2.3 set dt_cross_min/max */
            {
                if((dt_cross_max[i_phase] < _C.crossing_time[i_phase][i_cell]) && (_C.crossing_time[i_phase][i_cell] < 1.e10)){

                    dt_cross_max[i_phase] = _C.crossing_time[i_phase][i_cell];
                }

                if(dt_cross_min[i_phase] > _C.crossing_time[i_phase][i_cell]){

                    dt_cross_min[i_phase] = _C.crossing_time[i_phase][i_cell];
                }
            }
        }

    }end_c_loop_int(i_fluent_cell, t)}

    /* 3. recommend recurrence time-step width */
    {
        dt_cross_min_global = 1.e10;

        loop_phases{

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

            if  (no_ROI_defined || cell_in_ROI){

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

            if(no_ROI_defined || cell_in_ROI){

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

                        if(_tracer_reverse_direction_on){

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

        loop_phases{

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

                if((not_Tracer_start_interval) || (too_early_to_start_Tracers) || (Tracer_Database_full) || (kill_Tracer_by_coarse_graining)){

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



            loop_phases{

                /* allocate max. number of shifts,
                   multiply by 2  because of tracer splitting in slow cells
                   by default, each phase has the same number_of_shifts */

                rcfd->Tracer->number_of_shifts[i_phase] = 2 * (node_last + 1) * number_of_cells_in_partition * rcfd->Tracer_Dict->number_of_Tracers_per_cell;

                if(_calibration_on){

                    // each cell is hit only once and then additional C2Cs are added by alibration
                    rcfd->Tracer->number_of_shifts[i_phase] = _calibration_max_number_of_aligned_nb_cells * number_of_cells_in_partition;
                }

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
        loop_phases{

            number_of_valid_tracers[i_phase] = PRF_GISUM1(number_of_valid_tracers[i_phase]);

            number_of_invalid_tracers[i_phase] = PRF_GISUM1(number_of_invalid_tracers[i_phase]);
        }

        if(CURRENT_TIMESTEP > rcfd->Solver_Dict->global_time_step){

            rcfd_report0(rcfd, RC_INIT_TRACERS, RP_INFO, "CURRENT_TIMESTEP (%e) > Solver_Dict.global_time_step (%e)",
                          CURRENT_TIMESTEP, rcfd->Solver_Dict->global_time_step);
        }

        rcfd_report0(rcfd, RC_INIT_TRACERS, RP_INFO, "rcfd_init_tracers at timestep %ld", N_TIME);

        loop_phases{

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
        if(Tracer_invalid){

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
        if(Tracer_just_started){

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
            if(_tracer_splitting_on){

                v_mag = sqrt( C_U(i_fluent_cell, t_phase) * C_U(i_fluent_cell, t_phase) +
                              C_V(i_fluent_cell, t_phase) * C_V(i_fluent_cell, t_phase) +
                              C_W(i_fluent_cell, t_phase) * C_W(i_fluent_cell, t_phase) );

                if(v_mag < _C.grid_spacing[i_cell] / (100. * rcfd->Solver_Dict->global_time_step)){

                    _C.crossing_time[i_phase][i_cell] = 100. * rcfd->Solver_Dict->global_time_step;
                }
                else{

                    _C.crossing_time[i_phase][i_cell] = _C.grid_spacing[i_cell] / v_mag;
                }

                if(excess_Tracer_cell_crossing_time){

                    time_ratio = _C.crossing_time[i_phase][i_cell] / (2. * rcfd->Phase_Dict[i_phase].time_step);  /* (time_ratio > 1.) */

                    p->user[p_time_ratio] = time_ratio;

                    /* store c0_c0_tracer */
                    if((Tracer_Database_not_full) && (p->user[p_w0] > 0.0)){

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

            if(_tracer_reverse_direction_on){

                p->user[p_time_ratio] *= -1.0;
            }

        }

        /* 4. Consider (i) RWM changes across cells  (ii) fast Tracer from slow cells */
        if(Tracer_has_crossed_cell_border){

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

            if((_tracer_splitting_on) && (Tracer_from_slow_cell) && (Tracer_Database_not_full) && (Tracer_not_stored_yet)){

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
        if((Tracer_lifetime_expired) && (Tracer_Database_not_full)){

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


#if RP_NODE

static int      _calibration_reset_counter = 0;

enum{
  uds_cal_x,
  uds_cal_y,
  uds_cal_z,

  _number_of_Fluent_uds
};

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

    u_tmp1,
    u_tmp2,

    _number_of_rCFD_user_vars
};

#endif

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_generate_calibration_fields)
/*************************************************************************************/
{
#if RP_NODE

#if 1   // local vars

    int     i_dim, i_thread, i_fluent_cell, i_cell, i_layer;

    int     tracers_are_ready;

    double  x[3], x_new[3];

    Domain  *d = Get_Domain(1);

    Thread  *t = NULL;

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

#endif

    tracers_are_ready = PRF_GIHIGH1(rcfd->Tracer->ready2write);

    // eventually write calibration patterns
    if((_calibration_reset_counter > 0) && (tracers_are_ready)){

        // write calibration field to _C.user
        {
            i_layer = 0;

            thread_loop_c(t,d){ begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                for(i_dim = 0; i_dim < 3; i_dim ++){

                    _C.user[i_cell][(u_cal_x + i_dim)] = C_UDSI(i_fluent_cell, t, (uds_cal_x + i_dim));
                }

                C_CENTROID(x, i_fluent_cell, t);   // real-world coord.

                for(i_dim = 0; i_dim < 3; i_dim ++){

                    x_new[i_dim] = C_UDSI(i_cell, t, (uds_cal_x + i_dim)) *

                        (_C.x_max_global[i_dim] - _C.x_min_global[i_dim]) + _C.x_min_global[i_dim];    // real-world coord.

                    _C.user[i_cell][(u_cal_dx + i_dim)] = x[i_dim] - x_new[i_dim];
                }

            }end_c_loop_int(i_fluent_cell, t)}

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... wrote calibration_patterns to _C.user ...\n");
        }
    }

    // event. reset calibration patterns
    if((_calibration_reset_counter == 0) || (tracers_are_ready)){

        thread_loop_c(t,d){ begin_c_loop(i_fluent_cell, t){

            C_CENTROID(x, i_fluent_cell, t);

            for(i_dim = 0; i_dim < 3; i_dim ++){

                C_UDSI(i_fluent_cell, t, (uds_cal_x + i_dim)) = (x[i_dim] - _C.x_min_global[i_dim]) / (_C.x_max_global[i_dim] - _C.x_min_global[i_dim]);
            }

        }end_c_loop(i_fluent_cell, t)}

        if(_tracer_start_interval){ // at the start phase, we just always reset before starting monitoring

            _calibration_reset_counter ++;
        }

        rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... reset_calibration_patterns # %d ...\n", _calibration_reset_counter);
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

    i_layer = 0;

    begin_f_loop_int(i_face, t){

        F_CENTROID(x, i_face, t);

        switch (i_uds)
        {
            case uds_cal_x:
            {
                F_PROFILE(i_face, t, i_uds) = (x[0] - _C.x_min_global[0]) / (_C.x_max_global[0] - _C.x_min_global[0]);

                break;
            }

            case uds_cal_y:
            {
                F_PROFILE(i_face, t, i_uds) = (x[1] - _C.x_min_global[1]) / (_C.x_max_global[1] - _C.x_min_global[1]);

                break;
            }

            case uds_cal_z:
            {
                F_PROFILE(i_face, t, i_uds) = (x[2] - _C.x_min_global[2]) / (_C.x_max_global[2] - _C.x_min_global[2]);

                break;
            }

            default: break;
        }

    }end_f_loop_int(i_face, t)

#endif
}

int calibrate_shifts(rCFD_type* rcfd, C2C_shift_type *shift, int number_of_shifts, double **cal_coord, int i_layer, int i_phase, short format)
{
#if RP_NODE

    /* known limitations

        _calibration_nearest_aligned_nb_cells_format:

            in some cases three c0-nb cells are not enough to reach cal_x (we might need to use more nb cells)
    */

    // check args
    {
        if((rcfd == NULL)||(shift == NULL)||(cal_coord == NULL)||
           (number_of_shifts >= rcfd->Tracer->number_of_shifts[i_phase])||(number_of_shifts < 1)){

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_WARNING, "\nadd_shifts_by_calibration[%d]: invalid arguments (number_of_shifts %d)\n",

                myid, number_of_shifts);

            return 0;
        }
    }

#if 1   // local vars

    int     i_shift, i_shift_new, i_dim, i_nb, i_nnb, i_neg = 0, i_aligned, i_nb0, i_nb1, i_nb2;

    int     c0, c1, node0, node1, min_dist_id, c0_nb, c0_nb0, c0_nb1, c0_nb2, c0_old;

    int     success_nb0, success_nb1, success_nb2, n_unalign, n_align_neg, n_align_pos, n_align_nb_cells;

    int     *aligned_nb_list = NULL;

    double  min_dist, dist, dist0, dist_c0, dist1, c0_nb0_w0, c0_nb1_w0, c0_nb2_w0, vec_align, c0_w0, w0, sum_of_weights;

    double  max_vec_align, max_ortho, vec_cross_mag, vec_mag, vec_align_cross, det, length_0, length_1, length_2;

    double  x_cal[3], vec_c0_cal[3], vec_c0_nb[3], vec_c0_nb0[3], vec_c0_nb1[3], vec_c0_nb2[3], vec_xyz[3], vec_cross[3];

    double  **M = NULL, **M_inv = NULL;

#endif

    switch (format){

        case _calibration_nearest_aligned_nb_cells_format:
        {

            i_shift_new = 0;

            aligned_nb_list = (int*)malloc(_calibration_max_number_of_aligned_nb_cells * sizeof(int));

            n_unalign = 0; n_align_neg = 0; n_align_pos = 0;

            for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                // set loop vars
                {
                    c0 =    shift[i_shift].c0;
                    node0 = shift[i_shift].node0;
                    w0 =    shift[i_shift].w0;
                    c1 =    shift[i_shift].c1;
                    node1 = shift[i_shift].node1;

                    loop_dim{

                        x_cal[i_dim] = cal_coord[c1][i_dim];    // real-world coord.
                    }

                    c0_w0 = -1.0;

                    c0_nb0_w0 = -1.0;
                    c0_nb1_w0 = -1.0;
                    c0_nb2_w0 = -1.0;

                    c0_nb0 = -1;
                    c0_nb1 = -1;
                    c0_nb2 = -1;

                    success_nb0 = 1;
                    success_nb1 = 1;
                }

                // find nearest c0 cell, event. update c0
                {

                    min_dist = cell2point_distance(rcfd, i_layer, c0, x_cal);

                    min_dist_id = c0;

                    c0_old = -1;

                    while(c0 != c0_old){

                        c0_old = c0;

                        loop_nnb_cells(c0){

                            dist = cell2point_distance(rcfd, i_layer, _C.nb_cell[c0][i_nnb], x_cal);

                            if(dist < min_dist){

                                min_dist = dist;

                                min_dist_id = _C.nb_cell[c0][i_nnb];
                            }
                        }

                        // if interior cell, adapt c0
                        if(min_dist_id < _Cell_Dict.number_of_int_cells){

                            c0 = min_dist_id;

                            shift[i_shift].c0 = min_dist_id;
                        }
                    }

                    // vec x_c0 to x_cal
                    loop_dim{

                        vec_c0_cal[i_dim] = x_cal[i_dim] - _C.x[c0][i_dim];
                    }

                }

                // create list of aligned nb cells
                {
                    n_align_nb_cells = 0;

                    for(i_nb = 0; i_nb < _calibration_max_number_of_aligned_nb_cells; i_nb++) aligned_nb_list[i_nb] = -1;

                    loop_nnb_cells(c0){

                        c0_nb = _C.nnb_cell[c0][i_nnb];

                        loop_dim{

                            vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                        }

                        vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                        if(vec_align > 0.0){

                            if(n_align_nb_cells  < _calibration_max_number_of_aligned_nb_cells){

                                aligned_nb_list[n_align_nb_cells] = c0_nb;

                                n_align_nb_cells ++;

                            }
                            else

                                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs[%d]: c0 = %d has more than %d aligned neighbours ...\n",

                                    myid, c0, _calibration_max_number_of_aligned_nb_cells);

                        }
                    }

                    if(n_align_nb_cells  >= 3) success_nb0 = 1;

                    else{ // average with nearest nnb cell

                        //rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs[%d]: c0 = %d doesn't have three aligned neighbours ...\n", myid, c0);

                        // average with nearest nnb cell, however, this doen't prevent information lock ...
                        {

                            dist_c0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

                            if(dist_c0 > 0.0){

                                sum_of_weights = dist_c0;

                                min_dist = _calibration_large_value;

                                c0_nb = -1;

                                loop_nnb_cells(c0){

                                    c0_nb = _C.nb_cell[c0][i_nnb];

                                    dist = cell2point_distance(rcfd, i_layer, c0_nb, x_cal);

                                    if(dist < min_dist){

                                        min_dist = dist;

                                        min_dist_id = c0_nb;
                                    }
                                }

                                sum_of_weights += min_dist;

                                if(sum_of_weights > 0.0){

                                    c0_w0 = min_dist / sum_of_weights;

                                    c0_nb0 = c0_nb;

                                    c0_nb0_w0 = dist_c0 / sum_of_weights;

                                    c0_nb1_w0 = -1.0; c0_nb2_w0 = -1.0;
                                }
                                else{

                                    c0_w0 = 1.0;

                                    c0_nb0_w0 = -1.0; c0_nb1_w0 = -1.0; c0_nb2_w0 = -1.0;
                                }
                            }
                            else{

                                c0_w0 = 1.0;

                                c0_nb0_w0 = -1.0; c0_nb1_w0 = -1.0; c0_nb2_w0 = -1.0;
                            }

                        }

                        success_nb0 = 0; n_unalign ++;
                    }

                }

                // look for three nearest aligned nb cells
                if(success_nb0){

                    i_nb = 0;

                    length_0 = _calibration_large_value;
                    length_1 = _calibration_large_value;
                    length_2 = _calibration_large_value;

                    while((i_nb < _calibration_max_number_of_aligned_nb_cells) && (aligned_nb_list[i_nb] > -1)){

                        c0_nb = aligned_nb_list[i_nb];

                        loop_dim vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];

                        vec_mag = vector_magnitude(vec_c0_nb);

                        if(vec_mag < length_0){

                            c0_nb2 = c0_nb1;
                            length_2 =length_1;
                            loop_dim vec_c0_nb2[i_dim] = vec_c0_nb1[i_dim];

                            c0_nb1 = c0_nb0;
                            length_1 =length_0;
                            loop_dim vec_c0_nb1[i_dim] = vec_c0_nb0[i_dim];

                            c0_nb0 = aligned_nb_list[i_nb];
                            length_0 = vec_mag;
                            loop_dim vec_c0_nb0[i_dim] = vec_c0_nb[i_dim];
                        }
                        else if(vec_mag < length_1){

                            c0_nb2 = c0_nb1;
                            length_2 =length_1;
                            loop_dim vec_c0_nb2[i_dim] = vec_c0_nb1[i_dim];

                            c0_nb1 = aligned_nb_list[i_nb];
                            length_1 = vec_mag;
                            loop_dim vec_c0_nb1[i_dim] = vec_c0_nb[i_dim];
                        }
                        else if(vec_mag < length_2){

                            c0_nb2 = aligned_nb_list[i_nb];
                            length_2 = vec_mag;
                            loop_dim vec_c0_nb2[i_dim] = vec_c0_nb[i_dim];
                        }

#if 0
                        c0_nb = aligned_nb_list[i_nb];

                        loop_dim vec_cal_nb[i_dim] = _C.x[c0_nb][i_dim] - x_cal[i_dim];

                        vec_mag = vector_magnitude(vec_cal_nb);

                        if(vec_mag < length_0){

                            c0_nb2 = c0_nb1;
                            length_2 =length_1;
                            loop_dim vec_c0_nb2[i_dim] = vec_c0_nb1[i_dim];

                            c0_nb1 = c0_nb0;
                            length_1 =length_0;
                            loop_dim vec_c0_nb1[i_dim] = vec_c0_nb0[i_dim];

                            c0_nb0 = c0_nb;
                            length_0 = vec_mag;
                            loop_dim vec_c0_nb0[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                        }
                        else if(vec_mag < length_1){

                            c0_nb2 = c0_nb1;
                            length_2 =length_1;
                            loop_dim vec_c0_nb2[i_dim] = vec_c0_nb1[i_dim];

                            c0_nb1 = c0_nb;
                            length_1 = vec_mag;
                            loop_dim vec_c0_nb1[i_dim] =  _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                        }
                        else if(vec_mag < length_2){

                            c0_nb2 = c0_nb;
                            length_2 = vec_mag;
                            loop_dim vec_c0_nb2[i_dim] =  _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                        }
#endif

                        i_nb++;
                    }
                }

                // calculate c0_nb_weights
                if(success_nb0){

                    // allocate and init M, M_inv
                    {
                        i_neg = 0;

                        M = (double**)malloc(3 * sizeof(double*));
                        M_inv = (double**)malloc(3 * sizeof(double*));

                        loop_dim{

                            M[i_dim] = (double*)malloc(3 * sizeof(double));
                            M_inv[i_dim] = (double*)malloc(3 * sizeof(double));

                            M[i_dim][0] = 0.0;
                            M[i_dim][1] = 0.0;
                            M[i_dim][2] = 0.0;

                            M_inv[i_dim][0] = 0.0;
                            M_inv[i_dim][1] = 0.0;
                            M_inv[i_dim][2] = 0.0;
                        }
                    }

                    success_nb1 = 0;

                    i_nb0 = 0; i_nb1 = 1; i_nb2 = 2;

                    //loop over indices of aligned nb cells
                    while((success_nb1 == 0) && (i_nb0 < (n_align_nb_cells - 3))){

                        // set vectors to triple nb cells
                        {
                            c0_nb0 = aligned_nb_list[i_nb0];
                            c0_nb1 = aligned_nb_list[i_nb1];
                            c0_nb2 = aligned_nb_list[i_nb2];

                            loop_dim vec_c0_nb0[i_dim] = _C.x[c0_nb0][i_dim] - _C.x[c0][i_dim];
                            loop_dim vec_c0_nb1[i_dim] = _C.x[c0_nb1][i_dim] - _C.x[c0][i_dim];
                            loop_dim vec_c0_nb2[i_dim] = _C.x[c0_nb2][i_dim] - _C.x[c0][i_dim];
                        }

                        // calculate individual weights
                        {
                            M[0][0] = vec_c0_nb0[0]; M[0][1] = vec_c0_nb1[0]; M[0][2] = vec_c0_nb2[0];
                            M[1][0] = vec_c0_nb0[1]; M[1][1] = vec_c0_nb1[1]; M[1][2] = vec_c0_nb2[1];
                            M[2][0] = vec_c0_nb0[2]; M[2][1] = vec_c0_nb1[2]; M[2][2] = vec_c0_nb2[2];

                            det = inverse_3x3(M, M_inv);

                            if (det != 0.0){

                                c0_nb0_w0 = M_inv[0][0]*vec_c0_cal[0] + M_inv[0][1]*vec_c0_cal[1] + M_inv[0][2]*vec_c0_cal[2];
                                c0_nb1_w0 = M_inv[1][0]*vec_c0_cal[0] + M_inv[1][1]*vec_c0_cal[1] + M_inv[1][2]*vec_c0_cal[2];
                                c0_nb2_w0 = M_inv[2][0]*vec_c0_cal[0] + M_inv[2][1]*vec_c0_cal[1] + M_inv[2][2]*vec_c0_cal[2];

                                c0_w0 = 1.0 - (c0_nb0_w0 + c0_nb1_w0 + c0_nb2_w0);
                            }
                            else{

                                c0_nb0_w0 = -1.0;
                                c0_nb1_w0 = -1.0;
                                c0_nb2_w0 = -1.0;

                                c0_w0 = -1.0;
                            }
                        }

                        // check if all pos ?
                        {
                            if((c0_nb0_w0 > 0.0) && (c0_nb1_w0 > 0.0) && (c0_nb2_w0 > 0.0) && (c0_w0 > 0.0))

                                success_nb1 = 1;
                        }

                        // event. advance indices
                        if(!success_nb1){

                            if(i_nb2 < (n_align_nb_cells - 2)) i_nb2 ++;

                            else if (i_nb1 < (n_align_nb_cells - 3)){

                                i_nb1 ++; i_nb2 = i_nb1 + 1;
                            }

                            else{

                                i_nb0 ++, i_nb1 = i_nb0 + 1; i_nb2 = i_nb0 + 2;
                            }
                        }

                    }

                    // free M, M_inv
                    {
                        loop_dim{

                            free(M[i_dim]);

                            free(M_inv[i_dim]);
                        }

                        free(M);

                        free(M_inv);
                    }

                    // check success
                    {
                        if(success_nb1){

                            n_align_pos++;
                        }
                        else{

                            c0_w0 = 1.0;

                            c0_nb0_w0 = -1.0;
                            c0_nb1_w0 = -1.0;
                            c0_nb2_w0 = -1.0;

                            n_align_neg++;
                        }
                    }

                }

                // event. add new shifts
                {

                    if((number_of_shifts + i_shift_new + 3) < rcfd->Tracer->number_of_shifts[i_phase]){

                        if(c0_w0 > 0.0) shift[i_shift].w0 = w0 * c0_w0;

                        if(c0_nb0_w0 > 0.0){

                            shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb0;
                            shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb0_w0;
                            shift[(number_of_shifts + i_shift_new)].node0 = node0;
                            shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                            shift[(number_of_shifts + i_shift_new)].node1 = node1;

                            i_shift_new ++;
                        }

                        if(c0_nb1_w0 > 0.0){

                            shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb1;
                            shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb1_w0;
                            shift[(number_of_shifts + i_shift_new)].node0 = node0;
                            shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                            shift[(number_of_shifts + i_shift_new)].node1 = node1;

                            i_shift_new ++;
                        }

                        if(c0_nb2_w0 > 0.0){

                            shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb2;
                            shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb2_w0;
                            shift[(number_of_shifts + i_shift_new)].node0 = node0;
                            shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                            shift[(number_of_shifts + i_shift_new)].node1 = node1;

                            i_shift_new ++;
                        }
                    }
                    else{

                        rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_WARNING, "\n... calibrate_C2Cs[%d]: could not add new shifts (list is full) ...\n", myid);

                        return i_shift_new;
                    }

                }

            } // loop original shifts

            // free local vars
            {
                free(aligned_nb_list);
            }

            Message("\n... calibrate_C2Cs[%d]: unalign %d align_neg %d align_pos %d\n", myid, n_unalign, n_align_neg, n_align_pos);

            return i_shift_new;
        }

        case _calibration_Cart_cell_format:     // OLD
        {
            i_shift_new = 0;

            for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                // set loop vars
                {
                    c0 =    shift[i_shift].c0;
                    node0 = shift[i_shift].node0;
                    w0 =    shift[i_shift].w0;
                    c1 =    shift[i_shift].c1;
                    node1 = shift[i_shift].node1;

                    loop_dim{

                        x_cal[i_dim] = cal_coord[c1][i_dim];    // real-world coord.
                    }
                }

                // find nearest c0 cell, event. update c0
                {
                    min_dist = cell2point_distance(rcfd, i_layer, c0, x_cal);

                    min_dist_id = c0;

                    loop_nb_cells(c0){

                        dist = cell2point_distance(rcfd, i_layer, _C.nb_cell[c0][i_nb], x_cal);

                        if(dist < min_dist){

                            min_dist = dist;

                            min_dist_id = _C.nb_cell[c0][i_nb];
                        }
                    }

                    // if interior cell, adapt c0
                    if(min_dist_id < _Cell_Dict.number_of_int_cells){

                        c0 = min_dist_id;

                        shift[i_shift].c0 = min_dist_id;
                    }
                }

                // Cartesian grid version: find most aligned c0_1, .., c0_3 cells
                {
                    c0_nb0 = -1; c0_nb1 = -1; c0_nb2 = -1;

                    c0_nb0_w0 = -1.0; c0_nb1_w0 = -1.0; c0_nb2_w0 = -1.0;

                    loop_dim{

                        vec_c0_cal[i_dim] = x_cal[i_dim] - _C.x[c0][i_dim];
                    }

                    loop_nb_cells(c0){

                        c0_nb = _C.nb_cell[c0][i_nb];

                        loop_dim{

                            vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];

                            if(fabs(vec_c0_nb[i_dim]) < _calibration_small_value) vec_c0_nb[i_dim] = 0.0;
                        }

                        vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                        if(vec_align > 0.0){

                            // x-aligned c0_nb0
                            {
                                vec_xyz[0] = vec_c0_cal[0]; vec_xyz[1] = 0.0; vec_xyz[2] = 0.0;

                                vec_align = vector_alignment(vec_c0_nb, vec_xyz);

                                if(vec_align > 0.0){

                                    c0_nb0 = c0_nb;

                                    c0_nb0_w0 = fabs(vec_c0_cal[0]) / vector_magnitude(vec_c0_nb);
                                }
                            }

                            // y-aligned c0_nb1
                            {
                                vec_xyz[0] = 0.0; vec_xyz[1] = vec_c0_cal[1]; vec_xyz[2] = 0.0;

                                vec_align = vector_alignment(vec_c0_nb, vec_xyz);

                                if(vec_align > 0.0){

                                    c0_nb1 = c0_nb;

                                    c0_nb1_w0 = fabs(vec_c0_cal[1]) / vector_magnitude(vec_c0_nb);
                                }
                            }

                            // z-aligned c0_nb2
                            {
                                vec_xyz[0] = 0.0; vec_xyz[1] = 0.0; vec_xyz[2] = vec_c0_cal[2];

                                vec_align = vector_alignment(vec_c0_nb, vec_xyz);

                                if(vec_align > 0.0){

                                    c0_nb2 = c0_nb;

                                    c0_nb2_w0 = fabs(vec_c0_cal[2]) / vector_magnitude(vec_c0_nb);
                                }
                            }
                        }
                    }

                    c0_w0 = 1.0 - (c0_nb0_w0 + c0_nb1_w0 +c0_nb2_w0);
                }

                // event. add new C2Cs
                {
                    if((c0_nb0 > -1) && (c0_nb1 > -1) && (c0_nb2 > -1)){

                        if((c0_nb0_w0 > 0.0) && (c0_nb1_w0 > 0.0) && (c0_nb2_w0 > 0.0)){

                            if((number_of_shifts + i_shift_new + 3) < rcfd->Tracer->number_of_shifts[i_phase]){

                                shift[i_shift].w0 = w0 * c0_w0;     // w0 could be negative ...

                                shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb0;
                                shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb0_w0;
                                shift[(number_of_shifts + i_shift_new)].node0 = node0;
                                shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                                shift[(number_of_shifts + i_shift_new)].node1 = node1;

                                i_shift_new ++;

                                shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb1;
                                shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb1_w0;
                                shift[(number_of_shifts + i_shift_new)].node0 = node0;
                                shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                                shift[(number_of_shifts + i_shift_new)].node1 = node1;

                                i_shift_new ++;

                                shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb2;
                                shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb2_w0;
                                shift[(number_of_shifts + i_shift_new)].node0 = node0;
                                shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                                shift[(number_of_shifts + i_shift_new)].node1 = node1;

                                i_shift_new ++;
                            }
                            else{

                                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_WARNING, "\n... calibrate_C2Cs[%d]: could not add new shifts (list is full) ...\n", myid);

                                return i_shift_new;
                            }
                        }
                        else{

                            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs[%d]: could not find weights for c0 = %d shifts ...\n", myid, c0);
                        }
                    }
                    else{

                        rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs[%d]: could not find neighbors for c0 = %d shifts ...\n", myid, c0);
                    }
                }

            }

            return i_shift_new;
        }

        case _calibration_arbitrary_cell_format:    // OLD
        {

            i_shift_new = 0;

            for(i_shift = 0; i_shift < number_of_shifts; i_shift++){

                // set loop vars
                {
                    c0 =    shift[i_shift].c0;
                    node0 = shift[i_shift].node0;
                    w0 =    shift[i_shift].w0;
                    c1 =    shift[i_shift].c1;
                    node1 = shift[i_shift].node1;

                    loop_dim{

                        x_cal[i_dim] = cal_coord[c1][i_dim];    // real-world coord.
                    }

                    success_nb0 = 0;
                    success_nb1 = 0;
                    success_nb2 = 0;
                }

                // find nearest c0 cell, event. update c0
                {
                    min_dist = cell2point_distance(rcfd, i_layer, c0, x_cal);

                    min_dist_id = c0;

                    c0_old = -1;

                    while(c0 != c0_old){

                        c0_old = c0;

                        loop_nnb_cells(c0){

                            dist = cell2point_distance(rcfd, i_layer, _C.nb_cell[c0][i_nnb], x_cal);

                            if(dist < min_dist){

                                min_dist = dist;

                                min_dist_id = _C.nb_cell[c0][i_nnb];
                            }
                        }

                        // if interior cell, adapt c0
                        if(min_dist_id < _Cell_Dict.number_of_int_cells){

                            c0 = min_dist_id;

                            shift[i_shift].c0 = min_dist_id;
                        }
                    }

                    // vec x_c0 to x_cal
                    loop_dim{

                        vec_c0_cal[i_dim] = x_cal[i_dim] - _C.x[c0][i_dim];
                    }

                }

                // find most aligned c0_nb0 cell
                {
                    c0_nb0 = -1;

                    max_vec_align = 0.0;

                    i_aligned = 0;

                    loop_nnb_cells(c0){

                        c0_nb = _C.nnb_cell[c0][i_nnb];

                        loop_dim{

                            vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                        }

                        vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                        if(vec_align > 0.0) i_aligned ++;

                        if(vec_align > max_vec_align){

                            max_vec_align = vec_align;

                            c0_nb0 = c0_nb;
                        }
                    }

                    if(c0_nb0 > -1){

                        loop_dim{

                            vec_c0_nb0[i_dim] = _C.x[c0_nb0][i_dim] - _C.x[c0][i_dim];

                            if(fabs(vec_c0_nb0[i_dim]) < _calibration_small_value) vec_c0_nb0[i_dim] = 0.0;

                            success_nb0 = 1;
                        }

                    }
                    else

                        rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs: c0 = %d doesn't have an aligned neighbour ...\n", c0);
                }

                // find most ortogonal c0_nb1 cell
                if(success_nb0){

                    max_ortho = 0.0;

                    c0_nb1 = -1;

                    loop_nnb_cells(c0){

                        c0_nb = _C.nnb_cell[c0][i_nnb];

                        if(c0_nb != c0_nb0){

                            loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                            }

                            vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                            vector_cross_product(vec_c0_nb0, vec_c0_nb, vec_cross);

                            vec_cross_mag = vector_magnitude(vec_cross);

                            if((vec_align > 0.0) && (vec_cross_mag > max_ortho)){

                                max_ortho = vec_cross_mag;

                                c0_nb1 = c0_nb;
                            }
                        }
                    }

                    if(c0_nb1 > -1){

                        loop_dim{

                            vec_c0_nb1[i_dim] = _C.x[c0_nb1][i_dim] - _C.x[c0][i_dim];

                            if(fabs(vec_c0_nb1[i_dim]) < _calibration_small_value) vec_c0_nb1[i_dim] = 0.0;

                            success_nb1 = 1;
                        }
                    }
                    else

                        rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs: c0 = %d doesn't have an c0_nb1 neighbour ...\n", c0);
                }

                // find most ortogonal c0_nb2 cell
                if(success_nb1){

                    max_ortho = 0.0;

                    c0_nb2 = -1;

                    loop_nnb_cells(c0){

                        c0_nb = _C.nnb_cell[c0][i_nnb];

                        if((c0_nb != c0_nb0) && (c0_nb != c0_nb1)){

                            loop_dim{

                                vec_c0_nb[i_dim] = _C.x[c0_nb][i_dim] - _C.x[c0][i_dim];
                            }

                            vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                            vector_cross_product(vec_c0_nb0, vec_c0_nb1, vec_cross);

                            vec_align_cross = fabs(vector_alignment(vec_c0_nb, vec_cross));

                            if((vec_align > 0.0) && (vec_align_cross > max_ortho)){

                                max_ortho = vec_align_cross;

                                c0_nb2 = c0_nb;
                            }
                        }
                    }

                    if(c0_nb2 > -1){

                        loop_dim{

                            vec_c0_nb2[i_dim] = _C.x[c0_nb2][i_dim] - _C.x[c0][i_dim];

                            if(fabs(vec_c0_nb2[i_dim]) < _calibration_small_value) vec_c0_nb2[i_dim] = 0.0;

                            success_nb2 = 1;
                        }
                    }
                    else

                        rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs: c0 = %d doesn't have an c0_nb2 neighbour ...\n", c0);
                }

                // calculate c0_nb_weights and add define new C2Cs
                if(success_nb2){

                    // allocate and init M, M_inv
                    {
                        M = (double**)malloc(3 * sizeof(double*));
                        M_inv = (double**)malloc(3 * sizeof(double*));

                        loop_dim{

                            M[i_dim] = (double*)malloc(3 * sizeof(double));
                            M_inv[i_dim] = (double*)malloc(3 * sizeof(double));

                            M[i_dim][0] = 0.0;
                            M[i_dim][1] = 0.0;
                            M[i_dim][2] = 0.0;

                            M_inv[i_dim][0] = 0.0;
                            M_inv[i_dim][1] = 0.0;
                            M_inv[i_dim][2] = 0.0;
                        }
                    }

                    // calculate individual weights
                    {
                        M[0][0] = vec_c0_nb0[0]; M[0][1] = vec_c0_nb1[0]; M[0][2] = vec_c0_nb2[0];
                        M[1][0] = vec_c0_nb0[1]; M[1][1] = vec_c0_nb1[1]; M[1][2] = vec_c0_nb2[1];
                        M[2][0] = vec_c0_nb0[2]; M[2][1] = vec_c0_nb1[2]; M[2][2] = vec_c0_nb2[2];

                        det = inverse_3x3(M, M_inv);

                        if (det != 0.0){

                            c0_nb0_w0 = M_inv[0][0]*vec_c0_cal[0] + M_inv[0][1]*vec_c0_cal[1] + M_inv[0][2]*vec_c0_cal[2];
                            c0_nb1_w0 = M_inv[1][0]*vec_c0_cal[0] + M_inv[1][1]*vec_c0_cal[1] + M_inv[1][2]*vec_c0_cal[2];
                            c0_nb2_w0 = M_inv[2][0]*vec_c0_cal[0] + M_inv[2][1]*vec_c0_cal[1] + M_inv[2][2]*vec_c0_cal[2];

                            c0_w0 = 1.0 - (c0_nb0_w0 + c0_nb1_w0 +c0_nb2_w0);
                        }
                        else{

                            c0_nb0_w0 = -1.0;
                            c0_nb1_w0 = -1.0;
                            c0_nb2_w0 = -1.0;

                            c0_w0 = -1.0;
                        }

                    }

                    // free M, M_inv
                    {
                        loop_dim{

                            free(M[i_dim]);

                            free(M_inv[i_dim]);
                        }

                        free(M);

                        free(M_inv);
                    }

                }

                // event. add new C2Cs
                {

                    if(success_nb2){

                        if((c0_w0 < 0.0)||(c0_nb0_w0 < 0.0)||(c0_nb1_w0 < 0.0)||(c0_nb2_w0 < 0.0)) i_neg++;

                        if(det != 0.0){

                            if((number_of_shifts + i_shift_new + 3) < rcfd->Tracer->number_of_shifts[i_phase]){

                                if(c0_w0 < 0.0) c0_w0 = 0.0;

                                shift[i_shift].w0 = w0 * c0_w0;

                                if(c0_nb0_w0 > 0.0){

                                    shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb0;
                                    shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb0_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0 = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                                    shift[(number_of_shifts + i_shift_new)].node1 = node1;

                                    i_shift_new ++;
                                }

                                if(c0_nb1_w0 > 0.0){

                                    shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb1;
                                    shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb1_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0 = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                                    shift[(number_of_shifts + i_shift_new)].node1 = node1;

                                    i_shift_new ++;
                                }

                                if(c0_nb2_w0 > 0.0){

                                    shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb2;
                                    shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb2_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0 = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                                    shift[(number_of_shifts + i_shift_new)].node1 = node1;

                                    i_shift_new ++;
                                }
                            }
                            else{

                                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_WARNING, "\n... calibrate_C2Cs[%d]: could not add new shifts (list is full) ...\n", myid);

                                return i_shift_new;
                            }
                        }
                        else{

                            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs[%d]: could not find weights for c0 = %d shifts ...\n", myid, c0);
                        }
                    }

                    else if (success_nb0){

                        // calc weights by averaging distances
                        {
                            dist0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

                            dist1 = cell2point_distance(rcfd, i_layer, c0_nb0, x_cal);

                            if((dist0 + dist1) > _calibration_small_value){

                                c0_w0 = dist1 / (dist0 + dist1);

                                c0_nb0_w0 = dist0 / (dist0 + dist1);
                            }
                            else{

                                c0_w0 = 1.0;

                                c0_nb0_w0 = 0.0;
                            }
                        }

                        // add new shift
                        {
                            if((c0_w0 < 0.0)||(c0_nb0_w0 < 0.0)) i_neg++;

                            if((number_of_shifts + i_shift_new + 1) < rcfd->Tracer->number_of_shifts[i_phase]){

                                if(c0_nb0_w0 > 0.0){

                                    shift[i_shift].w0 = w0 * c0_w0;

                                    shift[(number_of_shifts + i_shift_new)].c0 =    c0_nb0;
                                    shift[(number_of_shifts + i_shift_new)].w0 =    w0 * c0_nb0_w0;
                                    shift[(number_of_shifts + i_shift_new)].node0 = node0;
                                    shift[(number_of_shifts + i_shift_new)].c1 =    c1;
                                    shift[(number_of_shifts + i_shift_new)].node1 = node1;

                                    i_shift_new ++;
                                }
                            }
                            else{

                                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_WARNING, "\n... calibrate_C2Cs[%d]: could not add new shifts (list is full) ...\n", myid);

                                return i_shift_new;
                            }
                        }
                    }

                    else{

                        rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs[%d]: could not find any neighbors for c0 = %d shifts ...\n", myid, c0);
                    }
                }

            }

Message("\nDEBUG[%d] i_neg %d", myid, i_neg);

            return i_shift_new;
        }

        case _calibration_weighted_distances_format:
        {
#if 0
                        // loop over aligned nb cells and generate new C2Cs with averaged weights
                        if(0==1){

                            loop_dim{

                                vec_c0_cal[i_dim] = x_cal[i_dim] - _C.x[c0][i_dim];
                            }

                            dist_c0_nbs = (double*)malloc(_C.number_of_nb_cells[c0] * sizeof(double));

                            w_c0_nbs = (double*)malloc(_C.number_of_nb_cells[c0] * sizeof(double));

                            c0_nbs = (int*)malloc(_C.number_of_nb_cells[c0] * sizeof(int));

                            loop_nb_cells(c0){

                                dist_c0_nbs[i_nb] = -1.0;

                                w_c0_nbs[i_nb] = -1.0;

                                c0_nbs[i_nb] = -1;
                            }

                            dist_c0 = cell2point_distance(rcfd, i_layer, c0, x_cal);

                            w_c0 = 1.0;

                            if(dist_c0 > 0.0){

                                // alloc weigh_ratio, c0_nbs based on number_of_nb_cells

                                sum_of_weights = 1.0 / dist_c0;

                                loop_nb_cells(c0){

                                    c0_nbs[i_nb] = _C.nb_cell[c0][i_nb];

                                    loop_dim{

                                        vec_c0_nb[i_dim] = _C.x[c0_nbs[i_nb]][i_dim] - _C.x[c0][i_dim];
                                    }

                                    vec_align =  vector_alignment(vec_c0_cal, vec_c0_nb);

                                    if(vec_align > 0.0){

                                        dist_c0_nbs[i_nb] = cell2point_distance(rcfd, i_layer, c0_nbs[i_nb], x_cal);

                                        if(dist_c0_nbs[i_nb] > 0.0) sum_of_weights += 1.0 / dist_c0_nbs[i_nb];

                                        _C.user[c1][19] += 1.0;
                                    }
                                }

                                w_c0 = (1.0 / dist_c0) / sum_of_weights;

                                loop_nb_cells(c0){

                                    if(dist_c0_nbs[i_nb] > 0.0) w_c0_nbs[i_nb] = (1.0 / dist_c0_nbs[i_nb]) / sum_of_weights;
                                }
                            }

                            // adapt existing tracer and add new one
                            if(1 == 1){

                                // change existing tracer
                                {
                                    rcfd->Tracer->shifts[i_phase][i_tracer].w0 = w0 * w_c0;
                                }

                                // add new tracers
                                loop_nb_cells(c0){

                                    if((c0_nbs[i_nb] > -1) && (w_c0_nbs[i_nb] > 0.0)){

                                        i_tracer_new = rcfd->Tracer->monitor_counter[i_phase];

                                        rcfd->Tracer->shifts[i_phase][i_tracer_new].c0 = c0_nbs[i_nb];
                                        rcfd->Tracer->shifts[i_phase][i_tracer_new].w0 = w0 * w_c0_nbs[i_nb];
                                        rcfd->Tracer->shifts[i_phase][i_tracer_new].node0 = node0;
                                        rcfd->Tracer->shifts[i_phase][i_tracer_new].c1 = c1;
                                        rcfd->Tracer->shifts[i_phase][i_tracer_new].node1 = node1;

                                        rcfd->Tracer->monitor_counter[i_phase] ++;
                                    }
                                }
                            }

                            free(c0_nbs);

                            free(w_c0_nbs);

                            free(dist_c0_nbs);

                        }

#endif
        }
    }

    return 0;

#else

    return 0;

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

    if((rcfd->Tracer->ready2write == 1) && (Tracer_Database_not_full) && (_tracer_reverse_direction_on)){

#if 1   /* local vars */

        int     i_phase, i_tracer, i_tracer_rev, i_node, i_C2C, i_tmp;

        int     c0, c1, node0, node1, index_in_global_list, index_in_list;

        int     number_of_internal_stuck_C2Cs, number_of_internal_cross_cell_C2Cs, number_of_external_C2Cs, total_number_of_external_C2Cs = 0;

        int     *number_of_external_C2Cs_per_node = NULL, *list_of_int = NULL;

        //double  w0;

        C2C_shift_type  *global_external_C2Cs = NULL, *reverted_external_C2Cs = NULL;


#endif

        loop_phases{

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

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_calibrate_C2Cs)
/*************************************************************************************/
{
#if RP_NODE

    /* known limitations:

        ->  single phase
        ->  single layer
        ->  prune small weighted shifts
    */

#if 1   // local vars

    int     i_dim, i_cell, i_layer, i_phase, i_tracer, i_fluent_cell, i_thread;

    int     i_user, i_UDMI, i_per_node_shift, i_shift, i_shift_new, i_inter_node_shift, i_node;

    int     tracers_are_ready, node0, node1, c0, c1;

    int     number_of_shifts_wo_calibration, number_of_per_node_shifts, number_of_inter_node_shifts;

    int     index_in_global_list, number_of_inter_node_shifts_global, number_of_new_shifts;

    int     *list_of_int = NULL, *number_of_shifts_from_node = NULL;

    double  total_error, total_volume, w0, data0, x_new[3];

    double  *list_of_double = NULL, *list_of_w0 = NULL;

    double  **inter_node_cal_coords = NULL, **inter_node_cal_coords_global = NULL, **cal_coord = NULL;

    Domain  *d = Get_Domain(1);

    Thread  *t;

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    C2C_shift_type  *per_node_shift = NULL, *inter_node_shift = NULL, *inter_node_shift_global = NULL;

#endif

    tracers_are_ready = PRF_GIHIGH1(rcfd->Tracer->ready2write);

    i_layer = 0;

    i_phase = 0;

    if(tracers_are_ready){

        // propagate information to get first displacement pattern (only seriell)
        {
            // init user fields
            {
                loop_cells{

                    loop_dim{

                        _C.user[i_cell][(u_c2c0_x + i_dim)] = 0.0;
                    }

                    _C.weight_after_shift[i_cell] = 0.0;
                }
            }

            // loop C2Cs and set displacement field
            {
                for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                    node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                    node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                    if(node0 == node1){

                        loop_dim{

                            c0 = rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                            w0 = rcfd->Tracer->shifts[i_phase][i_tracer].w0;
                            c1 = rcfd->Tracer->shifts[i_phase][i_tracer].c1;

                            data0 = (_C.x[c0][i_dim] - _C.x_min_global[i_dim]) / (_C.x_max_global[i_dim] -_C.x_min_global[i_dim]);

                            _C.user[c1][(u_c2c0_x + i_dim)] =

                                (w0 * data0 + _C.weight_after_shift[c1] * _C.user[c1][(u_c2c0_x + i_dim)])/

                                (w0 +  _C.weight_after_shift[c1]);
                        }

                        _C.weight_after_shift[c1] += w0;
                    }
                }
            }

            // analyze global error, set new displacement field
            {
                total_volume = 0.0;
                total_error =  0.0;

                loop_int_cells{

                    total_volume += _C.volume[i_cell];

                    loop_dim{

                        if(_C.weight_after_shift[i_cell] > 0.0){

                            total_error += fabs(_C.volume[i_cell] * (_C.user[i_cell][(u_cal_x + i_dim)] - _C.user[i_cell][(u_c2c0_x + i_dim)]));
                        }

                        x_new[i_dim] = _C.user[i_cell][(u_c2c0_x + i_dim)] *

                            (_C.x_max_global[i_dim] - _C.x_min_global[i_dim]) + _C.x_min_global[i_dim];    // real-world coord.

                        if(_C.weight_after_shift[i_cell] > 0.0){

                            _C.user[i_cell][(u_c2c0_dx + i_dim)] =  _C.x[i_cell][i_dim] - x_new[i_dim];
                        }
                    }
                }

                total_volume = PRF_GRSUM1(total_volume);
                total_error =  PRF_GRSUM1(total_error);

                if(total_volume > 0.0) total_error /= total_volume;
            }

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs: w/o calibration global error: %e (m/m3) ...\n", total_error);
        }

        // create new c2c shifts by calibration
        {
            number_of_shifts_wo_calibration = rcfd->Tracer->monitor_counter[i_phase];

            cal_coord = (double**)malloc(_Cell_Dict.number_of_cells * sizeof(double*));

            loop_cells{

                cal_coord[i_cell] = (double*)malloc(3 * sizeof(double));

                loop_dim{

                    cal_coord[i_cell][i_dim] = 0.0;
                }
            }

            // consider per_node tracers (seriell)
            {
                // collect per_node_shifts, cal_coord
                {
                    per_node_shift = (C2C_shift_type*)malloc(rcfd->Tracer->number_of_shifts[i_phase] * sizeof(C2C_shift_type));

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

                            loop_dim{

                                cal_coord[c1][i_dim] = _C.user[c1][(u_cal_x + i_dim)] *

                                    (_C.x_max_global[i_dim] - _C.x_min_global[i_dim]) + _C.x_min_global[i_dim];    // real-world coord.
                            }

                            i_per_node_shift++;
                        }
                    }

                    number_of_per_node_shifts = i_per_node_shift;
                }

                // add new tracers by calibration
                {
                    number_of_new_shifts = calibrate_shifts(rcfd, per_node_shift, number_of_per_node_shifts, cal_coord,

                        i_layer, i_phase, _calibration_format);

                    Message("\n... calibrate_C2Cs[%d]: added %d new shifts ...\n", myid, number_of_new_shifts);

                    number_of_per_node_shifts += number_of_new_shifts;
                }

            }

            // consider inter_node tracers
            {

                // allocate and collect inter_node_shifts, inter_node_cal_coords
                {
                    inter_node_shift = (C2C_shift_type*)malloc(rcfd->Tracer->number_of_shifts[i_phase] * sizeof(C2C_shift_type));

                    inter_node_cal_coords = (double**)malloc(rcfd->Tracer->number_of_shifts[i_phase] * sizeof(double*));

                    for(i_shift = 0; i_shift < rcfd->Tracer->number_of_shifts[i_phase]; i_shift++){

                        inter_node_cal_coords[i_shift] = (double*)malloc(3 * sizeof(double));

                        loop_dim{

                            inter_node_cal_coords[i_shift][i_dim] = 0.0;
                        }
                    }

                    i_inter_node_shift = 0;

                    for(i_shift = 0; i_shift < number_of_shifts_wo_calibration; i_shift++){

                        node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                        node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                        if(node0 != node1){

                            inter_node_shift[i_inter_node_shift].c0 =    rcfd->Tracer->shifts[i_phase][i_shift].c0;
                            inter_node_shift[i_inter_node_shift].w0 =    rcfd->Tracer->shifts[i_phase][i_shift].w0;
                            inter_node_shift[i_inter_node_shift].node0 = rcfd->Tracer->shifts[i_phase][i_shift].node0;
                            inter_node_shift[i_inter_node_shift].c1 =    rcfd->Tracer->shifts[i_phase][i_shift].c1;
                            inter_node_shift[i_inter_node_shift].node1 = rcfd->Tracer->shifts[i_phase][i_shift].node1;

                            c1 = inter_node_shift[i_inter_node_shift].c1;

                            loop_dim{

                                inter_node_cal_coords[i_inter_node_shift][i_dim] = _C.user[c1][(u_cal_x + i_dim)] *

                                    (_C.x_max_global[i_dim] - _C.x_min_global[i_dim]) + _C.x_min_global[i_dim];    // real-world coord.
                            }

                            i_inter_node_shift++;

                        }
                    }

                    number_of_inter_node_shifts = i_inter_node_shift;
                }

                // nodes send cross-part tracers to node-0
                if(myid > 0){

                    PRF_CSEND_INT(node_zero, &number_of_inter_node_shifts, 1, myid);

                    list_of_int = (int*)malloc(4 * number_of_inter_node_shifts * sizeof(int));

                    list_of_double = (double*)malloc(3 * number_of_inter_node_shifts * sizeof(double));

                    list_of_w0 = (double*)malloc(number_of_inter_node_shifts * sizeof(double));

                    for(i_shift = 0; i_shift < number_of_inter_node_shifts; i_shift++){

                        list_of_int[(4* i_shift + 0)] = inter_node_shift[i_shift].c0;
                        list_of_int[(4* i_shift + 1)] = inter_node_shift[i_shift].node0;
                        list_of_int[(4* i_shift + 2)] = inter_node_shift[i_shift].c1;
                        list_of_int[(4* i_shift + 3)] = inter_node_shift[i_shift].node1;

                        loop_dim{

                            list_of_double[(3* i_shift + i_dim)] = inter_node_cal_coords[i_shift][i_dim];
                        }

                        list_of_w0[i_shift] = inter_node_shift[i_shift].w0;
                    }

                    PRF_CSEND_INT(node_zero, list_of_int, 4 * number_of_inter_node_shifts, myid);

                    PRF_CSEND_REAL(node_zero, list_of_double, 3 * number_of_inter_node_shifts, myid);

                    PRF_CSEND_REAL(node_zero, list_of_w0, number_of_inter_node_shifts, myid);

                    free(list_of_int);

                    free(list_of_double);

                    free(list_of_w0);
                }

                // node-0 receives shifts and collects them into global list
                if(myid == 0){

                    // allocate global lists
                    {
                        inter_node_shift_global = (C2C_shift_type*)malloc(rcfd->Tracer->number_of_shifts[i_phase] * sizeof(C2C_shift_type));

                        inter_node_cal_coords_global = (double**)malloc(rcfd->Tracer->number_of_shifts[i_phase] * sizeof(double*));

                        for(i_shift = 0; i_shift < rcfd->Tracer->number_of_shifts[i_phase]; i_shift++){

                            inter_node_cal_coords_global[i_shift] = (double*)malloc(3 * sizeof(double));

                            loop_dim{

                                inter_node_cal_coords_global[i_shift][i_dim] = 0.0;
                            }
                        }

                        number_of_shifts_from_node = (int*)malloc((node_last + 1) * sizeof(int));
                    }

                    // fill node-0 shifts into global list
                    {
                        for(i_shift = 0; i_shift < number_of_inter_node_shifts; i_shift++){

                            inter_node_shift_global[i_shift].c0 =    inter_node_shift[i_shift].c0;
                            inter_node_shift_global[i_shift].node0 = inter_node_shift[i_shift].node0;
                            inter_node_shift_global[i_shift].c1 =    inter_node_shift[i_shift].c1;
                            inter_node_shift_global[i_shift].node1 = inter_node_shift[i_shift].node1;

                            loop_dim{

                                inter_node_cal_coords_global[i_shift][i_dim] = inter_node_cal_coords[i_shift][i_dim];
                            }
                        }

                        index_in_global_list = number_of_inter_node_shifts;
                    }

                    // loop nodes and receive shifts
                    for(i_node = 1; i_node < (node_last + 1); i_node++){

                        PRF_CRECV_INT(i_node, &number_of_shifts_from_node[i_node], 1, i_node);

                        list_of_int = (int*)malloc(4 * number_of_shifts_from_node[i_node] * sizeof(int));

                        PRF_CRECV_INT(i_node, list_of_int, 4 * number_of_shifts_from_node[i_node], i_node);

                        list_of_double = (double*)malloc(3 * number_of_shifts_from_node[i_node] * sizeof(double));

                        PRF_CRECV_REAL(i_node, list_of_double, 3 * number_of_shifts_from_node[i_node], i_node);

                        list_of_w0 = (double*)malloc(number_of_shifts_from_node[i_node] * sizeof(double));

                        PRF_CRECV_REAL(i_node, list_of_w0, number_of_shifts_from_node[i_node], i_node);

                        for(i_shift = 0; i_shift < number_of_shifts_from_node[i_node]; i_shift++){

                            inter_node_shift_global[index_in_global_list].c0 =     list_of_int[(4* i_shift + 0)];
                            inter_node_shift_global[index_in_global_list].node0 =  list_of_int[(4* i_shift + 1)];
                            inter_node_shift_global[index_in_global_list].c1 =     list_of_int[(4* i_shift + 2)];
                            inter_node_shift_global[index_in_global_list].node1 =  list_of_int[(4* i_shift + 3)];

                            loop_dim{

                                inter_node_cal_coords_global[index_in_global_list][i_dim] = list_of_double[(3* i_shift + i_dim)];
                            }

                            inter_node_shift_global[index_in_global_list].w0 =     list_of_w0[i_shift];

                            index_in_global_list++;
                        }

                        free(list_of_int);

                        free(list_of_double);

                        free(list_of_w0);
                    }

                    number_of_inter_node_shifts_global = index_in_global_list;
                }

                // node-0 sends calibration requests to sending nodes
                if(myid == 0){

                    for(i_node = 0; i_node < (node_last + 1); i_node++){

                        number_of_shifts_from_node[i_node] = 0;
                    }

                    for(i_node = 0; i_node < (node_last + 1); i_node++){

                        for(i_shift = 0; i_shift < number_of_inter_node_shifts_global; i_shift++){

                            if(inter_node_shift_global[i_shift].node0 == i_node) number_of_shifts_from_node[i_node]++;
                        }
                    }

                    number_of_inter_node_shifts = number_of_shifts_from_node[0];

                    // generate new node-0 shifts
                    {
                        i_shift_new = 0;

                        for(i_shift = 0; i_shift < number_of_inter_node_shifts_global; i_shift++){

                            if(inter_node_shift_global[i_shift].node0 == 0){

                                inter_node_shift[i_shift_new].c0 =    inter_node_shift_global[i_shift].c0;
                                inter_node_shift[i_shift_new].node0 = inter_node_shift_global[i_shift].node0;
                                inter_node_shift[i_shift_new].w0 =    inter_node_shift_global[i_shift].w0;
                                inter_node_shift[i_shift_new].c1 =    inter_node_shift_global[i_shift].c1;
                                inter_node_shift[i_shift_new].node1 = inter_node_shift_global[i_shift].node1;

                                loop_dim{

                                    inter_node_cal_coords[i_shift_new][i_dim] = inter_node_cal_coords_global[i_shift][i_dim];
                                }

                                i_shift_new ++;
                            }
                        }

                    }

                    // generate new node>0 shifts and send them
                    {
                        for(i_node = 1; i_node < (node_last + 1); i_node++){

                            PRF_CSEND_INT(i_node, &number_of_shifts_from_node[i_node], 1, myid);

                            list_of_int = (int*)malloc(4 * number_of_shifts_from_node[i_node] * sizeof(int));

                            list_of_double = (double*)malloc(3 * number_of_shifts_from_node[i_node] * sizeof(double));

                            list_of_w0 = (double*)malloc(number_of_shifts_from_node[i_node] * sizeof(double));

                            i_shift_new = 0;

                            for(i_shift = 0; i_shift < number_of_inter_node_shifts_global; i_shift++){

                                if(inter_node_shift_global[i_shift].node0 == i_node){

                                    list_of_int[(4 * i_shift_new + 0)] = inter_node_shift_global[i_shift].c0;
                                    list_of_int[(4 * i_shift_new + 1)] = inter_node_shift_global[i_shift].node0;
                                    list_of_int[(4 * i_shift_new + 2)] = inter_node_shift_global[i_shift].c1;
                                    list_of_int[(4 * i_shift_new + 3)] = inter_node_shift_global[i_shift].node1;

                                    loop_dim{

                                        list_of_double[(3 * i_shift_new + i_dim)] = inter_node_cal_coords_global[i_shift][i_dim];
                                    }

                                    i_shift_new ++;
                                }
                            }

                            PRF_CSEND_INT(i_node, list_of_int, 4 * number_of_shifts_from_node[i_node], myid);

                            PRF_CSEND_REAL(i_node, list_of_double, 3 * number_of_shifts_from_node[i_node], myid);

                            PRF_CSEND_REAL(i_node, list_of_w0, number_of_shifts_from_node[i_node], myid);

                            free(list_of_int);

                            free(list_of_double);

                            free(list_of_w0);
                        }
                    }

                }

                // nodes receive calibration requests
                if(myid > 0){

                    PRF_CRECV_INT(node_zero, &number_of_inter_node_shifts, 1, node_zero);

                    list_of_int = (int*)malloc(4 * number_of_inter_node_shifts * sizeof(int));

                    list_of_double = (double*)malloc(3 * number_of_inter_node_shifts * sizeof(double));

                    list_of_w0 = (double*)malloc(number_of_inter_node_shifts * sizeof(double));

                    PRF_CRECV_INT(node_zero, list_of_int, 4 * number_of_inter_node_shifts, node_zero);

                    PRF_CRECV_REAL(node_zero, list_of_double, 3 * number_of_inter_node_shifts, node_zero);

                    PRF_CRECV_REAL(node_zero, list_of_w0, number_of_inter_node_shifts, node_zero);

                    for(i_shift = 0; i_shift < number_of_inter_node_shifts; i_shift++){

                        inter_node_shift[i_shift].c0 =     list_of_int[(4* i_shift + 0)];
                        inter_node_shift[i_shift].node0 =  list_of_int[(4* i_shift + 1)];
                        inter_node_shift[i_shift].c1 =     list_of_int[(4* i_shift + 2)];
                        inter_node_shift[i_shift].node1 =  list_of_int[(4* i_shift + 3)];

                        loop_dim{

                            inter_node_cal_coords[i_shift][i_dim] = list_of_double[(3* i_shift + i_dim)];
                        }

                        inter_node_shift[i_shift].w0 =     list_of_w0[i_shift];
                    }

                    free(list_of_int);

                    free(list_of_double);

                    free(list_of_w0);
                }

                // all nodes produce new shifts
                {
                    for(i_shift = 0; i_shift < number_of_inter_node_shifts; i_shift++){

                        c1 =    inter_node_shift[i_shift].c1;

                        loop_dim{

                            cal_coord[c1][i_dim] = inter_node_cal_coords[i_shift][i_dim];    // real-world coord.
                        }
                    }

                    number_of_new_shifts = calibrate_shifts(rcfd, inter_node_shift, number_of_inter_node_shifts, cal_coord,

                        i_layer, i_phase, _calibration_format);

                    Message("\n... calibrate_C2Cs[%d]: added %d new shifts in parallel ...\n", myid, number_of_new_shifts);

                    number_of_inter_node_shifts += number_of_new_shifts;
                }

                // nodes send new shifts to node-0
                if(myid > 0){

                    PRF_CSEND_INT(node_zero, &number_of_inter_node_shifts, 1, myid);

                    list_of_int = (int*)malloc(4 * number_of_inter_node_shifts * sizeof(int));

                    list_of_w0 = (double*)malloc(number_of_inter_node_shifts * sizeof(double));

                    for(i_shift = 0; i_shift < number_of_inter_node_shifts; i_shift++){

                        list_of_int[(4 * i_shift + 0)] = inter_node_shift[i_shift].c0;
                        list_of_int[(4 * i_shift + 1)] = inter_node_shift[i_shift].node0;
                        list_of_int[(4 * i_shift + 2)] = inter_node_shift[i_shift].c1;
                        list_of_int[(4 * i_shift + 3)] = inter_node_shift[i_shift].node1;

                        list_of_w0[i_shift] = inter_node_shift[i_shift].w0;
                    }

                    PRF_CSEND_INT(node_zero, list_of_int, 4 * number_of_inter_node_shifts, myid);

                    PRF_CSEND_REAL(node_zero, list_of_w0, number_of_inter_node_shifts, myid);

                    free(list_of_int);

                    free(list_of_w0);
                }

                // node-0 receives new shifts and collects them into new global list
                if(myid == 0){

                    // node-0 fills global list
                    for(i_shift = 0; i_shift < number_of_inter_node_shifts; i_shift++){

                        inter_node_shift_global[i_shift].c0    = inter_node_shift[i_shift].c0;
                        inter_node_shift_global[i_shift].node0 = inter_node_shift[i_shift].node0;
                        inter_node_shift_global[i_shift].w0    = inter_node_shift[i_shift].w0;
                        inter_node_shift_global[i_shift].c1    = inter_node_shift[i_shift].c1;
                        inter_node_shift_global[i_shift].node1 = inter_node_shift[i_shift].node1;
                    }

                    index_in_global_list = number_of_inter_node_shifts;

                    // node-0 receives shifts and fills global list
                    for(i_node = 1; i_node < (node_last + 1); i_node++){

                        PRF_CRECV_INT(i_node, &number_of_shifts_from_node[i_node], 1, i_node);

                        list_of_int = (int*)malloc(4 * number_of_shifts_from_node[i_node] * sizeof(int));

                        list_of_w0 = (double*)malloc(number_of_shifts_from_node[i_node] * sizeof(double));

                        PRF_CRECV_INT(i_node, list_of_int, 4 * number_of_shifts_from_node[i_node], i_node);

                        PRF_CRECV_REAL(i_node, list_of_w0, number_of_shifts_from_node[i_node], i_node);

                        for(i_shift = 0; i_shift < number_of_shifts_from_node[i_node]; i_shift++){

                            inter_node_shift_global[index_in_global_list].c0    = list_of_int[(4 * i_shift + 0)];
                            inter_node_shift_global[index_in_global_list].node0 = list_of_int[(4 * i_shift + 1)];
                            inter_node_shift_global[index_in_global_list].c1    = list_of_int[(4 * i_shift + 2)];
                            inter_node_shift_global[index_in_global_list].node1 = list_of_int[(4 * i_shift + 3)];

                            inter_node_shift_global[index_in_global_list].w0    = list_of_w0[i_shift];

                            index_in_global_list++;
                        }

                        free(list_of_int);

                        free(list_of_w0);
                    }

                    number_of_inter_node_shifts_global = index_in_global_list;
                }

                // node-0 sends new shifts to nodes
                if(myid == 0){

                    for(i_node = 0; i_node < (node_last + 1); i_node++){

                        number_of_shifts_from_node[i_node] = 0;
                    }

                    for(i_node = 0; i_node < (node_last + 1); i_node++){

                        for(i_shift = 0; i_shift < number_of_inter_node_shifts_global; i_shift++){

                            if(inter_node_shift_global[i_shift].node1 == i_node) number_of_shifts_from_node[i_node]++;
                        }
                    }

                    number_of_inter_node_shifts = number_of_shifts_from_node[0];

                    // generate new node-0 shifts
                    {
                        i_shift_new = 0;

                        for(i_shift = 0; i_shift < number_of_inter_node_shifts_global; i_shift++){

                            if(inter_node_shift_global[i_shift].node1 == 0){

                                inter_node_shift[i_shift_new].c0 =    inter_node_shift_global[i_shift].c0;
                                inter_node_shift[i_shift_new].node0 = inter_node_shift_global[i_shift].node0;
                                inter_node_shift[i_shift_new].w0 =    inter_node_shift_global[i_shift].w0;
                                inter_node_shift[i_shift_new].c1 =    inter_node_shift_global[i_shift].c1;
                                inter_node_shift[i_shift_new].node1 = inter_node_shift_global[i_shift].node1;

                                i_shift_new ++;
                            }
                        }
                    }

                    // generate new node>0 shifts and send them
                    {
                        for(i_node = 1; i_node < (node_last + 1); i_node++){

                            PRF_CSEND_INT(i_node, &number_of_shifts_from_node[i_node], 1, myid);

                            list_of_int = (int*)malloc(4 * number_of_shifts_from_node[i_node] * sizeof(int));

                            list_of_w0 = (double*)malloc(number_of_shifts_from_node[i_node] * sizeof(double));

                            i_shift_new = 0;

                            for(i_shift = 0; i_shift < number_of_inter_node_shifts_global; i_shift++){

                                if(inter_node_shift_global[i_shift].node1 == i_node){

                                    list_of_int[(4 * i_shift_new + 0)] = inter_node_shift_global[i_shift].c0;
                                    list_of_int[(4 * i_shift_new + 1)] = inter_node_shift_global[i_shift].node0;
                                    list_of_int[(4 * i_shift_new + 2)] = inter_node_shift_global[i_shift].c1;
                                    list_of_int[(4 * i_shift_new + 3)] = inter_node_shift_global[i_shift].node1;

                                    list_of_w0[i_shift_new] = inter_node_shift_global[i_shift].w0;

                                    i_shift_new ++;
                                }
                            }

                            PRF_CSEND_INT(i_node, list_of_int, 4 * number_of_shifts_from_node[i_node], myid);

                            PRF_CSEND_REAL(i_node, list_of_w0, number_of_shifts_from_node[i_node], myid);

                            free(list_of_int);

                            free(list_of_w0);
                        }
                    }

                }

                // nodes receive calibration requests
                if(myid > 0){

                    PRF_CRECV_INT(node_zero, &number_of_inter_node_shifts, 1, node_zero);

                    list_of_int = (int*)malloc(4 * number_of_inter_node_shifts * sizeof(int));

                    list_of_w0 = (double*)malloc(number_of_inter_node_shifts * sizeof(double));

                    PRF_CRECV_INT(node_zero, list_of_int, 4 * number_of_inter_node_shifts, node_zero);

                    PRF_CRECV_REAL(node_zero, list_of_w0, number_of_inter_node_shifts, node_zero);

                    for(i_shift = 0; i_shift < number_of_inter_node_shifts; i_shift++){

                        inter_node_shift[i_shift].c0 =     list_of_int[(4* i_shift + 0)];
                        inter_node_shift[i_shift].node0 =  list_of_int[(4* i_shift + 1)];
                        inter_node_shift[i_shift].c1 =     list_of_int[(4* i_shift + 2)];
                        inter_node_shift[i_shift].node1 =  list_of_int[(4* i_shift + 3)];

                        inter_node_shift[i_shift].w0 =     list_of_w0[i_shift];
                    }

                    free(list_of_int);

                    free(list_of_w0);
                }

            }

            // refill rcfd->Tracer->shifts[i_phase] with per_node_shift and inter_node_shift
            {

                for(i_shift = 0; i_shift < number_of_per_node_shifts; i_shift++){

                    rcfd->Tracer->shifts[i_phase][i_shift].c0 =    per_node_shift[i_shift].c0;
                    rcfd->Tracer->shifts[i_phase][i_shift].node0 = per_node_shift[i_shift].node0;
                    rcfd->Tracer->shifts[i_phase][i_shift].w0 =    per_node_shift[i_shift].w0;
                    rcfd->Tracer->shifts[i_phase][i_shift].c1 =    per_node_shift[i_shift].c1;
                    rcfd->Tracer->shifts[i_phase][i_shift].node1 = per_node_shift[i_shift].node1;
                }

                for(i_shift = 0; i_shift < number_of_inter_node_shifts; i_shift++){

                    rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].c0 =    inter_node_shift[i_shift].c0;
                    rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].node0 = inter_node_shift[i_shift].node0;
                    rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].w0 =    inter_node_shift[i_shift].w0;
                    rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].c1 =    inter_node_shift[i_shift].c1;
                    rcfd->Tracer->shifts[i_phase][(number_of_per_node_shifts + i_shift)].node1 = inter_node_shift[i_shift].node1;
                }

                rcfd->Tracer->monitor_counter[i_phase] = number_of_per_node_shifts + number_of_inter_node_shifts;
            }

            // free local vars
            {
                free(per_node_shift);

                free(inter_node_shift);

                for(i_shift = 0; i_shift < rcfd->Tracer->number_of_shifts[i_phase]; i_shift++){

                    free(inter_node_cal_coords[i_shift]);
                }

                free(inter_node_cal_coords);

                loop_cells{

                    free(cal_coord[i_cell]);
                }

                free(cal_coord);

                if(myid == 0){

                    free(inter_node_shift_global);

                    for(i_shift = 0; i_shift < rcfd->Tracer->number_of_shifts[i_phase]; i_shift++){

                        free(inter_node_cal_coords_global[i_shift]);
                    }

                    free(inter_node_cal_coords_global);

                    free(number_of_shifts_from_node);
                }
            }

        }

        // propagate information to get post-cal displacement pattern
        {

            // init user fields
            {
                loop_cells{

                    loop_dim{

                        _C.user[i_cell][(u_c2c1_x + i_dim)] = 0.0;
                    }

                    _C.weight_after_shift[i_cell] = 0.0;
                }
            }

            // loop C2Cs and set displacement field
            {

                for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                    node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                    node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                    if(node0 == node1){

                        c0 = rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                        w0 = rcfd->Tracer->shifts[i_phase][i_tracer].w0;
                        c1 = rcfd->Tracer->shifts[i_phase][i_tracer].c1;

                        if(fabs(w0) > _calibration_small_value){

                            loop_dim{

                                data0 = (_C.x[c0][i_dim] - _C.x_min_global[i_dim]) / (_C.x_max_global[i_dim] -_C.x_min_global[i_dim]);

                                _C.user[c1][(u_c2c1_x + i_dim)] =

                                    (w0 * data0 + _C.weight_after_shift[c1] * _C.user[c1][(u_c2c1_x + i_dim)])/

                                    (w0 +  _C.weight_after_shift[c1]);
                            }

                            _C.weight_after_shift[c1] += w0;
                        }
                    }

                }
            }

            // analyze global error, set new displacement field
            {
                total_volume = 0.0;
                total_error =  0.0;

                loop_int_cells{

                    total_volume += _C.volume[i_cell];

                    loop_dim{

                        if(_C.weight_after_shift[i_cell] > 0.0){

                            total_error += fabs(_C.volume[i_cell] * (_C.user[i_cell][(u_cal_x + i_dim)] - _C.user[i_cell][(u_c2c1_x + i_dim)]));
                        }

                        x_new[i_dim] = _C.user[i_cell][(u_c2c1_x + i_dim)] *

                            (_C.x_max_global[i_dim] - _C.x_min_global[i_dim]) + _C.x_min_global[i_dim];    // real-world coord.

                        if(_C.weight_after_shift[i_cell] > 0.0){

                            _C.user[i_cell][(u_c2c1_dx + i_dim)] =  _C.x[i_cell][i_dim] - x_new[i_dim];
                        }
                    }
                }

                total_volume = PRF_GRSUM1(total_volume);
                total_error =  PRF_GRSUM1(total_error);

                if(total_volume > 0.0) total_error /= total_volume;
            }

            rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "\n... calibrate_C2Cs: with calibration global error: %e (m/m3) ...\n", total_error);
        }

        // nodes write user to UDMI
        {
            thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

                i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                i_UDMI = 0;     /* start index */

                for(i_user = 0; i_user < _number_of_rCFD_user_vars; i_user++){

                    C_UDMI(i_fluent_cell, t, (i_UDMI + i_user)) = _C.user[i_cell][i_user];
                }

            }end_c_loop_int(i_fluent_cell, t)}}
        }

    }

#endif
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(rCFD_write_C2Cs)
/*************************************************************************************/
{
#if RP_NODE

#define _local_debug_flag   0

    rCFD_type *rcfd = (rCFD_type*)myrcfd;

    rcfd->Tracer->ready2write = PRF_GIHIGH1(rcfd->Tracer->ready2write);

    if((rcfd->Tracer->ready2write == 1) && (Tracer_Database_not_full)){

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

        loop_phases{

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

                    // initializations (_C.hit_by_other_cell, _C.weight_after_shift, number_of_lock_cells)
                    {
                        // initialize _C.hit_by_other_cell = 1 (all cells)
                        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop(i_fluent_cell,t){

                            i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

                            i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

                            _C.hit_by_other_cell[i_cell] = 1;

                        }end_c_loop(i_fluent_cell,t)}};

                        // _C.weight_after_shift (per phase, used for identifying unhit cells)
                        loop_cells{

                            _C.weight_after_shift[i_cell] = 0.0;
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

                        // initialize _C.hit_by_other_cell = 0 (all cells)
                        loop_cells{

                            _C.hit_by_other_cell[i_cell] = 0;
                        }

                        // loop tracers and event. set _C.hit_by_other_cell = 1
                        for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                            c0 =    rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                            node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                            c1 =    rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                            node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;

                            if((c0 != c1) || (node0 != node1)){

                                _C.hit_by_other_cell[c1] += 1;
                            }
                        }

                        // loop tracers and count lock cells
                        {
                            number_of_lock_cells = 0;

                            for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                                c1 = rcfd->Tracer->shifts[i_phase][i_tracer].c1;

                                if(_C.hit_by_other_cell[c1] == 0){

                                    number_of_lock_cells++;
                                }
                            }
                        }
                    }

                    /* write valid c2c shifts, update _C.weight_after_shift */
                    {
                        fprintf(f_out,"%d \n", (rcfd->Tracer->monitor_counter[i_phase] - number_of_lock_cells));

                        for(i_tracer = 0; i_tracer < rcfd->Tracer->monitor_counter[i_phase]; i_tracer++){

                            c0 =    rcfd->Tracer->shifts[i_phase][i_tracer].c0;
                            node0 = rcfd->Tracer->shifts[i_phase][i_tracer].node0;
                            c1 =    rcfd->Tracer->shifts[i_phase][i_tracer].c1;
                            node1 = rcfd->Tracer->shifts[i_phase][i_tracer].node1;
                            w0 =    rcfd->Tracer->shifts[i_phase][i_tracer].w0;

                            if(_calibration_on){

                                fprintf(f_out,"%d %d %d %d %e\n", c0, node0, c1, node1, w0);
                            }
                            else if(_C.hit_by_other_cell[c1]){

                                fprintf(f_out,"%d %d %d %d %e\n", c0, node0, c1, node1, w0);

                                _C.weight_after_shift[c1] += w0; // set per phase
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

                        loop_int_cells{

                            _C.weight_after_swap[i_cell] = 0.0;
                        }

                        // transfer fluent vars to temporal rCFD field
                        if(rcfd->Solver_Dict->number_of_phases > 1){

                            _C_vof_tmp = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));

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
                            loop_faces{

                                c0 = _F.c0[i_face];
                                c1 = _F.c1[i_face];

                                if((_C.weight_after_shift[c0] > 0.)&&(_C.weight_after_shift[c1] == 0.0)){

                                    c = c0; c0 = c1; c1 = c;
                                }

                                if((_C.weight_after_shift[c1] > 0.)&&(_C.weight_after_shift[c0] == 0.0)){

                                     _C.weight_after_swap[c0] += _C.weight_after_shift[c1];
                                }
                            }

                            number_of_unhit_cells = 0;

                            loop_int_cells{

                                if(_C.weight_after_swap[i_cell] > 0.0){

                                    _C.weight_after_shift[i_cell] = _C.weight_after_swap[i_cell];

                                    _C.weight_after_swap[i_cell] = 0.0;
                                }

                                if(rcfd->Solver_Dict->number_of_phases == 1){

                                    if(_C.weight_after_shift[i_cell] == 0.0){

                                        number_of_unhit_cells++;
                                    }
                                }
                                else{

                                    if((_C.weight_after_shift[i_cell] == 0.0) && (_C_vof_tmp[i_cell] > rcfd->Solver_Dict->vof_cutoff_limit)){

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

    if ((rcfd->Tracer->monitoring_started) && (Norms_write_interval) && (Norm_Database_not_full)){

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

            loop_norms{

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

            loop_phases{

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

                fprintf(f_out,"%d \n", _Cell_Dict.number_of_cells);

                // transfer fluent vof to temporal rCFD_vof field
                {
                    _C_vof_tmp = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));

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
                loop_cells{

                    fprintf(f_out,"%e \n", _C_vof_tmp[i_cell]);
                }

                // free temporal rCFD_vof field
                {

                    free(_C_vof_tmp);
                }

                fclose(f_out);

                total_number_of_cells = PRF_GISUM1(_Cell_Dict.number_of_cells);

                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "wrote vof frame # %d of phase %d with %d values (incl. corona cells)",
                             rcfd->Norms->frame_counter, i_phase, total_number_of_cells);
            }
        }

        /* 4. write local_diff Files */
        if(rcfd->Solver_Dict->local_diff_on){

            i_state = rcfd->Solver->current_state;

            loop_phases{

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

                fprintf(f_out,"%d \n", _Cell_Dict.number_of_cells);

                // transfer fluent C_MU_EFF to temporal _C_local_diff field (sub-grid momentum diffusion)
                {

                    _C_local_diff_tmp = (double*)malloc(_Cell_Dict.number_of_cells * sizeof(double));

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
                loop_cells{

                    fprintf(f_out,"%e \n", _C_local_diff_tmp[i_cell]);
                }

                // free temporal rCFD_vof field
                {

                    free(_C_local_diff_tmp);
                }

                fclose(f_out);

                total_number_of_cells = PRF_GISUM1(_Cell_Dict.number_of_cells);

                rcfd_report0(rcfd, RC_WRITE_FIELDS, RP_INFO, "wrote local_diff frame # %d of phase %d with %d values (incl. corona cells)",
                             rcfd->Norms->frame_counter, i_phase, total_number_of_cells);
            }
        }

        /* 5. write rec_user Files */
        if(_Cell_Dict.number_of_rec_user_vars > 0){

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

                fprintf(f_out,"%d \n", _Cell_Dict.number_of_int_cells);

                loop_int_cells{

                    for(i_rec_user = 0; i_rec_user < _Cell_Dict.number_of_rec_user_vars; i_rec_user++){

                        fprintf(f_out,"%e ", _C.rec_user[0][i_cell][i_rec_user]);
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

            loop_frames{

                fscanf(f_in, "%d \n", &i_tmp);

                loop_norms{

                    fscanf(f_in, "%le \n", &Norm_Database[i_frame][i_norm]);
                }
            }

            fclose(f_in);
        }
#endif
    }

    loop_islands{

        /* calc Rec_Matrix */
        {
#if RP_NODE
            double  mean_norm, sum_of_all_norms = 0.0;

            loop_frames{

                loop_norms{

                    sum_of_all_norms += Norm_Database[i_frame][i_norm];
                }
            }

            mean_norm = PRF_GRSUM1(sum_of_all_norms) /

                (double) PRF_GISUM1(rcfd->Norms->number_of_norms) /

                (double) rcfd->Solver_Dict->number_of_frames;
#endif

            loop_frames{

                loop_frames2{
#if RP_NODE
                    norm = 0.0;

                    loop_norms{

                        i_cell = i_norm * rcfd->Norm_Dict->coarse_graining;

                        if( _C.island_id[i_cell] == i_island){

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

                    loop_frames{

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

                    loop_frames{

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
                    loop_frames{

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

                loop_frames{

                    loop_frames2{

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

                loop_frames{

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

                loop_frames{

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
DEFINE_ON_DEMAND(rCFD_free_all)
/*************************************************************************************/
{
    rcfd_close(myrcfd);

    fluent_free_topo();
}
