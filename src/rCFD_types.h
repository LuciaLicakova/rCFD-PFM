/******************************************************************************
 * @internal
 * @file        rCFD_types.h
 * @copyright   (C) 2021
 *              Particulate Flow Modelling,
 *              Johannes Kepler University, Linz, Austria
 * @website     www.particulate-flow.at
 * @authors     Stefan Pirker
 * @authors     Daniel Queteschiner
 *****************************************************************************/

#ifndef RCFD_TYPES
#define RCFD_TYPES

#include "rCFD.h"
#include <time.h>

    /* A. Global Dicts */

    typedef struct Solver_Dict_struct
    {
        short   report_priority;
        short   profiling_on;
        short   multifile_output_on;            /**< flag indicating on/off status of multifile output */

        /* main characteristics */

        short   mode;

        short   number_of_frames;
        short   number_of_states;
        short   number_of_phases;
        short   number_of_layers;
        short   number_of_runs;

        /* sub-model flags */

        short   recurrence_process_on;
        short   data_convection_on;
        short   face_swap_diffusion_on;
        short   local_diff_on;
        short   parallel_diffusion_on;
        short   data_binarization_on;
        short   data_drifting_on;
        short   balance_correction_on;
        short   on_the_fly_post_on;
        short   interpolation_on;
        short   shifts_from_displacement_fields_on;
        short   moving_geometry_on;
        short   swap_interface_on;

        /* sub-model params */

        short   max_number_of_cells_per_time_step;

        int     time_steps_per_monitoring_interval;
        double  start_time_for_monitoring;

        short   single_phase_vof;
        short   single_phase_vof_id;
        double  vof_cutoff_limit;

        int     min_number_of_cells_per_layer;
        short   max_number_of_faces_per_cell;
        short   max_number_of_children;
        short   number_redist_loops_per_layer;

        double  global_time_step;

        short   max_fill_loops;

        double  face_swap_max_per_loop;
        double  face_swap_min;
        short   face_swap_max_loops;
        short   local_diff_format;

        short   number_of_drift_loops;

        short   balance_correction_update;
        short   control_conc_sum_on;

        short   max_phase_data_count;  // set by init_phase_dict
    } Solver_Dict_type;

    typedef struct File_Dict_struct
    {
        char *working_dir;
        char *data_dir;
        char *tmp_sub_dir;
        char *vof_sub_dir;
        char *topo_sub_dir;
        char *local_diff_sub_dir;
        char *c2c_sub_dir;
        char *rec_sub_dir;
        char *user_sub_dir;
        char *post_dir;

        char *metadata_filename;
        char *tracer_start_position_filename;
        char *Prep_Transscript_filename;
        char *Run_Transscript_filename;
        char *C2C_filename;
        char *Norm_filename;
        char *vof_filename;
        char *local_diff_filename;
        char *rec_user_filename;
        char *Jump_filename;
        char *Matrix_filename;
        char *Balance_filename;
        char *Rec_Frames_filename;
        char *Topo_filename;
        char *Dump_filename;
        char *Probe_filename;

    } File_Dict_type;

    typedef struct Phase_Dict_struct
    {
        int         number_of_data;

        int         number_of_concentration_data;

        double      time_step;

        double      shift_probability;

        double      density;

        double      heat_capacity;

        double      reference_temperature;

        double      vof_max;

        short       hindered_drift_on;

        short       local_drift_on;

        short       drift_control_conc_sum_on;

        double      d32_diam;

        int         number_of_user_vars;

        double      *user;

    } Phase_Dict_type;

    /**
     * Cell-to-cell shift interpolation formats
     */
    typedef enum {
        RCFD_INTERP_NEAREST_ALIGNED_NEIGHBOR_CELLS,
        RCFD_INTERP_MAX
    } rcfd_interpolation_format;

    typedef struct Prep_Dict_struct
    {
        // start tracers
        int     tracer_format;
        int     tracers_per_cell_count;
        int     tracer_coarse_graining;     // 1: take every Tracer, 2: take every second Tracer, ....

        short   tracer_reverse_direction_on;
        short   tracer_splitting_on;
        short   tracer_avoid_information_lock_cells_on;
        short   tracer_conservative_cross_partition_shifts_on;

        short   tracer_region_of_interest_exists;
        double  tracer_ROI_x_min;
        double  tracer_ROI_x_max;
        double  tracer_ROI_y_min;
        double  tracer_ROI_y_max;
        double  tracer_ROI_z_min;
        double  tracer_ROI_z_max;

        short   *tracer_random_walk_on; // [i_phase]
        double  *tracer_random_walk_velocity_ratio;

        // end tracers

        // start interpolation

        short   interpolation_format;

        short   interpolation_max_number_of_aligned_neigh_cells;

        short   interpolation_pruning_on;
        short   interpolation_min_shifts_after_pruning;
        double  interpolation_pruning_weight;

        short   interpolation_multiply_shift_weights_with_vof_on;

        // end interpolation

    } Prep_Dict_type;

    typedef struct Norm_Dict_struct
    {
        short   format;

        int     coarse_graining;        /* if((i_cell % coarse_graining) == 0) */

        short   larger_than_mean_norm_only;

    } Norm_Dict_type;

    typedef struct Rec_Dict_struct
    {
        short   format;

        short   monitor_rec_frames_on;
        short   adapt_vof_stitching_on;

        short   min_seq_length;
        short   max_seq_length;

        short   off_diagonal_band_width;

        short   number_of_adapt_vof_loops;

        int     seed;

    } Rec_Dict_type;

    typedef struct Data_Dict_struct
    {
        short       type;

        double      face_swap_diffusion;

        double      binarization_art_diff;

        short       drifting_data;

        double*     drift_velocity;

        double      d1_diam, d2_diam, d3_diam;

        int         number_of_user_vars;

        double*     user;

    } Data_Dict_type;


    typedef struct Balance_Dict_struct
    {
        short       type;

        short       max_correction_loops;

        double      accuracy_level;

        short       write_balance_to_file;

        int         write_balance_to_file_interval;

    } Balance_Dict_type;

    typedef struct Cell_Dict_struct
    {
        int     number_of_cells;

        int     number_of_int_cells;

        int     number_of_ext_cells;

        int     number_of_user_vars;

        int     number_of_rec_user_vars;

        double  next_neigh_cell_skin_factor;

    } Cell_Dict_type;

    typedef struct Face_Dict_struct
    {
        int     number_of_int_faces;

        int     number_of_ext_faces;

        int     number_of_faces;

    } Face_Dict_type;

    typedef struct Node_Dict_struct
    {
        int     number_of_nodes;                /**< total number of unique nodes */

        int     number_of_int_node_references;  /**< number of nodes referenced by internal cells (includes multiple counting) */

        int     number_of_ext_node_references;  /**< number of nodes referenced by external cells (includes multiple counting) */

    } Node_Dict_type;

    typedef struct Topo_Dict_struct
    {
        Cell_Dict_type  *Cell_Dict;

        Face_Dict_type  *Face_Dict;

        Node_Dict_type  *Node_Dict;

    } Topo_Dict_type;

    /**
     * Probe types
     */
    typedef enum {
        RCFD_PROBE_CELL = 0,
        RCFD_PROBE_VOF,
        RCFD_PROBE_USER,
        RCFD_PROBE_REC_USER,
        RCFD_PROBE_MAX
    } rcfd_probe_type;

    typedef struct Dump_Dict_struct
    {
        int     dump_interval;          /**< write interval for dump files */

        int     overwrite_interval;     /**< overwrite interval for dump files */

        int     dump_file_type;         /**< flag indicating dump file type */

        short   multifile_output_on;    /**< flag indicating on/off status of multifile dump output */

        short   dump_vof;

        short   **dump_cell_data; // [i_phase][i_data]

        short   *dump_user_data;  // [i_user]

        short   *dump_rec_user_data;

        int     probe_interval;         /**< write interval for probe file */

        int     probe_count;            /**< global number of data probes */

        int     *probe_layer;           /**< array of probed cell layers */ // [i_probe]

        int     *probe_cell;            /**< array of probed cells */ // [i_probe]

        int     *probe_type;            /**< array of probe types (one of PROBE_TYPE) */ // [i_probe]

        int     *probe_phase;           /**< array of phase indices */ // [i_probe]

        int     *probe_data;            /**< array of data indices */ // [i_probe]

        double  *probe_value;           /**< value at probe coordinates */ // [i_probe]

        double  **probe_x;              /**< probe coordinates */ // [i_probe][i_dim]

    } Dump_Dict_type;

    /* B. Global Vars */

    typedef struct Solver_struct
    {
        int         current_state, upcoming_state;
        int         current_layer;
        int         current_frame;
        int         prev_frame;

        // start only in RCFD_MODE_PREPARATION
        int         analyse_CFD_counter;
        int         shifts_ready2write;
        int         tracer_monitoring_started;
        int         displ_reset_counter;
        // ... end only in RCFD_MODE_PREPARATION

        int         c2c_shift_format;
        int         c2c_file_type;
        int         c2c_shift_type_count;
        int         total_shift_read_count;

        int         global_run_counter;
        double      global_time;
        double      *timestep_width;

        short       balance_file_opened;
        short       rec_frames_monitor_file_opened;

    } Solver_type;

    typedef struct Cell_struct
    {
        double      **x;
        double      *volume;
        double      *grid_spacing;

        double      x_min_node[3];
        double      x_max_node[3];
        double      x_min_global[3];
        double      x_max_global[3];

        int         *number_of_neigh_cells;
        int         *number_of_next_neigh_cells;
        int         **neigh_cell;       /* neighbor cells */
        int         **next_neigh_cell;  /* neighbor and next neighbor cells */

        double      **average_velocity; /* [i_phase][i_cell] */
        double      **crossing_time;

        short       *hit_by_other_cell;

        double      *weight_after_shift;
        double      *weight_after_swap;

        double      ***vof;             /* [i_frame][i_cell][i_phase] */

        double      **vof_changed;      /* [i_phase][i_cell] */

        double      ***data;            /* [i_phase][i_cell][i_data] */
        double      **data_shift;       // [i_cell][i_data]
        double      **data_swap;
        short       *data_shift_updated;// [i_cell]

        double      ***local_diff;      /* [i_frame][i_phase][i_cell] */

        double      *drift_exchange;    /* [i_cell] */

        double      ***cfd_displ;       /**< displacement vector field */ /* [i_phase][i_cell][i_dim] */
        double      ***cfd_displ_diff;  /* [i_phase][i_cell][i_dim] ; i_dim == {x, y, z, xx, yy, zz} */

        double      *tmp;               /* [i_cell] */

        double      **user;             /* [i_cell][i_user] */
        double      ***rec_user;        /* [i_frame][i_cell][i_rec_user] */

        short       *marked;            /* [i_cell] */
        int         *parent_cell;
        short       *number_of_children;
        int         **child_index;

        int         *interface_cell_count;  // [i_frame]
        int         **interface_my_cell;    // [i_frame][i_cell]
        int         **interface_your_cell;  // [i_frame][i_cell]
        int         **interface_your_node;  // [i_frame][i_cell]

        int         *type;              /**< VTK cell type */
        int         *number_of_nodes;   /**< number of cell nodes */
        int         **nodes;            /**< indices into cell node array [i_cell][i_node] */
        // polyhedra
        int         number_of_polyhedra;        /**< number of all polyhedral cells */
        int         *number_of_poly_faces;      /**< number of cell faces for polyhedral cells [i_polyhedron] */
        int         **number_of_poly_face_nodes;/**< number of face nodes for polyhedral cells [i_polyhedron][i_face] */
        int         number_of_poly_nodes;       /**< total number of all poly nodes (length of poly_nodes array) */
        int         *poly_nodes;                /**< indices into face node array, consecutive for all polyhedral cells [i_node] */

    } Cell_type;

    typedef struct Face_struct
    {
        int     *c0, *c1;

        double  **area;

        double  **local_drift_adaption;     // used by Phase_Dict.local_drift_on

    } Face_type;

    typedef struct Node_struct
    {
        double      **x;

    } Node_type;

    typedef struct Topo_struct
    {
        Cell_type   *Cell;  // [i_layer]

        Face_type   *Face;

        Node_type   *Node;

    } Topo_type;

    /**
     * Cell-to-cell shift format names
     * The actual enum values are composed of the sizes of the format components in bytes,
     * i.e. each hexadecimal digit represents the type size of a format component.
     * The components are in the order c0,n0,c1,n1,w0 with the first component (c0)
     * corresponding to the least significant (rightmost) bits.
     */
    typedef enum {
        RCFD_SHIFT_C0_N0_C1_N1_W0       = 0x00084444,
        RCFD_SHIFT_C0_N0_C1_W0          = 0x00080444,
        RCFD_SHIFT_C0_N0_C1_W0CHAR      = 0x00010444,
        RCFD_SHIFT_C0_N0CHAR_C1_W0CHAR  = 0x00010414
    } rcfd_c2c_shift_format;

    /**
     * Cell-to-cell shift type names
     */
    typedef enum {
        RCFD_SHIFT_TYPE_PREPARATION,
        RCFD_SHIFT_TYPE_ANY,
        RCFD_SHIFT_TYPE_INTERIOR,
        RCFD_SHIFT_TYPE_INCOMING,
        RCFD_SHIFT_TYPE_OUTGOING    = RCFD_SHIFT_TYPE_INCOMING,
        RCFD_SHIFT_TYPE_INTER_NODE  = RCFD_SHIFT_TYPE_INCOMING,
        RCFD_SHIFT_TYPE_MAX
    } rcfd_c2c_shift_type;

    typedef struct C2C_Shift_struct
    {
        int           shifts_count;                 // max number of shifts as allocated
        int           valid_shifts_count;           // < shift_count

        int           *c0, *node0, *c1, *node1;     // [i_shift]

        unsigned char *node0char, *w0char;

        double        *w0;

        double        *dist_sq;                     // only RCFD_MODE_PREPARATION

        double        **c0_coords, **displ;         // only RCFD_MODE_PREPARATION

    } C2C_Shift_type;

    typedef struct C2C_struct
    {
        short waterproof_shifts;
        short invalid_shifts_exist;
        short shift_weights_add_to_one;
        short c1_is_interior_cell;

        C2C_Shift_type  shifts;         // interior/intra-node shifts
        C2C_Shift_type  shifts_in;      // incoming shifts
        C2C_Shift_type  shifts_out;     // outgoing shifts

        int *shifts_to_node_count;      // [i_node],      only used by Node-0
        int *out2in;                    // [i_shift_out], only used by Node-0

    } C2C_type;

    typedef struct Balance_struct
    {
        double      mass_integral, mass_integral_target;

        double      mass_integral_global, mass_integral_target_global;

        double      mass_source, mass_source_global;

        double      mass_error, mass_error_global;

    } Balance_type;

    typedef struct Norm_struct
    {
        int     number_of_norms;

        int     frame_counter; // used for all fields!

        double  *norm;

    } Norm_type;

    typedef struct Rec_struct
    {
        int     frame_in_sequence;
        int     sequence_length;
        short   jumped_at_last_frame;

        int     ***jumps;                  /* [state, state2, frame] */

    } Rec_type;

    typedef enum{ // parallel_communication_formats

        RCFD_PARALLEL_MAP_HOST_FORMAT,
        RCFD_PARALLEL_SUM_CELLS_FORMAT,
        RCFD_PARALLEL_FORMAT_MAX

    } rcfd_parallel_format_names;

    typedef struct MPI_cells_struct
    {
        int     total_number_of_ext_cells;          // node-0

        int     number_of_host_cells;

        int     *number_of_ext_cells_per_node;

        int     *number_of_host_cells_per_node;

        int     *host_of_cell;                      /* all nodes: list of host of all cells */

        int     *host_of_ext_cells;                 /* node-0: total list of all ext. cells */

        int     *hosting_cell_index;                /* all nodes: list of cells, which host ext. cells of other nodes */

        int     *host2ext_index;

        double  *data;                              // all nodes: cell_data of corona cells

    } MPI_cells_type;

    typedef struct MPI_topo_struct
    {
        MPI_cells_type  *MPI_Cell;

    } MPI_topo_type;

    typedef struct Parallel_struct{

        int     rank;
        int     size;

        MPI_Comm world;

        int     finalize;

        struct  MPI_topo_struct *MPI_Topo;

        double  *transfer_data_in, *transfer_data_out;

    } Parallel_type;

    typedef struct rCFD_UDF_struct
    {
        void (*_user_set_solver_dict)   (void *handle);
        void (*_user_set_file_dict)     (void *handle);
        void (*_user_set_phase_dict)    (void *handle);
        void (*_user_set_prep_dict)     (void *handle);
        void (*_user_set_norm_dict)     (void *handle);
        void (*_user_set_rec_dict)      (void *handle);
        void (*_user_set_data_dict)     (void *handle);
        void (*_user_set_balance_dict)  (void *handle);
        void (*_user_set_dump_dict)     (void *handle);
        void (*_user_set_topo_dict)     (void *handle);
        void (*_user_set_cell_dict)     (void *handle, const short i_layer);
        void (*_user_set_face_dict)     (void *handle, const short i_layer);
        void (*_user_set_node_dict)     (void *handle, const short i_layer);

        void (*_user_pre_proc)          (void *handle); // preparation only

        void (*_user_init_cells)        (void *handle, const short i_layer);
        void (*_user_init_faces)        (void *handle, const short i_layer);
        void (*_user_init_cell_hosts)   (void *handle, const short i_layer);
        void (*_user_init_nodes)        (void *handle, const short i_layer);
        void (*_user_init_data)         (void *handle, const short i_layer); // run only

        short (*_user_set_layer)        (void *handle, const short current_layer); // run only

        void (*_user_access_data_before_phase_loop) (void *handle); // run only
        void (*_user_access_data_before_shift)      (void *handle, const short i_phase); // run only
        void (*_user_access_data_after_swap)        (void *handle, const short i_phase); // run only

        void (*_user_post)(void *handle); // run only

        void (*_user_set_norm)      (void *handle); // preparation only
        void (*_user_set_rec_vars)  (void *handle, const short i_layer); // preparation only

    } rCFD_UDF_type;


    typedef clock_t ticks_t;

    typedef struct Timer_struct
    {
        ticks_t m_value;
        ticks_t m_total_value;
        short is_running;
    } Timer_type;

    /**
     * Time units usable in reporting module
     */
    typedef enum {
        RCFD_TIMER_NANOSEC = 0,
        RCFD_TIMER_MICROSEC,
        RCFD_TIMER_MILLISEC,
        RCFD_TIMER_SEC
    } rcfd_timer_time_unit;

    /**
     * Code units timeable in reporting module
     */
    typedef enum {
        RCFD_TIMER_GLOBAL = 0,
        RCFD_TIMER_INIT,
        RCFD_TIMER_READ_DB,
        RCFD_TIMER_READ_SHIFT,
        RCFD_TIMER_RUN,
        RCFD_TIMER_RUN_UPDATE,
        RCFD_TIMER_RUN_SHIFT,
        RCFD_TIMER_RUN_SWAP,
        RCFD_TIMER_RUN_BALANCE,
        RCFD_TIMER_USER,
        RCFD_TIMER_MAX
    } rcfd_timer_code_unit;

    /**
     * Code section categories for reporting module
     */
    typedef enum {
        RCFD_REPORT_CATEGORY_NOTSET = 0,
        RCFD_REPORT_CATEGORY_INITIALIZE,
        RCFD_REPORT_CATEGORY_CREATE_SHIFT,
        RCFD_REPORT_CATEGORY_WRITE_SHIFT,
        RCFD_REPORT_CATEGORY_WRITE_FIELDS,
        RCFD_REPORT_CATEGORY_WRITE_RECURRENCE,
        RCFD_REPORT_CATEGORY_WRITE_TOPOLOGY,
        RCFD_REPORT_CATEGORY_READ_TOPOLOGY,
        RCFD_REPORT_CATEGORY_READ_DB,
        RCFD_REPORT_CATEGORY_RUN_UPDATE,
        RCFD_REPORT_CATEGORY_RUN_SHIFT,
        RCFD_REPORT_CATEGORY_RUN_SWAP,
        RCFD_REPORT_CATEGORY_RUN_BALANCE,
        RCFD_REPORT_CATEGORY_RUN,
        RCFD_REPORT_CATEGORY_POSTPROCESS,
        RCFD_REPORT_CATEGORY_USER,
        RCFD_REPORT_CATEGORY_UNKNOWN,
        RCFD_REPORT_CATEGORY_MAX
    } rcfd_report_category;


    typedef struct Report_struct
    {
        /* public members / determined by dict entries */
        short       console_output_on;      /**< flag indicating on/off status of console output */
        short       file_output_on;         /**< flag indicating on/off status of file output */
        short       timing_on;              /**< flag indicating on/off status of timing */
        short       fflush_on;              /**< flag indicating on/off status of stream flush */
        short       priority;               /**< report priority determining visibility of messages in output stream */
        short       time_unit;              /**< unit of measured time, one of @ref rcfd_timer_time_unit */
        /* private members / internal usage only */
        short       file_is_open;           /**< flag indicating if per-process output file is open */
        short       file0_is_open;          /**< flag indicating if node0 output file is open */
        int         **number_of_reports;    /**< statistics of the number of messages and their priority for each report category */
        double      ticks_2_time_unit;      /**< conversion factor from clock ticks to time unit */
        FILE        *report_file;           /**< pointer to per-process output FILE object */
#if defined(RCFD_LIB_MPI)
        MPI_File    report_file0;           /**< shared MPI_File output object */
#else
        FILE        *report_file0;          /**< pointer to node0 output FILE object */
#endif
        Timer_type  *timers[RCFD_TIMER_MAX];/**< array of timers for all timeable code units */
    } Report_type;


    typedef struct rCFD_struct
    {
        int     dict_write_permission_mask; /**< mask for setting write permission of individual dictionaries */
        int     initialized;                /**< flag indicating if all components are initialized */

        Report_type         *Report;

        File_Dict_type      *File_Dict;

        Solver_Dict_type    *Solver_Dict;

        Solver_type         *Solver;

        Rec_Dict_type       *Rec_Dict;

        Rec_type            *Rec;

        Topo_Dict_type      *Topo_Dict;

        rCFD_UDF_type       *rCFD_UDF;

        Parallel_type       *Parallel;

#if RP_NODE
        Phase_Dict_type     *Phase_Dict;

        Norm_Dict_type      *Norm_Dict;

        Data_Dict_type      **Data_Dict;

        Balance_Dict_type   **Balance_Dict;

        Dump_Dict_type      *Dump_Dict;

        Prep_Dict_type      *Prep_Dict;

        C2C_Shift_type      *C2C_Prep;          // only RCFD_MODE_PREPARATION, [i_phase]

        C2C_type            ****C2C;            // only RCFD_MODE_RUN, [i_state, i_phase, i_frame, i_layer]

        Topo_type           *Topo;

        Norm_type           *Norms;

        Balance_type        **Balance;
#endif
    } rCFD_type;

#endif
