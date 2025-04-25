# User Documentation {#userdoc}

[TOC]

## Terminology

| Term                 | Meaning                                               |
|----------------------|-------------------------------------------------------|
| c0, c1               | the cells on either side of a face, or the start and end cells of a (cell-to-cell) shift |
| cell host            | the partition owning/hosting the cell                 |
| internal cell        | a cell hosted by the actual partition                 |
| external cell        | duplicate of a cell hosted by a neighboring partition |
| aligned cell         | one of four cells that can be used to interpolate a given (cell-to-cell) shift |
| tracer               | a massless particle tracking flow patterns            |
| (cell) crossing time | the time a tracer needs to cross a cell               |
| frame                | a snapshot of a CFD timestep                          |
| norm                 | the recurrence norm determining the similarity of two frames |
| sequence             | a number of consecutive frames                        |
| jump                 | the switchover to a new sequence                      |
| state                | the current flow state, i.e. the current database used |
| island               | a subregion of the simulation domain with an individual recurrence pattern |
| layer                | cell resolution level, where higher layers mean lower resolution |
| (cell-to-cell) shift | an operation to mimic the convection process          |
| (face) swap          | an operation to mimic the diffusion process           |


## Library Usage

An rCFD simulation is governed on the one hand by the database provided by the
user - which must at least include a cell-to-cell shift pattern file and a jump
vector file (cf. [File Formats](#file_formats)) - and on the other hand by the
settings in the [rCFD dictionaries](#dictionaries) and the execution of custom
code via [user-defined functions](#register_user_defined_functions).


### Overview

Generally, the usage of the rCFD library can be divided into six major steps:

1. Creating an rCFD instance
2. Registering user-defined functions
3. Initializing the rCFD instance
4. Loading the rCFD database
5. Running the rCFD simulation
6. Destroying the rCFD instance

In the first step an instance of the main rCFD object is created via `rcfd_open()`
or `rcfd_open_no_mpi()` - depending if one wants to use the rCFD library with
support for parallel MPI communication.
In a second step one may register user-defined functions to change dictionary
settings or invoke custom code during an rCFD time step.

After these setup steps rCFD can properly initialize its internal data structures
when the `rcfd_init()` function is invoked.
Once the database has been loaded via `rcfd_read_db()` the library is ready to
run the rCFD simulation.
Start the time stepping of the simulation by calling `rcfd_run()` to execute the
number of time steps defined in the [Solver_Dict](#solver_dict) dictionary.
This run step can be repeated for as many episodes as desired.
A call to `rcfd_close()` destroys the given rCFD object and shuts down the library.


### Customization of Simulations

Since each simulation case has specific demands, the rCFD library offers a high degree of customizability.
This flexibility is achieved by allowing user-defined functions to be registered to a set of predefined
function calls within the rCFD code.
These function calls are invoked at decisive points during initialization and time stepping of rCFD simulations.
That way, the execution of custom user code can greatly alter and precisely control the outcome of a simulation run.


#### Registering User-Defined Functions {#register_user_defined_functions}

To register a user-defined function use the `rcfd_register_user_function()`
function with the user function name you want to subscribe to and a pointer to
the function you want to register (which must have the correct function
signature) cast to a function pointer of the form `void(*)(void)`, e.g. define
a function like

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}
void my_set_solver_dict(void *handle) { /* set solver dict options */ }
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

and register it like

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}
rcfd_register_user_function(myrcfd, "user_set_solver_dict", (void(*)(void))my_set_solver_dict);
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

where `myrcfd` is a handle to the main rCFD object.
Note that only a single user-defined function can be registered to a specific function call in rCFD.
Registering a different user-defined function to the same function call will replace any previously
registered user-defined function.
The first parameter of all user-defined functions is a handle to the main rCFD object.
As a second parameter - if applicable - typically either the layer index or the phase index is given
in order to easily access the correct per-layer or per-phase properties, respectively.


| User Function Name                     | User Function Signature        | Invocation                                                              |
|----------------------------------------|--------------------------------|-------------------------------------------------------------------------|
| `"user_set_file_dict"`                 | `void udf(void*)`              | in `rcfd_init()`; allows to set [File_Dict](#file_dict) properties      |
| `"user_set_solver_dict"`               | `void udf(void*)`              | in `rcfd_init()`; allows to set [Solver_Dict](#solver_dict) properties  |
| `"user_set_phase_dict"`                | `void udf(void*)`              | in `rcfd_init()`; allows to set [Phase_Dict](#phase_dict) properties    |
| `"user_set_tracer_dict"`               | `void udf(void*)`              | in `rcfd_init()`; allows to set [Tracer_Dict](#tracer_dict) properties; only used in (ANSYS Fluent) preparation mode |
| `"user_set_calibration_dict"`          | `void udf(void*)`              | in `rcfd_init()`; allows to set [Calibration_Dict](#calibration_dict) properties; only used in (ANSYS Fluent) preparation mode |
| `"user_set_norm_dict"`                 | `void udf(void*)`              | in `rcfd_init()`; allows to set [Norm_Dict](#norm_dict) properties; only used in (ANSYS Fluent) preparation mode |
| `"user_set_rec_dict"`                  | `void udf(void*)`              | in `rcfd_init()`; allows to set [Rec_Dict](#rec_dict) properties        |
| `"user_set_data_dict"`                 | `void udf(void*)`              | in `rcfd_init()`; allows to set [Data_Dict](#data_dict) properties; only used in run mode |
| `"user_set_balance_dict"`              | `void udf(void*)`              | in `rcfd_init()`; allows to set [Balance_Dict](#balance_dict) properties; only used in run mode |
| `"user_set_topo_dict"`                 | `void udf(void*)`              | in `rcfd_init()`; allows to set Topo_Dict properties (currently unused) |
| `"user_set_cell_dict"`                 | `void udf(void*,const short)`  | in `rcfd_init()`; allows to set [Cell_Dict](#cell_dict) properties per layer |
| `"user_set_face_dict"`                 | `void udf(void*,const short)`  | in `rcfd_init()`; allows to set [Face_Dict](#face_dict) properties per layer |
| `"user_set_dump_dict"`                 | `void udf(void*)`              | in `rcfd_init()`; allows to set [Dump_Dict](#dump_dict) properties      |
| `"user_pre_proc"`                      | `void udf(void*)`              | only used in (ANSYS Fluent) preparation mode when analyzing the CFD simulation |
| `"user_init_cells"`                    | `void udf(void*,const short)`  | in `rcfd_init()`; used to set the cell center coordinates and volumes per layer |
| `"user_init_faces"`                    | `void udf(void*,const short)`  | in `rcfd_init()`; used to set the cells on either side of each face and the face area vector per layer |
| `"user_init_cell_hosts"`               | `void udf(void*,const short)`  | in `rcfd_init()`; used to set the host partition of each cell per layer |
| `"user_init_data"`                     | `void udf(void*,const short)`  | in `rcfd_init()`; used to initialize user-defined data per layer        |
| `"user_post"`                          | `void udf(void*)`              | in `rcfd_init()` and `rcfd_run()`; used for custom post-processing      |
| `"user_set_layer"`                     | `short udf(void*,const short)` | in `rcfd_run()` at the beginning of each rCFD time step; the second parameter of this function indicates the currently active layer; the return value is used to set the new active layer |
| `"user_access_data_before_phase_loop"` | `void udf(void*)`              | in `rcfd_run()` at each rCFD time step after basic setup                |
| `"user_access_data_before_shift"`      | `void udf(void*,const short)`  | in `rcfd_run()` at each rCFD time step for each phase before shift operation |
| `"user_access_data_after_swap"`        | `void udf(void*,const short)`  | in `rcfd_run()` at each rCFD time step for each phase after face swap operation |
| `"user_set_norm"`                      | `void udf(void*)`              | only used in (ANSYS Fluent) preparation mode |
| `"user_set_rec_vars"`                  | `void udf(void*,const short)`  | only used in (ANSYS Fluent) preparation mode (per layer) |


#### Simulation Setup Customization {#customize_setup}

Dictionary options, grid topology, and initial data values can be set during the
initialization of rCFD (i.e. upon calling `rcfd_init()`) by registering corresponding
user-defined functions.

In each of the `user_set_*_dict()` functions, properties of the respective dictionary
can be set by using the various `rcfd_set_dict_property_*()` functions.

- The [File_Dict](#file_dict) dictionary allows to use custom names for the various
  files read and written by the rCFD library.
- The [Solver_Dict](#solver_dict) dictionary deals with general simulation properties
  such as the number of phases and frames, the timestep, as well as sub-model flags
  and parameters.
- For each phase, a [Phase_Dict](#phase_dict) dictionary handles phase-specific
  settings, e.g. density and heat capacity.
- The [Tracer_Dict](#tracer_dict) dictionary allows to specify how tracers are
  updated during database generation. These settings are only applicable in the
  (ANSYS Fluent) preparation mode.
- The [Calibration_Dict](#calibration_dict) dictionary allows to specify how neighbor
  cells are detected for creating additional tracers during database generation.
  These settings are only applicable in the (ANSYS Fluent) preparation mode.
- The [Norm_Dict](#norm_dict) dictionary offers some options for the calculation
  of the recurrence norm. These settings are only applicable in the (ANSYS Fluent)
  preparation mode.
- The [Rec_Dict](#rec_dict) dictionary entries define the length of the frame
  sequences and how to navigate through the recurrence matrix.
- For each datum in each phase, a [Data_Dict](#data_dict) dictionary details the
  type and propagation properties of the datum.
- The [Balance_Dict](#balance_dict) dictionary allows to specify the type and
  accuracy of the balancing operation in rCFD runs.
- The [Cell_Dict](#cell_dict) dictionary must be used to define the number of
  internal and external cells on a partition.
- The [Face_Dict](#face_dict) dictionary must be used to define the number of
  internal and external faces on a partition.
- The [Dump_Dict](#dump_dict) dictionary allows to specify the frequency with
  which dump files are written and what data to include.

For initializing the grid topology in the rCFD library, either topology files
must be provided (cf. [File Formats](#file_formats)) or user-defined functions
for the `user_init_cells()`, `user_init_faces()`, and `user_init_cell_hosts()`
functions must be registered.

- The `user_init_cells()`         function must set the cell center coordinates and cell volumes.
- The `user_init_faces()`         function must set the cells on either side of each face and the face area vector.
- The `user_init_cell_hosts()`    function must set the host partition of each cell.

The `user_init_data()` function allows to initialize integral rCFD data as well
as user-defined data.
The functions `rcfd_get_cell_data()` or `rcfd_get_cell_user()` may for example
be used to directly access the desired data arrays.


#### Simulation Run Customization {#customize_run}

The user-defined functions `user_set_layer()`, `user_access_data_before_phase_loop()`,
`user_access_data_before_shift()`, `user_access_data_after_swap()`, and `user_post()`
are invoked when calling `rcfd_run()`.
Those functions allow to access data and execute custom code at specific points
during an rCFD timestep.
The figure below shows the activity diagram of a single timestep in rCFD and details
the calling of the relevant user-defined functions.
Analogous to the initialization phase, the functions `rcfd_get_cell_data()` may be used
for direct access to the rCFD data.

![Timestep activity diagram for rCFD](images/timestep_activity_diagram.png "Timestep activity diagram for rCFD")


## File Formats {#file_formats}

All files are written in plain text format.
Floating point numbers are stored in scientific notation.
The base names of the files can be customized via the File dictionary

### Input Files

#### Mandatory Files

##### Cell-To-Cell Shift Pattern Files

These files describe the pattern of information transport between cells for a
specific state and phase.
Each partition loads a partition-specific file.
The naming scheme for these files is as follows:

*c2c_{state}_{phase}_{partition}*

The content of these files is structured as follows:

- for each frame:
    - tracer count
    - for each tracer:
        - the list of cell-to-cell shift properties (cf. `C2C_format` in [Tracer_Dict](#tracer_dict)), e.g.: start cell, start partition, end cell, end partition, weight


##### Jump Vector File

These files define the end and start frames of a jump between sequences.
The naming scheme for these files is as follows:

*jump_{state0}_{state1}_{island}*

The content of these files is structured as follows:

- for each frame:
    - the frame with minimum distance (i.e. the start frame of the next sequence)

#### Case-Specific Files

##### Topology

These files define the grid topology information needed by rCFD.
Each partition loads a partition-specific file.
If no files are provided, topology data must be set via user defined functions
in the following way:
1. `"user_set_cell_dict"` to set the number of internal and external mesh cells
2. `"user_set_face_dict"` to set the number of internal and external mesh face
3. `"user_init_cells"` to set the center coordinates and volume of each cell
4. `"user_init_faces"` to set the cells on either side of each face as well as the face area vector
5. `"user_init_cell_hosts"` to set the host partition of each cell
The naming scheme for these files is as follows:

*topo_{partition}*

The content of these files is structured as follows:

- cell count, face count and node count
- for each cell:
    - cell center, cell volume and cell host (x y z volume host)
- for each face:
    - adjacent cells and face area vector (c0 c1 Ax Ay Az)
- for each node:
    - node position (x y z)
- for each cell:
    - in case of polyhedral cell type:
        - cell type, face count, face node counts, face nodes (type nfaces nface0nodes nface1nodes ... f0n0 f0n1 ... f1n0 f1n1 ...)
    - any other cell type:
        - cell type, cell nodes (type n0 n1 n2 ...)

##### VOF Files

These files store the volume of fluid field information for a specific state and
phase.
Each partition loads a partition-specific file.
The naming scheme for these files is as follows:

*vof_{state}_{phase}_{partition}*

The content of these files is structured as follows:

- for each frame:
    - cell count
    - for each cell:
        - the volume fraction of the phase

##### Local Diffusion Files

These files store the diffusivity field information for a specific state and
phase.
Each partition loads a partition-specific file.
The naming scheme for these files is as follows:

*local_diff_{state}_{phase}_{partition}*

The content of these files is structured as follows:

- for each frame
    - cell count
    - for each cell:
        - the momentum diffusivity (i.e. the kinematic viscosity (m<sup>2</sup>/s))

##### Recurrence User Data Files

These files store user-defined recurrence data for a specific state.
Each partition loads a partition-specific file.
The naming scheme for these files is as follows:

*rec_user_{state}_{partition}*

The content of these files is structured as follows:

- for each frame
    - cell count
    - for each cell:
        - the list of recurrence user data

### Output Files

#### Balance File

This file records the actual global mass integral and the targeted global mass
integral for each data of each phase every write step.

The content of this file is structured as follows:

- for each write step
    - for each phase
        - for each data
            - global run counter, phase index, data index, global mass integral, global mass integral target

#### Recurrence Frame File

This file records the actual sequence of frames during an rCFD simulation.

The content of this file is structured as follows:

- for each frame
    - the frame number

#### Dump Files

These files record the specified cell data values for each write step.
The data is stored in (legacy) [VTK](https://docs.vtk.org/) format.

#### Probe File

This file records the probed cell data values for each write step.
The data is stored in csv format.


## Dictionaries {#dictionaries}

Dictionary entries can be set by registering user-defined functions after
creating an instance of rCFD via `rcfd_open()` or `rcfd_open_no_mpi()` and prior to
initializing rCFD via `rcfd_init()`.

### File_Dict {#file_dict}

To modify [File_Dict](@ref File_Dict_type) options register the user-defined function
`"user_set_file_dict"` (cf. [Registering User-Defined Functions](#register_user_defined_functions))
via the `rcfd_register_user_function()` function and use the `rcfd_set_dict_property_s()`
function to modify the desired entry. Possible options are:

| Dictionary Entry                   | Type   | Default Value                       | Note                                                   |
|------------------------------------|--------|-------------------------------------|--------------------------------------------------------|
| `"tracer_start_position_filename"` | string | `"./data/tmp/tracer_start_pos.inj"` | only used in (ANSYS Fluent) preparation mode           |
| `"C2C_filename"`                   | string | `"./data/c2c/c2c"`                  | base name; state, phase and partition IDs are appended |
| `"Prep_Transscript_filename"`      | string | `"./rCFD_prep.trn"`                 | only used in (ANSYS Fluent) preparation mode           |
| `"Run_Transscript_filename"`       | string | `"./rCFD_run.trn"`                  | only used in run mode                                  |
| `"Norm_filename"`                  | string | `"./data/tmp/norm"`                 | base name; state and partition IDs are appended; only used in (ANSYS Fluent) preparation mode |
| `"vof_filename"`                   | string | `"./data/vof/vof"`                  | base name; state, phase and partition IDs are appended |
| `"local_diff_filename"`            | string | `"./data/local_diff/local_diff"`    | base name; state, phase and partition IDs are appended |
| `"rec_user_filename"`              | string | `"./data/user/rec_user"`            | base name; state and partition IDs are appended        |
| `"Jump_filename"`                  | string | `"./data/rec/jump"`                 | base name; states and island IDs are appended          |
| `"Matrix_filename"`                | string | `"./data/rec/matrix"`               | base name; states and island IDs are appended; only used in (ANSYS Fluent) preparation mode |
| `"Balance_filename"`               | string | `"./post/balance_monitor.out"`      | only used in run mode if `write_balance_to_file` is set in `Balance_Dict` |
| `"Rec_Frames_filename"`            | string | `"./post/rec_frames_monitor.out"`   | only used in run mode if `monitor_rec_frames_on` is set in `Rec_Dict` |
| `"Topo_filename"`                  | string | `"./data/topo/topo"`                | base name; partition IDs are appended                  |
| `"Dump_filename"`                  | string | `"./post/dump"`                     | base name; partition IDs (in multifile mode) and timestep are appended |
| `"Probe_filename"`                 | string | `"./post/probes"`                   | only used if any probes are defined                    |


### Solver_Dict {#solver_dict}

To modify [Solver_Dict](@ref Solver_Dict_type) options register the user-defined function
`"user_set_solver_dict"` (cf. [Registering User-Defined Functions](#register_user_defined_functions))
via the `rcfd_register_user_function()` function.
Within that user-defined function call one of the `rcfd_set_dict_property_*`
functions, i.e.:
- `rcfd_set_dict_property_i()`
- `rcfd_set_dict_property_r()`
- `rcfd_set_dict_property_s()`

to modify the desired entry. Possible options are:

| Dictionary Entry                       | Type     | Default Value       | Note                                                                   |
|----------------------------------------|----------|:-------------------:|------------------------------------------------------------------------|
| **Reporting & Timing**                 ||||
| `"report_priority"`                    | integer  | `RCFD_REPORT_WARNING` | [report priority](@ref rcfd_report_priority) of log output (lowest to highest): `RCFD_REPORT_NOTSET`, `RCFD_REPORT_DEBUG`, `RCFD_REPORT_INFO`, `RCFD_REPORT_WARNING`, `RCFD_REPORT_ERROR`, `RCFD_REPORT_FATAL`, `RCFD_REPORT_UNKNOWN`; only messages with equal or higher priority get logged |
| `"profiling_on"`                       | integer  | `1`                 | switch on/off timing: `0` (off), `1` (on)                              |
| `"multifile_output_on"`                | integer  | `0`                 | switch on/off per-partition report files: `0` (off), `1` (on)          |
| **Main Characteristics**               ||||
| `"number_of_frames"`                   | integer  | `1`                 | must be > 0                                                            |
| `"number_of_states"`                   | integer  | `1`                 | must be > 0                                                            |
| `"number_of_phases"`                   | integer  | `1`                 | must be > 0                                                            |
| `"number_of_islands"`                  | integer  | `1`                 | must be > 0                                                            |
| `"number_of_layers"`                   | integer  | `1`                 | must be > 0                                                            |
| `"number_of_runs"`                     | integer  | `1`                 | number of time steps to execute in one call to `rcfd_run()`            |
| **Sub-Model Flags**                    ||||
| `"recurrence_process_on"`              | integer  | `1`                 | switch on/off frame sequences: `0` (off, stay at frame 0), `1` (on)    |
| `"data_convection_on"`                 | integer  | `1`                 | switch on/off cell shift operation: `0` (off), `1` (on)                |
| `"face_swap_diffusion_on"`             | integer  | `1`                 | switch on/off face swap operation: `0` (off), `1` (on)                 |
| `"local_diff_on"`                      | integer  | `0`                 | switch between global/local diffusion: `0` (global), `1` (local)       |
| `"parallel_diffusion_on"`              | integer  | `1`                 | switch on/off diffusion across process boundaries: `0` (off), `1` (on) |
| `"data_binarization_on"`               | integer  | `0`                 | switch on/off binarization of binary data after diffusion operation: `0` (off), `1` (on) |
| `"data_drifting_on"`                   | integer  | `0`                 | switch on/off drifting of generic and concentration data after diffusion operation: `0` (off), `1` (on) |
| `"balance_correction_on"`              | integer  | `1`                 | currently unused                                                       |
| `"calibration_on"`                     | integer  | `0`                 | switch on/off calibration: `0` (off), `1` (on)                         |
| `"shifts_from_displacement_fields_on"` | integer  | `0`                 | switch on/off cell-to-cell shift generation via displacement fields: `0` (off), `1` (on) |
| **Sub-Model Parameters**               ||||
| `"max_number_of_cells_per_time_step"`  | integer  | `10`                | only used in (ANSYS Fluent) preparation mode                           |
| `"time_steps_per_monitoring_interval"` | integer  | `10`                | only used in (ANSYS Fluent) preparation mode                           |
| `"start_time_for_monitoring"`          | real     | `0.0`               | only used in (ANSYS Fluent) preparation mode                           |
| `"single_phase_vof"`                   | integer  | `0`                 | switch to perform rCFD preparation for a single phase of a VOF simulation: `0` (off), `1` (on); only used in (ANSYS Fluent) preparation mode |
| `"single_phase_vof_id"`                | integer  | `0`                 | ID of VOF in a VOF simulation to use in (ANSYS Fluent) preparation mode       |
| `"vof_cutoff_limit"`                   | real     | `1e-4`              | volume fractions below the cutoff limit are ignored                    |
| `"min_number_of_cells_per_layer"`      | integer  | `100`               | used for consistency check of coarser cell layers                      |
| `"max_number_of_faces_per_cell"`       | integer  | `100`               | used for consistency check of coarser cell layers                      |
| `"max_number_of_children"`             | integer  | `100`               | used for consistency check of coarser cell layers                      |
| `"number_redist_loops_per_layer"`      | integer  | `5`                 | maximum number of iterations for optimizing inter-layer cell mapping   |
| `"C2C_loading_reduction"`              | integer  | `1`                 | only load every nth frame of cell-to-cell shift patterns, must be > 0  |
| `"global_time_step"`                   | real     | `1.0`               | rCFD time step size in seconds                                         |
| `"max_fill_loops"`                     | integer  | `10`                | maximum number of loops to fill holes in imperfect cell-to-cell shift patterns via diffusion |
| `"face_swap_max_per_loop"`             | real     | `0.125`             | maximum fraction of data to exchange during face swap operation        |
| `"face_swap_min"`                      | real     | `0.015625`          | currently unused                                                       |
| `"face_swap_max_loops"`                | integer  | `4`                 | maximum number of loops for face swap operations                       |
| `"local_diff_format"`                  | integer  | `RCFD_LOCAL_DIFF_VISCOSITY_BASED` | method for calculating diffusion: `RCFD_LOCAL_DIFF_VISCOSITY_BASED` or `RCFD_LOCAL_DIFF_FIELD_BASED` |
| `"local_diff_format"`                  | string   | `"viscosity_based"` | alternative way to set the method for calculating diffusion: `viscosity_based` or `field_based` |
| `"number_of_drift_loops"`              | integer  | `1`                 | number of loops for applying data drifting                             |
| `"balance_correction_update"`          | integer  | `1`                 | every how many time steps balance corrections are applied              |
| `"control_conc_sum_on"`                | integer  | `1`                 | adjust concentration data such that their sum is one: `0` (off), `1` (on) |


### Phase_Dict {#phase_dict}

Each phase in an rCFD simulation can be characterized by the options defined in the
[Phase_Dict](@ref Phase_Dict_type).
To modify Phase_Dict options register the user-defined function `"user_set_phase_dict"`
(cf. [Registering User-Defined Functions](#register_user_defined_functions)) via
the `rcfd_register_user_function()` function.
Within that user-defined function call one of the `rcfd_set_dict_property_*`
functions, i.e.:
- `rcfd_set_dict_property_i()`
- `rcfd_set_dict_property_r()`

to modify the desired entry.
Note that each phase has its own properties and thus the `i_phase` parameter must be specified properly.
Possible options are:

| Dictionary Entry                  | Type      | Default Value     | Note                                                                          |
|-----------------------------------|-----------|:-----------------:|-------------------------------------------------------------------------------|
| `"number_of_data"`                | integer   | `1`               | the number of data transported in this phase; each data is describe by a corresponding [Data_Dict](#data_dict) |
| `"time_step"`                     | real      | global time step  | phase-specific time step; only used in (ANSYS Fluent) preparation mode        |
| `"density"`                       | real      | `1.0`             | phase density                                                                 |
| `"heat_capacity"`                 | real      | `1.0`             | heat capacity of phase                                                        |
| `"reference_temperature"`         | real      | `300.0`           | zero offset of temperature data                                               |
| `"vof_max"`                       | real      | `1.0`             | maximum volume fraction of phase; e.g. use to calculate hindering factor      |
| `"hindered_drift_on"`             | integer   | `0`               | switch on/off drift hindrance (based on volume fraction): `0` (off), `1` (on) |
| `"local_drift_on"`                | integer   | `0`               | switch on/off drift adaption based on local concentration (concentration data only): `0` (off), `1` (on)  |
| `"drift_control_conc_sum_on"`     | integer   | `1`               | switch on/off conservation of concentration upon drift (concentration data only): `0` (off), `1` (on)     |
| `"d32_diam"`                      | real      | `1.0`             | Sauter mean diameter of bulk used in local drift adaption                     |
| `"number_of_user_vars"`           | integer   | `0`               | number of user-defined variables related to a specific phase                  |


### Tracer_Dict {#tracer_dict}

Tracers are used in the (ANSYS Fluent) preparation mode to obtain shift patterns from the fluid flow.
The [Tracer_Dict](@ref Tracer_Dict_type) allows to adjust certain aspects of the tracking procedure.
To modify these options register the user-defined function `"user_set_tracer_dict"`
(cf. [Registering User-Defined Functions](#register_user_defined_functions)) via the
`rcfd_register_user_function()` function.
Within that user-defined function call one of the `rcfd_set_dict_property_*`
functions, i.e.:
- `rcfd_set_dict_property_i()`
- `rcfd_set_dict_property_r()`
- `rcfd_set_dict_property_s()`

to modify the desired entry. Possible options are:

| Dictionary Entry                           | Type     | Default Value              | Note                                                              |
|--------------------------------------------|----------|:--------------------------:|-------------------------------------------------------------------|
| `"format"`                                 | integer  | `RCFD_TRACER_FORCE_GUIDED` | [tracer guiding format](@ref rcfd_tracer_format) for tracer-based cell-to-cell shift generation: `RCFD_TRACER_FORCE_GUIDED`, `RCFD_TRACER_VELOCITY_GUIDED` |
| `"format"`                                 | string   | `"force_guided"`           | alternative way to set the format; possible values: `"force_guided"` or `"velocity_guided"` |
| `"number_of_Tracers_per_cell"`             | integer  | `1`                        | number of initial tracer positions per cell                       |
| `"region_of_interest_exists"`              | integer  | `0`                        | switch on/off region of interest: `0` off, `1` on                 |
| `"ROI_x_min"`                              | real     | `0.0`                      | minimum x-coordinate of region of interest                        |
| `"ROI_x_max"`                              | real     | `0.0`                      | maximum x-coordinate of region of interest                        |
| `"ROI_y_min"`                              | real     | `0.0`                      | minimum y-coordinate of region of interest                        |
| `"ROI_y_max"`                              | real     | `0.0`                      | maximum y-coordinate of region of interest                        |
| `"ROI_z_min"`                              | real     | `0.0`                      | minimum z-coordinate of region of interest                        |
| `"ROI_z_max"`                              | real     | `0.0`                      | maximum z-coordinate of region of interest                        |
| `"coarse_graining"`                        | integer  | `1`                        | consider every n-th tracer only                                   |
| `"random_walk"`                            | integer  | `0`                        | switch on/off (phase-specific!) random component of tracer propagation: `0` (off), `1` (on) |
| `"random_walk_velocity_ratio"`             | real     | `0.1`                      | fraction of tracer velocity to be used for random walk velocity   |
| `"C2C_format"`                             | integer  | `0`                        | currently only 1 format is supported: `c0 node0 c1 node1 weight0` |
| `"reverse_direction_on"`                   | integer  | `1`                        | switch on/off reversing of tracer direction: `0` off (forward), `1` on (backward) |
| `"splitting_on"`                           | integer  | `0`                        | switch on/off splitting of tracers in slow transport cells: `0` off, `1` on |
| `"avoid_information_lock_cells_on"`        | integer  | `0`                        | switch on/off cell-to-cell shifts with c0 = c1: `0` off, `1` on   |
| `"conservative_cross_partition_shifts_on"` | integer  | `0`                        | switch on/off mass conservation across partitions: `0` off, `1` on |


### Calibration_Dict {#calibration_dict}

Calibration is used to enhance cell-to-cell shift patterns in the (ANSYS Fluent) preparation mode.
The [Calibration_Dict](@ref Calibration_Dict_type) allows to adjust certain aspects of the creation
of additional cell-to-cell shifts.
To modify these options register the user-defined function `"user_set_calibration_dict"`
(cf. [Registering User-Defined Functions](#register_user_defined_functions)) via the
`rcfd_register_user_function()` function.
Within that user-defined function call one of the `rcfd_set_dict_property_*`
functions, i.e.:
- `rcfd_set_dict_property_i()`
- `rcfd_set_dict_property_r()`
- `rcfd_set_dict_property_s()`

to modify the desired entry. Possible options are:

| Dictionary Entry                        | Type     | Default Value                      | Note                                                   |
|-----------------------------------------|----------|:----------------------------------:|--------------------------------------------------------|
| `"format"`                              | integer  | `0`                                | `0` (interpolate nearest aligned neighbor cells)       |
| `"format"`                              | string   | `"nearest_aligned_neighbor_cells"` | alternative way to set the format; possible values: `"nearest_aligned_neighbor_cells"` |
| `"max_number_of_aligned_neigh_cells"`   | integer  | `500`                              | maximum number of neighbor cells to consider           |
| `"calibration_parallel_on"`             | integer  | `1`                                | switch on/off shifts across process boundaries: `0` off, `1` on. If switched off, all cell to cell shifts between cells of different nodes will be ignored.|
| `"small"`                               | real     | `1e-6`                             | distances below this value are considered equal 0      |
| `"great"`                               | real     | `1e10`                             | value greater than any nearest neighbor cell distance  |
| `"calibration_pruning_on"`              | integer  | `1`                                | switch on/off pruning of negligible cell to cell shifts: `0` off, `1` on. If turned on all shifts with a weight below a certain pruning weight will be deleted.|
| `"calibration_min_shifts_after_pruning"`| integer  | `2`                                | minimal number of cell to cell shifts to each destination cell after pruning.|
| `"calibration_pruning_weight"`          | real     | `0.05`                             | maximal weight of pruned shifts (weights of shifts to a specific cell sum up to `1.0`)|
| `"multiply_shift_weights_with_vof_on"`  | integer  | `1`                                | switch on/off wether to adapt shift weights with the vof of the originating cell: `0` off, `1` on|


### Norm_Dict {#norm_dict}

The recurrence norm determining the similarity of two frames is calculated in the (ANSYS Fluent) preparation mode.
Certain aspects of this calculation can be defined in the [Norm_Dict](@ref Norm_Dict_type).
To modify Norm_Dict options register the user-defined function `"user_set_norm_dict"`
(cf. [Registering User-Defined Functions](#register_user_defined_functions)) via the
`rcfd_register_user_function()` function and use the `rcfd_set_dict_property_i()`
function to modify the desired entry. Possible options are:

| Dictionary Entry               | Type     | Default Value       | Note                                                                      |
|--------------------------------|----------|:-------------------:|---------------------------------------------------------------------------|
| `"format"`                     | integer  | `RCFD_NORM_DEFAULT` | [recurrence norm format](@ref rcfd_norm_format): `RCFD_NORM_DEFAULT`, `RCFD_NORM_USER` |
| `"coarse_graining"`            | integer  | `1`                 | consider every n-th cell only for the calculation of the recurrence norm  |
| `"larger_than_mean_norm_only"` | integer  | `0`                 | for the similarity of two frames consider all cell values (`0`) or only cell values, the difference of which between two frames is larger than the mean cell value (`1`) |


### Rec_Dict {#rec_dict}

The way rCFD eventually navigates through the recurrence matrix is largely determined by the jump vector files.
What these files contain and how individual frames are finally connected to form a time series is defined by the [Rec_Dict](@ref Rec_Dict_type) settings.
To modify Rec_Dict options register the user-defined function `"user_set_rec_dict"`
(cf. [Registering User-Defined Functions](#register_user_defined_functions)) via the
`rcfd_register_user_function()` function.
Within that user-defined function call one of the `rcfd_set_dict_property_*`
functions, i.e.:
- `rcfd_set_dict_property_i()`
- `rcfd_set_dict_property_s()`

to modify the desired entry. Possible options are:

| Dictionary Entry              | Type      | Default Value             | Note                                                                      |
|-------------------------------|-----------|:-------------------------:|---------------------------------------------------------------------------|
| `"format"`                    | integer   | `RCFD_REC_QUARTER_JUMPS`  | [recurrence path format](@ref rcfd_rec_format): `RCFD_REC_QUARTER_JUMPS`, `RCFD_REC_OFF_DIAGONAL_BAND`, `RCFD_REC_REPLAY` |
| `"format"`                    | string    | `"quarter_jumps"`         | `"quarter_jumps"`, `"off_diagonal_band"`, `"replay"`                      |
| `"monitor_rec_frames_on"`     | integer   | `0`                       | switch on/off logging the sequence of frames: `0` off, `1` on             |
| `"adapt_vof_stitching_on"`    | integer   | `0` or `1`                | on/off switch; `1` in case of multiple phases or `single_phase_vof` is set in Phase_Dict |
| `"number_of_adapt_vof_loops"` | integer   | `1`                       | if `adapt_vof_stitching_on` is on, defines the maximum number of iterations when adapting data to a new vof field |
| `"min_seq_length"`            | integer   | `max(1, #frames/25)`      | minimum length of frame sequence                                          |
| `"max_seq_length"`            | integer   | `max(1, #frames/4)`       | maximum length of frame sequence                                          |
| `"off_diagonal_band_width"`   | integer   | `max(1, #frames/10)`      | band width in case of off diagonal band format                            |
| `"seed"`                      | integer   | `time(0)`                 | value to initialize pseudo-random number generator (must be >= 0)         |


### Data_Dict {#data_dict}

The [Data_Dict](@ref Data_Dict_type) can be used to define the details of a single datum in a specific phase.
To modify Data_Dict options register the user-defined function `"user_set_data_dict"`
(cf. [Registering User-Defined Functions](#register_user_defined_functions)) via the
`rcfd_register_user_function()` function.
Within that user-defined function call one of the `rcfd_set_dict_property_*`
functions, i.e.:
- `rcfd_set_dict_property_i()`
- `rcfd_set_dict_property_r()`
- `rcfd_set_dict_property_r_3d()`
- `rcfd_set_dict_property_s()`

to modify the desired entry.
Note that data is phase-specific and thus the `i_phase` parameter must be specified properly.
Furthermore, since a phase can host multiple data the `i_data` index must be given.
Possible options are:

| Dictionary Entry          | Type      | Default Value       | Note                                                                  |
|---------------------------|-----------|:-------------------:|-----------------------------------------------------------------------|
| `"type"`                  | integer   | `RCFD_DATA_GENERIC` | [type of transported data](@ref rcfd_data_type): `RCFD_DATA_GENERIC`, `RCFD_DATA_CONCENTRATION`, `RCFD_DATA_BINARY`, `RCFD_DATA_TEMPERATURE` |
| `"type"`                  | string    | `"generic"`         | alternative way to set the type; possible values: `"generic"`, `"concentration"`, `"binary"`, `"temperature"` |
| `"face_swap_diffusion"`   | real      | `0.125`             | amount of data exchange between cells during a face swap operation    |
| `"binarization_art_diff"` | real      | `0.125`             | amount of artificial diffusion for binary data transport              |
| `"drifting_data"`         | integer   | `0`                 | switch on/off applying drift velocity: `0` off, `1` on                |
| `"drift_velocity"`        | vector    | `[0.0, 0.0, 0.0]`   | additional velocity applied to transport of data                      |
| `"d1_diam"`               | real      | `1.0`               | diameter used for calculating local Sauter mean diameter              |
| `"d2_diam"`               | real      | `1.0`               | squared diameter                                                      |
| `"d3_diam"`               | real      | `1.0`               | cubed diameter                                                        |
| `"number_of_user_vars"`   | integer   | `0`                 | number of user-defined variables related to a single datum of a specific phase |


### Balance_Dict {#balance_dict}

To modify [Balance_Dict](@ref Balance_Dict_type) options register the user-defined function
`"user_set_balance_dict"` (cf. [Registering User-Defined Functions](#register_user_defined_functions))
via the `rcfd_register_user_function()` function.
Within that user-defined function call one of the `rcfd_set_dict_property_*`
functions, i.e.:
- `rcfd_set_dict_property_i()`
- `rcfd_set_dict_property_r()`
- `rcfd_set_dict_property_s()`

to modify the desired entry. Possible options are:

| Dictionary Entry                      | Type      | Default Value         | Note                                                  |
|---------------------------------------|-----------|:---------------------:|-------------------------------------------------------|
| `"type"`                              | integer   | `RCFD_BALANCE_GLOBAL` | [balancing type](@ref rcfd_balance_mode): `RCFD_BALANCE_OFF`, `RCFD_BALANCE_GLOBAL`, `RCFD_BALANCE_LOCAL` |
| `"type"`                              | string    | `"global"`            | alternative way to set the type; possible values: `"off"`, `"global"`, `"local"` |
| `"max_correction_loops"`              | integer   | `10`                  | maximum number of iterations for balance correction   |
| `"accuracy_level"`                    | real      | `0.01`                | accepted deviation from target value                  |
| `"write_balance_to_file"`             | integer   | `1`                   | switch on/off writing balance file: `0` off, `1` on   |
| `"write_balance_to_file_interval"`    | integer   | `1`                   | every how many time steps to write to balance file    |


<!--
[comment]: # (###Topo_Dict)
-->

### Cell_Dict {#cell_dict}

To modify [Cell_Dict](@ref Cell_Dict_type) options register the user-defined function
`"user_set_cell_dict"` (cf. [Registering User-Defined Functions](#register_user_defined_functions))
via the `rcfd_register_user_function()` function and use the `rcfd_set_dict_property_i()`
function to modify the desired entry. Possible options are:

| Dictionary Entry                | Type      | Default Value | Note                                                      |
|---------------------------------|-----------|:-------------:|-----------------------------------------------------------|
| `"number_of_int_cells"`         | integer   | `0`           | number of cells hosted on partition                       |
| `"number_of_ext_cells"`         | integer   | `0`           | number of boundary cells hosted by neighboring partitions |
| `"number_of_user_vars"`         | integer   | `0`           | number of user-defined cell-variables                     |
| `"number_of_rec_user_vars"`     | integer   | `0`           | number of recurrence-specific user-defined cell-variables |
| `"next_neigh_cell_skin_factor"` | real      | `2.0`         | multiplication factor for neighbor cell cutoff distance   |


### Face_Dict {#face_dict}

To modify [Face_Dict](@ref Face_Dict_type) options register the user-defined function
`"user_set_face_dict"` (cf. [Registering User-Defined Functions](#register_user_defined_functions))
via the `rcfd_register_user_function()` function and use the `rcfd_set_dict_property_i()`
function to modify the desired entry. Possible options are:

| Dictionary Entry          | Type      | Default Value | Note                                                  |
|---------------------------|-----------|:-------------:|-------------------------------------------------------|
| `"number_of_int_faces"`   | integer   | `0`           | number of faces between internal cells                |
| `"number_of_ext_faces"`   | integer   | `0`           | number of faces between internal and external cells   |


### Node_Dict {#node_dict}

To modify [Node_Dict](@ref Node_Dict_type) options register the user-defined function
`"user_set_node_dict"` (cf. [Registering User-Defined Functions](#register_user_defined_functions))
via the `rcfd_register_user_function()` function and use the `rcfd_set_dict_property_i()`
function to modify the desired entry. Possible options are:

| Dictionary Entry    | Type    | Default Value | Note                        |
|---------------------|---------|:-------------:|-----------------------------|
| `"number_of_nodes"` | integer | `0`           | number of unique cell nodes |


### Dump_Dict {#dump_dict}

To modify [Dump_Dict](@ref Dump_Dict_type) options register the user-defined function
`"user_set_dump_dict"` (cf. [Registering User-Defined Functions](#register_user_defined_functions))
via the `rcfd_register_user_function()` function.
Within that user-defined function call one of the `rcfd_set_dict_property_*`
functions, i.e.:
- `rcfd_set_dict_property_i()`
- `rcfd_set_dict_property_r_3d()`

to modify the desired entry. Possible options are:

| Dictionary Entry          | Type      | Default Value      | Note                                                                         |
|---------------------------|-----------|:------------------:|------------------------------------------------------------------------------|
| `"dump_interval"`         | integer   | `0`                | every how many time steps to write dump files (`<1` means off)               |
| `"overwrite_interval"`    | integer   | `0`                | every how many time steps to start overwriting dump files: (`<1` means off)  |
| `"dump_file_type"`        | integer   | `RCFD_FILE_BINARY` | [dump file type](@ref rcfd_file_type): `RCFD_FILE_ASCII`, `RCFD_FILE_BINARY` |
| `"multifile_output_on"`   | integer   | `0`                | switch on/off per-partition dump files: `0` (off), `1` (on)                  |
| `"dump_vof"`              | integer   | `0`                | switch on/off writing of vof information: `0` (off), `1` (on)                |
| `"dump_cell_data"`        | integer   | `0`                | switch on/off writing of each cell data of each phase: `0` (off), `1` (on)   |
| `"dump_user_data"`        | integer   | `0`                | switch on/off writing of each user cell data: `0` (off), `1` (on)            |
| `"dump_rec_user_data"`    | integer   | `0`                | switch on/off writing of each recurrence user cell data: `0` (off), `1` (on) |
| `"probe_interval"`        | integer   | `0`                | every how many time steps to write data to the probe file (`<1` means off)   |
| `"probe_cell_data"`       | vector    |  none              | add a probe location for phase-specific cell data                            |
| `"probe_vof"`             | vector    |  none              | add a probe location for phase-specific vof                                  |
| `"probe_user"`            | vector    |  none              | add a probe location for user-defined data                                   |
| `"probe_rec_user"`        | vector    |  none              | add a probe location for recurrence-specific user-defined data               |


## Example of Program Structure

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

    #include "rCFD_library.h"

    void my_set_solver_dict(void *handle)
    {
        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.005);
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 100);
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 100);
    }

    void my_set_cell_dict(void *handle, const short i_layer)
    {
        int number_of_int_cells, number_of_ext_cells;

        // set internal and external cell count
        ...

        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_int_cells", number_of_int_cells);
        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_ext_cells", number_of_ext_cells);
    }

    void my_set_face_dict(void *handle, const short i_layer)
    {
        int number_of_int_faces, number_of_ext_faces;

        // set internal and external face count
        ...

        rcfd_set_dict_property_i(handle, "Face_Dict", i_layer, -1, -1, "number_of_int_faces", number_of_int_faces);
        rcfd_set_dict_property_i(handle, "Face_Dict", i_layer, -1, -1, "number_of_ext_faces", number_of_ext_faces);
    }

    void my_init_cells(void *handle, const short i_layer)
    {
        int i_cell;
        int cell_count      = rcfd_get_cell_count (handle, i_layer);
        double **cell_x     = rcfd_get_cell_center(handle, i_layer);
        double *cell_volume = rcfd_get_cell_volume(handle, i_layer);

        for (i_cell = 0; i_cell < cell_count; ++i_cell) {

            // set cell position and volume
            ...
        }
    }

    void my_init_faces(void *handle, const short i_layer)
    {
        int i_face;
        int face_count      = rcfd_get_face_count(handle, i_layer);
        int *face_c0        = rcfd_get_face_c0   (handle, i_layer);
        int *face_c1        = rcfd_get_face_c1   (handle, i_layer);
        double  **face_area = rcfd_get_face_area (handle, i_layer);

        for (i_face = 0; i_face < face_count; ++i_face) {

            // set c0, c1, face area vector
            ...
        }
    }

    void my_init_cell_hosts(void *handle, const short i_layer)
    {
        int i_cell;
        int cell_count = rcfd_get_cell_count(handle, i_layer);
        int *cell_host = rcfd_get_cell_host (handle, i_layer);

        for (i_cell = 0; i_cell < cell_count; ++i_cell) {

            // set cell host
            ...
        }
    }

    int main(int argc, char **argv)
    {
        void *myrcfd;

        rcfd_open_no_mpi(0, NULL, &myrcfd);

        rcfd_register_user_function(myrcfd, "user_set_solver_dict", (void(*)(void))my_set_solver_dict);
        rcfd_register_user_function(myrcfd, "user_set_cell_dict",   (void(*)(void))my_set_cell_dict);
        rcfd_register_user_function(myrcfd, "user_set_face_dict",   (void(*)(void))my_set_face_dict);
        rcfd_register_user_function(myrcfd, "user_init_cells",      (void(*)(void))my_init_cells);
        rcfd_register_user_function(myrcfd, "user_init_faces",      (void(*)(void))my_init_faces);
        rcfd_register_user_function(myrcfd, "user_init_cell_hosts", (void(*)(void))my_init_cell_hosts);

        rcfd_init(myrcfd, RCFD_MODE_RUN);

        rcfd_read_db(myrcfd);

        rcfd_run(myrcfd);

        rcfd_close(myrcfd);

        return 0;
    }

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

