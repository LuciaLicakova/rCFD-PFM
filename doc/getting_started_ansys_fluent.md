# A Tutorial Introduction to rCFD with ANSYS Fluent {#ansys_fluent_tutorial}

[TOC]

## Mould Flow


### Preface  {#tutorial0}

While all tutorials included in the rCFD software package can be executed by just following the instructions given in
the respective **README.md** files, this tutorial introduction presents a step-by-step tour through one of these example cases.
The aim of this tutorial is to provide a general understanding of the main concept of performing rCFD simulations with
ANSYS Fluent, especially with respect to simulation-level control (Sections 1-3) and solver-level rCFD control (Section 4).

Let's start with a quick examination of the files and folders in the rCFD project directory. Here, three main directories can be found:

- /doc
- /src
- /tutorials

While **doc** contains documentation, **src** comprises the rCFD source code and **tutorials** hosts a set of example cases.
For instance, **tutorials/mould_flow** serves as working directory for all associated (CFD and rCFD based) mould flow simulations.
In the frame of this tutorial we will use the commercial software ANSYS Fluent to run all the conventional CFD simulations.


### 1. Running a CFD Simulation {#tutorial1}

We now take a closer look at the **tutorials/mould_flow** folder and find the sub-directory **tutorials/mould_flow/ansys_fluent**.
This directory is meant to store the conventional (ANSYS Fluent) CFD case setup.
In order to minimize the size of the repository only a download link to the corresponding files is provided within the
**README.md** file of that folder.
After downloading the files in **tutorials/mould_flow/ansys_fluent** the following files should be present in the folder:

- README.md
- mould_3M.cas.h5
- mould_3M.dat.h5

Back in the working directory, we find another sub-directory, **tutorials/mould_flow/user_src**,
which contains all source files for user-defined functions for the CFD and rCFD simulations.
In the mould flow case, post-processing monitors for the conventional CFD are defined in **CFD_user.c**.
Directly in the working directory, we find another **README.md** file together with three scheme
files which serve as high-level control for the execution of CFD and rCFD simulations.

- README.md
- tutorial_CFD.scm
- tutorial_rCFD_prep.scm
- tutorial_rCFD_run.scm

While **tutorial_CFD.scm** drives the CFD simulation, **tutorial_rCFD_prep.scm** controls the generation of the
rCFD database and **tutorial_rCFD_run.scm** defines the execution of the rCFD simulation.
The **README.md** file contains a quick-start guide for running the case.
At this point, let's open ANSYS Fluent from the working directory, e.g. by typing `fluent 3ddp –t12` in a
terminal window (i.e. we open the 3-dimensional CFD solver with double precision arithmetic on 12 cores).
Right away, load the control file **tutorial_CFD.scm** into ANSYS Fluent (`File` -> `Read` -> `Scheme...`).
You may also open the scheme file in a text editor of your choice for closer inspection.
Upon loading, first scheme definitions are set:

```
(define ANSYS_Fluent_case_dir   "./ansys_fluent")
(define ANSYS_Fluent_case_file  "mould_3M")
...
```

with the first one e.g. defining the folder where the ANSYS Fluent case is to be found.
For a general scheme introduction, we refer to the book
[The Scheme Programming Language](https://www.scheme.com/tspl4/) (online version) by R. Kent Dybvig
and the [ANSYS Fluent scheme documentation](https://www.researchgate.net/publication/291103143_FLUENT_Scheme_Dokumentation)
(german) by M. Javurek.

After some variable definitions a first set of scheme commands is collected into a function:

```
(define (CFD_1)
    (ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))
    (ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))
    (ti-menu-load-string (format  #f "!cp ~a/*.c ." CFD_user_src_dir))
)
```

Essentially, `(CFD_1)` loads the ANSYS Fluent files as well as the **CFD_user.c** file into the working directory of the mould flow tutorial.
These scheme commands are executed by simply entering `(CFD_1)` into the console of ANSYS Fluent.
In a second step, `(CFD_2)` compiles any user-defined functions into an ANSYS Fluent useable C library.

```
(define (CFD_2)
    (ti-menu-load-string "/define/user-defined/compiled-functions compile
        libudf_cfd
        yes
        CFD_user.c
        \"\"
        \"\" "
    )
)
```

This library will be created in a separate folder of the current working directory such that we end up with three sub-directories:

- /tutorials/mould_flow
    - /ansys_fluent
    - /libudf_cfd
    - /user_src

With these preparation steps finished, we can load the ANSYS Fluent case files by

```
(define (CFD_3)
    (ti-menu-load-string (format #f "/file/read-case ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
    (ti-menu-load-string "/define/user-defined/user-defined-memory 10 q" )
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_cfd\"")
    (ti-menu-load-string (format #f "/file/read-data ./~a.dat.h5 OK" ANSYS_Fluent_case_file))
)
```

Beside loading the case we also load the just compiled library of user-defined functions and
we additionally define a set of user-defined memory fields.
Next, we define any additional setting, we want to consider during conventional CFD simulations

```
(define (CFD_4)
    (ti-menu-load-string "/define/materials/change-create steel steel-new no no no no no no no no")
    (ti-menu-load-string "/define/models/species/species-transport? yes mixture-template")
    (ti-menu-load-string "/define/materials/change-create mixture-template steel-mixture
        yes 2 steel-new steel 0 0
        yes volume-weighted-mixing-law
        no no
        yes constant 1e-3
        yes constant-dilute-appx 1 1e-5
        no
        yes "
    )
    (ti-menu-load-string "/define/models/energy? no")
    (ti-menu-load-string "/solve/dual-time-iterate 1 30")

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"CFD_patch_initial_conc::libudf_cfd\" ")
    (ti-menu-load-string "/define/boundary-conditions/pressure-inlet
        p_in yes no 0 no 0 no yes yes no no
        1"
    )
    (ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end
        \"CFD_monitor::libudf_cfd\"
        \"\""
    )
)
```

In this example, we define species transport (in addition to pure fluid flow, as defined in the downloaded case),
which we will use as numerical validation base for the later rCFD simulation.
Note that CFD-based species propagation will be monitored by a user-defined function (`CFD_monitor::libudf_cfd` defined
in **user_src/CFD_user.c**), which has been compiled by `(CFD_2)`.
At this point we are ready to start the CFD simulation by

```
(define (CFD_5)
    (ti-menu-load-string (format #f "/solve/set/time-step ~d" simulation_timestep_width))
    (do  ((i  0 (+ i  1))) ((= i  number_of_CFD_episodes))
        (ti-menu-load-string (format #f "/solve/dual-time-iterate ~d 30" timesteps_per_CFD_episode))
    )
)
```

Alternatively, we could start the CFD simulation by `(CFD_5_post)`, which would add additional post-processing
(e.g. the generation of contour plots for animations) to the standard CFD simulation.
After completing our CFD simulation, the resulting ANSYS Fluent case is stored into the working directory by

```
(define (CFD_6)
    (ti-menu-load-string (format #f "/file/write-case-data ./~a_After_Run.cas.h5 OK" ANSYS_Fluent_case_file))
)
```

In a last step, the working directory is cleaned up by

```
(define (CFD_7)
    (ti-menu-load-string "!mkdir ./post")
    (ti-menu-load-string (format #f "!mkdir ~a" CFD_post_dir))
    (ti-menu-load-string (format #f "!mv ./*.out ~a" CFD_post_dir))
    (ti-menu-load-string (format #f "!mv ./*.jpg ~a" CFD_post_dir))
    (ti-menu-load-string (format #f "!mv ./*_After_Run* ~a" ANSYS_Fluent_case_dir))
    (ti-menu-load-string (format #f "!mv ./*.trn ~a" ANSYS_Fluent_case_dir))
    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")
    (ti-menu-load-string "!rm  ./*.h5")
    (ti-menu-load-string "!rm  ./*.tiff")
    (ti-menu-load-string "!rm  ./*.tif")
    (ti-menu-load-string "!rm  ./fluent*")
    (ti-menu-load-string "!rm  ./log")
)
```

Instead of executing the scheme commands step by step, we could also run all of them by making use
of the utility functions `(CFD_run)` or `(CFD_run_post)` defined in the scheme file.
As a result, the folder structure is extended to

- /tutorials/mould_flow
    - /ansys_fluent
    - /libudf_cfd
    - /post
        - /CFD
    - /user_src


### 2. Creating an rCFD Database {#tutorial2}

As by now, we are able to run a conventional CFD simulation of mould flow.
Furthermore, we have extended the existing pure flow simulation by passive species propagation,
which will serve as numerical validation base for subsequent rCFD simulations.
In this sub-section, we will run conventional CFD simulations in order to generate a database for rCFD simulations.
For this purpose, we restart ANSYS Fluent in our working directory and load the control file **tutorial_rCFD_prep.scm**.
This scheme file essentially has the same structure as the control file for the pure CFD simulations.
Upon loading a set of scheme variables is defined.
Then `(rCFD_p1)` loads all necessary files into the working directory. Note that by

```
(ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
```

all source files of the rCFD core code are temporarily loaded into our working directory.
While the core code essentially contains all functionalities of the rCFD methodology,
the very realization (i.e. which rCFD functions are chosen) is controlled by **rCFD_user.h**
which is located in the sub-folder **user_src** of our working directory (cf. [Section 4](#tutorial4)).

```
(define (rCFD_p2)

    (ti-menu-load-string "!rm -r libudf_rcfd_prep")

    (ti-menu-load-string "/define/user-defined/compiled-functions compile
        libudf_rcfd_prep yes
        rCFD_library.c
        rCFD_C2C_prep.c
        \"\"
        rCFD.h
        rCFD_balance.h
        rCFD_defaults.h
        rCFD_dict.h
        rCFD_dump.h
        rCFD_fluent.h
        rCFD_free.h
        rCFD_globals.h
        rCFD_init.h
        rCFD_layer.h
        rCFD_library.h
        rCFD_macros.h
        rCFD_memory.h
        rCFD_parallel.h
        rCFD_post.h
        rCFD_prepare.h
        rCFD_report.h
        rCFD_run.h
        rCFD_shift.h
        rCFD_swap.h
        rCFD_topo.h
        rCFD_types.h
        rCFD_user.h
        rCFD_user_defaults.h
        rCFD_utilities.h
        \"\" "
    )
)
```

Similar to the pure CFD simulations, `(rCFD_p2)` compiles all the provided rCFD source files into the new library **libudf_rcfd_prep**
and `(rCFD_p3)` loads both – the ANSYS Fluent files and the two libraries (for pure CFD and for rCFD preparation).

```
(define (rCFD_p3)

    (ti-menu-load-string (format #f "/file/read-case ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
    (ti-menu-load-string "/define/user-defined/user-defined-memory 10 q" )
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_cfd\"")
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_prep\"")
    (ti-menu-load-string (format #f "/file/read-data ./~a.dat.h5 OK" ANSYS_Fluent_case_file))

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_prep\"")
)
```

Note that with the last scheme command all rCFD functions will be initialized for the purpose of database generation.

The next command `(rCFD_p4)` defines start positions for massless tracers (which are defined by the subsequent `(rCFD_p5)`).
By default, one tracer is started from each CFD cell.

```
(define (rCFD_p4)
    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_write_Tracer_Positions::libudf_rcfd_prep\"")
)
```

Once again, `(rCFD_p5)` collects a set of ANSYS Fluent specific settings – this time for the definition of tracer tracking.

```
(define (rCFD_p5)

    (ti-menu-load-string "/define/models/dpm/unsteady-tracking yes yes")

    (ti-menu-load-string "/define/models/dpm/injections/create-injection
        rcfd_tracer
        no yes file no
        \"./data/tmp/tracer_start_pos.inj\"
        no no yes
        \"rcfd_init_tracers::libudf_rcfd_prep\"
        no no
        0 9999"
    )

    (ti-menu-load-string "/define/materials/change-create
        tracer
        tracer
        yes
        constant 1.
        no"
    )

    (ti-menu-load-string "/define/models/dpm/injections/set-injection-properties
        rcfd_tracer rcfd_tracer
        no no no \"./data/tmp/tracer_start_pos.inj\"
        yes no 1 0.15
        no no no no 0 100000"
    )

    (ti-menu-load-string "/define/injection/injection-properties/set/pick-injections-to-set no rcfd_tracer")

    (ti-menu-load-string "/define/injection/injection-properties/set/physical-models/drag-parameters rcfd_no_standard_drag::libudf_rcfd_prep")

    (ti-menu-load-string "/define/models/dpm/user-defined
        \"rCFD_guide_Tracers::libudf_rcfd_prep\"
        \"none\"
        \"none\"
        \"rCFD_update_Tracers::libudf_rcfd_prep\"
        \"none\"
        15"
    )

    (ti-menu-load-string "/define/models/dpm/numerics/tracking-parameters 2000 no 5")

    (ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end
        \"rCFD_write_fields::libudf_rcfd_prep\"
        \"rCFD_write_C2Cs::libudf_rcfd_prep\"
        \"\""
    )
)
```

Note that the two last function calls control the generation of the rCFD database by regularly writing recurring field information
(e.g. local diffusivity fields are written to **data/local_diff**) and cell-to-cell shift patters (stored in **data/c2c**).
After all preparation settings are defined, `(rCFD_p6)` runs pure CFD simulations with concurrent build-up of the rCFD database
before `(rCFD_p7)` saves the ANSYS Fluent case state after monitoring.
The three remaining scheme commands `(rCFD_p8)`, `(rCFD_p9)` and `(rCFD_p10)` create a statistical recurrence path,
free all rCFD variables and clean up the working directory.
At this point, an rCFD database has been stored into the **data** directory and the resulting folder structure reads

- /tutorials/mould_flow
    - /ansys_fluent
    - /data
        - /c2c
        - /local_diff
        - /rec
        - /tmp
        - /user
        - /vof
    - /libudf_cfd
    - /libudf_rcfd_prep
    - /post
        - /CFD
    - /user_src


### 3. Running an rCFD Simulation {#tutorial3}

By now, we have successfully built a database for an rCFD simulation of mould flow.
In this section, we will actually run an rCFD simulation of step-wise grade change.
For this purpose, we load the control file **tutorial_rCFD_run.scm**.
This scheme file essentially has the same structure as the two control files we have presented above.
Upon loading, a set of scheme variables is defined.
Then `(rCFD_r1)` loads all necessary files into the working directory and `(rCFD_r2)` compiles the rCFD source code into **libudf_rcfd_run**.
Next, `(rCFD_r3)` reads the ANSYS Fluent files and initializes all rCFD functions for the purpose of run execution.
The subsequent command `(rCFD_r4)` actually reads the previously generated database before the rCFD run is executed by `(rCFD_r5)`.
As with pure CFD simulations, additional post-processing can be considered by `(rCFD_r5_post)`.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.scm}
(define (rCFD_r4)

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_read_DB::libudf_rcfd_run\"")
)

(define (rCFD_r5)

    (do ((i 0 (+ i  1))) ((= i  number_of_rCFD_episodes))
        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")
    )
)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Similar to the rCFD preparation step, the three remaining scheme commands `(rCFD_r6)`, `(rCFD_r7)` and `(rCFD_r8)` write
the resulting ANSYS Fluent files, free all rCFD memory and clean up the working directory.


### 4. Customizing an rCFD Simulation {#tutorial4}

In the last three sections we have seen how CFD and rCFD simulations are controlled by scheme files.
At some point, we mentioned that while **src** hosts the whole rCFD source code with all functionalities,
the actual realization can be customized by user input through **rCFD_user.h** located in the **user_src** sub-folder.
On top level, **rCFD_user.h** is organized into five sections, namely

1. user definitions,
2. user dictionaries,
3. user initialization,
4. user data access and
5. user function registration.


#### 4.1. User Definitions

In the first section,

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}
enum{
    steel,
    _number_of_phase_names
};
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

e.g. defines the number of phases (in this case, we consider only single-phase flow, hence we have only one entry).
Similarly,

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}
enum{
    c_new_steel,
    _number_of_data_names
};
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

defines the number of data fields we want to propagate (in this case we consider a step-wise grade change, with new steel entering from the inlet).
After a couple of other definitions,

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}
#if RP_NODE
static int _monitor_file_initialized = 0;
#endif
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

defines and initializes a global variable that indicates whether the monitor file should be opend in write mode or append mode.
The `#if` directive surrounding this section ensures that it is used only by compute nodes (cf. ANSYS Fluent Customization Manual).
Furthermore, this section defines two auxiliary functions

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}
int get_region_id(double* x)
int valid_region(int i_region)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

which will be used by case-specific post-processing (see `user_post()` function below)
to test if a given position is inside one of several predefined regions.


#### 4.2. User Dictionaries

In the second section, the main user settings are communicated to the rCFD core code via dictionary entries.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

void user_set_solver_dict(void *handle){

    rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.01);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 10);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 50);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "local_diff_on", 1);
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By means of the function `user_set_solver_dict()`, we overwrite default values for general solver settings
(default values are given [here](userdoc.html#solver_dict)).
The first line sets the global recurrence time-step to 0.01 seconds (thus overwriting the default value of 1 s).
The next line defines the number of pure CFD time-steps within an rCFD monitoring interval,
the third defines the number of frames stored in the database (which, in turn, defines the size of the database)
while the last entry just sets a flag to consider spatially inhomogeneous diffusion rather than just a global diffusion value.
Note that depending on the type of value we want to set, the `rcfd_set_dict_property()` function takes a different suffix,
i.e. `_r` for real (floating point) values, `_i` for integer numbers or `_s` for character strings.

In the next code sections, user entries are set for the [tracer dictionary](userdoc.html#tracer_dict)
(controlling the tracking of massless tracers) and the [recurrence dictionary](userdoc.html#rec_dict)
(controlling the calculation of the recurrence path).
Note that tracer tracking is considered only by compute nodes (hence, `#if RP_NODE` directive),
while for the calculation of the recurrence statistics also the host process is needed.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

void user_set_tracer_dict(void *handle) {
#if RP_NODE
    rcfd_set_dict_property_s(handle, "Tracer_Dict", -1, -1, -1, "format", "velocity_guided");
#endif
}

void user_set_rec_dict(void *handle) {

    rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "off_diagonal_band");
    rcfd_set_dict_property_i(handle, "Rec_Dict", -1, -1, -1, "off_diagonal_band_width", 20);
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The next two dictionaries consider the definition of [phases](userdoc.html#phase_dict)
(in rCFD each phase is associated with its own cell-to-cell shift patterns) and [data](userdoc.html#data_dict) fields.
Note that for concentration data, the rCFD algorithm takes care that species concentrations sum up to one per phase.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

void user_set_phase_dict(void *handle) {
#if RP_NODE
    rcfd_set_dict_property_i(handle, "Phase_Dict", -1, steel, -1, "number_of_data", 1);
    rcfd_set_dict_property_r(handle, "Phase_Dict", -1, steel, -1, "density", 7000.0);
#endif
}

void user_set_data_dict(void *handle) {
#if RP_NODE
    rcfd_set_dict_property_s(handle, "Data_Dict", -1, steel, c_new_steel, "type", "concentration");
#endif
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Finally, the topological dictionaries ([cells](userdoc.html#cell_dict) and [faces](userdoc.html#face_dict))
used in `user_set_cell_dict()` and `user_set_face_dict()` align the rCFD grid topology to ANSYS Fluent's grid topology.

A complete list of configurable dictionary entries can be found in the [User Documentation](userdoc.html#dictionaries) section of this manual.


#### 4.3. User Initialization

In the third section of **rCFD_user.h**, we define initial values for the data fields under consideration.
Basically, we loop over all cells and depending on the cell's spatial position we define the steel as being 'new steel' (inlet region).
Here, we implicitly assume 'old steel' wherever the concentration of 'new steel' is zero.

Note that internal rCFD variables (like the array of cell center positions or the array of steel data) can be accessed via getter and
setter functions of the rCFD library interface.
A complete list of these functions (and thus of accessible variables) can be found in the source code documentation of rCFD_library.c.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

void user_init_data(void *handle, const short i_layer) {

    // local vars

    int     i_cell;
    int     int_cell_count  = rcfd_get_int_cell_count(handle, i_layer);
    double  radius;
    double  **cell_center   = rcfd_get_cell_center(handle, i_layer);
    double  **steel_data    = rcfd_get_cell_data(handle, i_layer, steel);

    // initialize data fields

    for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

        radius = sqrt(cell_center[i_cell][0] * cell_center[i_cell][0] +
                  cell_center[i_cell][2] * cell_center[i_cell][2]);

        if((radius < _SEN_radius) && (cell_center[i_cell][1] > _y_top)){

            steel_data[i_cell][c_new_steel] =    1.0;
        }
        else{

            steel_data[i_cell][c_new_steel] =    0.0;
        }
    }

    rcfd_report0(handle, RCFD_REPORT_INFO, "user_init_data");
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Finally, the `rcfd_report0()` command writes an information to the output stream of compute node-0.

#### 4.4. User Data Access

In the present case, the next section of **rCFD_user.h** contains two functions:
While the `user_access_data­_after_swap()` function updates boundary data values and associated global balances,
the `user_post()` function allows for case-specific post-processing.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

void user_access_data_after_swap(void *handle, const short i_phase){

    // local vars ...

    int     i_layer         = rcfd_get_current_layer(handle);
    int     int_cell_count  = rcfd_get_int_cell_count(handle, i_layer);
    double  global_timestep = rcfd_get_global_timestep(handle);
    double  steel_density   = rcfd_get_phase_density(handle, steel);
    double  *cell_volume    = rcfd_get_cell_volume(handle, i_layer);
    double  **cell_center   = rcfd_get_cell_center(handle, i_layer);
    double  **steel_data    = rcfd_get_cell_data(handle, i_layer, steel);

    // inflow
    ...

    // outflow
    ...
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At the beginning of any `user_access_data_*()` function, we have to access internal rCFD variables by dedicated getter functions.
Once this is done we can read and alter corresponding cell values.
After each rCFD run (i.e. a sequence of cell-to-cell shifts and face swaps), we can for instance define the incoming data values:

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

// inflow

local_inflow_volume = 0.0;

for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

    radius = sqrt(cell_center[i_cell][0] * cell_center[i_cell][0] + cell_center[i_cell][2] * cell_center[i_cell][2]);

    if((radius < _SEN_radius) && (cell_center[i_cell][1] > _y_top)){

        steel_data[i_cell][c_new_steel] = 1.0;
    }

    local_inflow_volume  +=  cell_volume[i_cell];
}

global_inflow_volume = PRF_GRSUM1(local_inflow_volume);

if(global_inflow_volume > 0.0){

    local_inflow_volume_share = local_inflow_volume / global_inflow_volume;

    rcfd_set_balance_mass_source_one(handle, steel, c_new_steel, _though_flow * local_inflow_volume_share * global_timestep);
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In the first loop over all (internal) cells in the above code section, steel data values are reset for the inlet region
(similar to initialization, since we assume a constant inflow of 'new steel').
In addition, the local (i.e. per compute node) inflow volume is accumulated.
If one compute node contributes to the inlet section, the very node's mass balance is adapted
by adding a corresponding mass source via `rcfd_set_balance_mass_source_one()`.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

// outflow

for(i_cell = 0; i_cell < int_cell_count; ++i_cell){

    if(cell_center[i_cell][1] < _y_bottom){

        local_mass = cell_volume[i_cell] * steel_density;

        rcfd_modify_balance_mass_source_one(handle, steel, c_new_steel, -steel_data[i_cell][c_new_steel] * local_mass);

        steel_data[i_cell][c_new_steel] = 0.0;
    }
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At the outflow region, we accumulate the outgoing species mass into a corresponding (negative) mass source
and zero the corresponding data values.

The second function in this section of **rCFD_user.h** post-processes the evolving data fields by extracting
and writing specific information (i.e. soft sensing the vast data field) and transferring the data field
to ANSYS Fluent's UDMI fields for further graphical post-processing.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

void user_post(void *handle) {

    // local vars ...

    i_layer = 0;
    i_phase = steel;

    int_cell_count  = rcfd_get_int_cell_count (handle, i_layer);
    phase_data_count= rcfd_get_phase_data_count (handle, i_phase);
    steel_density   = rcfd_get_phase_density (handle, i_phase);
    cell_volume     = rcfd_get_cell_volume (handle, i_layer);
    cell_center     = rcfd_get_cell_center (handle, i_layer);
    steel_data      = rcfd_get_cell_data (handle, i_layer, i_phase);

    // 1. initialize local vars
    ...

    // 2. calculate mass, mean_conc per region
    ...

    // 3. calculate mean_conc_fluc per region
    ...

    // 4. node-0 writes monitor
    ...

    // 5. nodes write species conc to UDMI
    ...
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Once again, this function starts with retrieving all relevant rCFD variables.
The subsequent code sections 1 to 3 evaluate concentration values of 'new steel' in different regions of the mould
(we abstain from detailing these sections because they are not rCFD-specific).

In code section 4, compute node zero writes these soft sensor values to a monitoring file.

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

// 4. node-0 writes monitor

if(myid == 0){

    if(_monitor_file_initialized == 0){

        f_out = fopen(_monitor_file_name, "w");
        _monitor_file_initialized = 1;
    }
    else{
        f_out = fopen(_monitor_file_name, "a");
    }

    if(!f_out){

        rcfd_report0(handle, RCFD_REPORT_ERROR, "user_post: Could not open %s", _monitor_file_name);
        return;
    }

    fprintf(f_out, "%e ", rcfd_get_time(handle));

    for(i_region = 0; i_region < _number_of_regions; i_region++){

        for(i_data = 0; i_data < phase_data_count; ++i_data){

            fprintf(f_out, "%e %e ", mean_conc[i_region][i_data], mean_conc_fluc[i_region][i_data]);
        }
    }

    fprintf(f_out, "\n");

    fclose(f_out);
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Note that we open our monitoring file in write mode upon first call and in append mode at any subsequent call.

Finally, code section 5 writes the rCFD data field to corresponding ANSYS Fluent UDMI memory fields
(for further graphical post-processing)

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

// 5. nodes write species conc to UDMI

thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_fluent_cell, t){

    i_thread = Fluent_Topo->global_cell_thread_id[THREAD_ID(t)];

    i_cell = Fluent_Topo->global_cell_id[i_thread][i_fluent_cell];

    i_UDMI = 0;     /* start index */

    i_phase = steel;

    for(i_data = 0; i_data < phase_data_count; ++i_data){

        C_UDMI(i_fluent_cell, t, (i_UDMI + i_data)) = steel_data[i_cell][i_data];
    }

}end_c_loop_int(i_fluent_cell, t)}}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Here, we loop over ANSYS Fluent's cell thread and assign each ANSYS Fluent cell a corresponding rCFD data value.
Note that this code is written for an arbitrary number of data fields (we have just one).


#### 4.5. User Function Registration

In the remaining section of **rCFD_user.h** we have to register the functions, we used in order to control our rCFD simulation.
In our case this reads

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

void user_register_functions(void *handle) {

    REGISTER_RCFD_UDF( user_set_solver_dict );
    REGISTER_RCFD_UDF( user_set_phase_dict );
    REGISTER_RCFD_UDF( user_set_tracer_dict );
    REGISTER_RCFD_UDF( user_set_rec_dict );
    REGISTER_RCFD_UDF( user_set_cell_dict );
    REGISTER_RCFD_UDF( user_set_face_dict );
    REGISTER_RCFD_UDF( user_set_data_dict );
    REGISTER_RCFD_UDF( user_init_data );
    REGISTER_RCFD_UDF( user_access_data_after_swap );
    REGISTER_RCFD_UDF( user_post );
}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

where `REGISTER_RCFD_UDF` is a macro shortcut calling `rcfd_register_user_function()`.
For further details on registering user-defined functions and a complete list of registrable functions we refer to
the corresponding section in the [User Documentation](userdoc.html#register_user_defined_functions) part of this manual.


### 5. Conclusion {#tutorial5}

In order to run rCFD simulations, pure (conventional) CFD simulations have to be performed first to establish a database.
In this user tutorial, we presented three high-level scheme files, which control

1. pure CFD simulations for the purpose of producing numerical validation data,
2. tracer augmented pure CFD simulation for the purpose of generating an rCFD database, as well as
3. rCFD simulation runs.

Furthermore, we presented a code-level user input file, which controls rCFD simulations by

1. user definitions
2. user dictionary settings
3. user data initialization
4. user data access (boundary conditions and soft sensing)
5. user function registration

While we presented this step-by-step approach just for the example of mould flow, the methodical approach remains the same
for all other examples given in this repository.
Congratulations – you just cleared the first hurdle on the way to mastering rCFD!


