;; (C)  2023
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at

(define ANSYS_Fluent_dir    "./ansys_fluent")

(define ANSYS_Fluent_case_file  "CFD_2.5M_dynLES_t=156s")

(define rCFD_src_dir  "../../src")

(define rCFD_third_party_dir  "../../third-party")

(define rCFD_user_src_dir   "./user_src")

(define rCFD_data_dir   "./data")

(define simulation_timestep_width 0.01)

(define monitoring_timesteps 100)

(define i 0)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p1)       ;; load all into main folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_dir ANSYS_Fluent_case_file))
    (ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_dir ANSYS_Fluent_case_file))

    (ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))

    (ti-menu-load-string (format  #f "!cp ~a/tomlc17/*.c ." rCFD_third_party_dir))
    (ti-menu-load-string (format  #f "!cp ~a/tomlc17/*.h ." rCFD_third_party_dir))

    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_user_src_dir))

    (ti-menu-load-string "!mv ./rCFD_user.h /rCFD_user_orig.h")
    (ti-menu-load-string (format  #f "!cp ~a/CFD_specific/rh_plant.h ." rCFD_user_src_dir))

    (ti-menu-load-string "!cat ./rh_plant.h ./rCFD_user_orig.h >> ./rCFD_user.h")
)

;; fluent_has_compiled lets the compile-scheme know if any udf has already been compiled
;; to enable recompilation
(if (not (symbol-bound? 'fluent_has_compiled (the-environment)))
    (begin
        (define fluent_has_compiled #f)
        (define fluent_has_compiled_headers #f)
    )
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p2)       ;; compile everything into libudf_rcfd_prep
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "!rm -r libudf_rcfd_prep")

    ;;(ti-menu-load-string "!mv rCFD_C2C_prep_user.c rCFD_C2C_prep.c")

    (load (format  #f "~a/rCFD_C2C_prep_compile.scm" rCFD_src_dir) )
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p3)       ;; load start file, allocate UDMI's, load libudf_rcfd_prep and init rCFD vars
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/read-case ./~a.cas.h5 OK" ANSYS_Fluent_case_file))

    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_prep\"")

    (ti-menu-load-string (format #f "/file/read-data ./~a.dat.h5 OK" ANSYS_Fluent_case_file))

    (ti-menu-load-string "/define/user-defined/user-defined-memory 50 q" )

    (ti-menu-load-string "/define/user-defined/user-defined-node-memory 2 q" )

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_prep\"")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p4)       ;; write tracer_start_pos
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_write_Tracer_Positions::libudf_rcfd_prep\"")
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p5)       ;; define anysy_fluent model settings for discrete phase (tracers)
                        ;; write intermediate fluent file
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    ;; Note: injection name "rcfd_tracer" must not be already defined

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
        part_bubble
        tracer_material
        yes
        constant 7800.
        no
        no"
    )

    (ti-menu-load-string "/define/models/dpm/injections/set-injection-properties
        rcfd_tracer rcfd_tracer
        no no
        yes tracer_material
        \"./data/tmp/tracer_start_pos.inj\"
        no no
        yes \"rcfd_init_tracers::libudf_rcfd_prep\"
        no no 0 100000"
    )

    (ti-menu-load-string "/define/injection/injection-properties/set/pick-injections-to-set no rcfd_tracer () no")
    (ti-menu-load-string "/define/injection/injection-properties/set/physical-models/drag-parameters rcfd_no_standard_drag::libudf_rcfd_prep")

    (ti-menu-load-string "/define/models/dpm/user-defined
        \"rCFD_guide_Tracers::libudf_rcfd_prep\"
        \"none\"
        \"none\"
        \"rCFD_update_Tracers::libudf_rcfd_prep\"
        \"none\"
        21"
    )

    (ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end
        \"adjust_gas_vel::libudf_rh\"
        \"init_bubble_UDMI::libudf_rh\"
        \"remove_gas_from_steel::libudf_rh\"
        \"write_circ_rate::libudf_rh\"
        \"adjust_mass::libudf_rh\"
        \"rCFD_execute_at_end::libudf_rcfd_prep\"
        \"\""
    )

    (ti-menu-load-string (format #f "/file/write-case-data ./~a_Before_Monitoring.cas.h5 OK" ANSYS_Fluent_case_file))
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p5b)      ;; settings for calibration
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/user-defined-scalars
        3 no no
        ph-steel yes \"mass flow rate\" \"default\"
        ph-steel yes \"mass flow rate\" \"default\"
        ph-steel yes \"mass flow rate\" \"default\"")

    (ti-menu-load-string "/define/materials/change-create steel steel
        no no no no no no
        yes defined-per-uds
        0 constant 1e-10
        1 constant 1e-10
        2 constant 1e-10
        -1
        no")

    (ti-menu-load-string "/solve/set/discretization-scheme/
        uds-0 1
        uds-1 1
        uds-2 1")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p6)       ;; run CFD for monitoring
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end
        \"adjust_gas_vel::libudf_rh\"
        \"init_bubble_UDMI::libudf_rh\"
        \"remove_gas_from_steel::libudf_rh\"
        \"write_circ_rate::libudf_rh\"
        \"adjust_mass::libudf_rh\"
        \"rCFD_execute_at_end::libudf_rcfd_prep\"
        \"\""
    )
    ;;\"rCFD_calibrate_C2Cs::libudf_rcfd_prep\"

    (ti-menu-load-string (format #f "/solve/set/time-step ~d" simulation_timestep_width))
    (ti-menu-load-string (format #f "/solve/dual-time-iterate ~d 30" monitoring_timesteps))
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p7)       ;; write file
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/write-case-data ./~a_After_Monitoring.cas.h5 OK" ANSYS_Fluent_case_file))
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p8)       ;; analyze and write recurrence path,
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_write_Rec::libudf_rcfd_prep\"")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p9)      ;; free memory
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_free_all::libudf_rcfd_prep\"")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p10)     ;; clean-up folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "!mv  ./*.h5 ~a" ANSYS_Fluent_dir))

    (ti-menu-load-string (format #f "!mv  ./*.trn ~a" rCFD_data_dir))

    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")

    (ti-menu-load-string "!rm  ./log")
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_prep)     ;; run all for preparation
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! ANSYS_Fluent_case_file  "CFD_2.5M_dynLES_t=156s")

    (rCFD_p1)
    (rCFD_p2)
    (rCFD_p3)
    ;;(rCFD_p4)
    ;;(rCFD_p5)

    (rCFD_p5b)

    (set! simulation_timestep_width   0.01)

    (set! monitoring_timesteps        530)      ;; 530 = 10 TSt/frame * 50 frames + 3 * 10

    (rCFD_p6)
    (rCFD_p7)
    (rCFD_p8)
    (rCFD_p9)
    (rCFD_p10)
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_rec)      ;; create jump path
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (rCFD_p1)
    (rCFD_p2)
    (rCFD_p3)

    (rCFD_p8)
    (rCFD_p9)
    (rCFD_p10)

)

