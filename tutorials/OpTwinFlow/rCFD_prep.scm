;; (C)  2023
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at

(define ANSYS_Fluent_dir    "./ansys_fluent")

(define ANSYS_Fluent_case_file  "CFD_2.5M_dynLES_t=156s")

(define rCFD_src_dir  "../../src")

(define rCFD_user_src_dir   "./user_src")

(define rCFD_data_dir   "./data")

(define simulation_timestep_width   0.01)

(define monitoring_timesteps        100)

(define i 0)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p1)       ;; load all into main folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_dir ANSYS_Fluent_case_file))
    (ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_dir ANSYS_Fluent_case_file))

    (ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
    
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_user_src_dir))
    
    (ti-menu-load-string "!mv rCFD_C2C_prep_user.c rCFD_C2C_prep.c")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p2)       ;; compile everything into libudf_rcfd_prep
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "!rm -r libudf_rcfd_prep")
    
    (ti-menu-load-string "/define/user-defined/compiled-functions compile
        libudf_rcfd_prep
        yes
        rCFD_library.c
        rCFD_C2C_prep.c
        \"\"
        rCFD.h
        rCFD_balance.h
        rCFD_defaults.h
        rCFD_dict.h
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
        rCFD_run.h
        rCFD_shift.h
        rCFD_swap.h
        rCFD_topo.h
        rCFD_types.h
        rCFD_user.h
        rCFD_user_defaults.h
        rh_plant.h
        \"\" ")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p3)       ;; load start file, allocate UDMI's, load libudf_rcfd_prep and init rCFD vars
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/read-case ./~a.cas.h5 OK" ANSYS_Fluent_case_file))

    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_prep\"")

    (ti-menu-load-string (format #f "/file/read-data ./~a.dat.h5 OK" ANSYS_Fluent_case_file))

    (ti-menu-load-string "/define/user-defined/user-defined-memory 50 q" )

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
        \"adjust_gas_velocity::libudf_rh\"
        \"init_bubble_UDMI::libudf_rh\"
        \"remove_gas_from_steel::libudf_rh\"
        \"write_circ_rate::libudf_rh\"
        \"adjust_mass::libudf_rh\"
        \"rCFD_write_fields::libudf_rcfd_prep\"
        \"rCFD_write_C2Cs::libudf_rcfd_prep\"
        \"\""
    )

    (ti-menu-load-string (format #f "/file/write-case-data ./~a_Before_Monitoring.cas.h5 OK" ANSYS_Fluent_case_file))
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p5a)      ;; define anysy_fluent model settings for species (calibration)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end 
                        \"setDPMvalues::libudf_cfd\" 
                        \"DPM_4way_coupling::libudf_cfd\" 
                        \"VOF_LES_values::libudf_cfd\" 
                        \"limit_vel::libudf_cfd\"
                        \"limit_gas_in_melt::libudf_cfd\"
                        \"adjust_global_steel_mass::libudf_cfd\"
                        \"run_calibration::libudf_cfd\"
                        \"rCFD_write_fields::libudf_rcfd_prep\"
                        \"rCFD_write_C2Cs::libudf_rcfd_prep\"
                        \"\"")

    (ti-menu-load-string "/define/materials/change-create metal metal_cal_x
        no no no no no no no  no")
    
    (ti-menu-load-string "/define/materials/change-create metal metal_cal_y
        no no no no no no no  no")

    (ti-menu-load-string "/define/materials/change-create metal metal_cal_z
        no no no no no no no  no")
    
    (ti-menu-load-string "/define/models/species-transport? yes") 
    
    (ti-menu-load-string "/define/models/species/species-transport? yes mixture-template gas") 
    
    (ti-menu-load-string "/define/materials/change-create mixture-template metal_cal_mix
        yes 4 metal_cal_x metal_cal_y metal_cal_z metal 
        0 0
        yes volume-weighted-mixing-law
        no
        no
        yes constant 0.05
        yes constant-dilute-appx 1 1e-10
        no yes")
        
    (ti-menu-load-string "/define/models/energy? no")
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p6)       ;; run CFD for monitoring
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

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
    
    (ti-menu-load-string "!mkdir ./data/cal")
    
    (ti-menu-load-string "!mv cal* ./data/cal")

    (ti-menu-load-string "!rm udf*")

)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_prep_2.5M_50f)     ;; run all for preparation
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! ANSYS_Fluent_case_file  "CFD_2.5M_dynLES_t=156s")

    (rCFD_p1)
    (rCFD_p2)
    (rCFD_p3)
    (rCFD_p4)
    (rCFD_p5)
    
    (set! simulation_timestep_width   0.01)
    
    (set! monitoring_timesteps        530)      ;; 550 = 10 TSt/frame * 50 frames + 3 * 10
    
    (rCFD_p6)
    (rCFD_p7)
    (rCFD_p8)
    (rCFD_p9)
    (rCFD_p10)
    
    (ti-menu-load-string "!cp -R  ./data ./data_2.5M_50f")
    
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

