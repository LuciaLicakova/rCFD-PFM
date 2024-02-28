;; (C)  2023 
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at 


(define ANSYS_Fluent_case_dir   "./ansys_fluent")

(define ANSYS_Fluent_case_file  "mould_3M")

(define rCFD_src_dir  "../../src")

(define rCFD_user_src_dir   "./user_src")

(define simulation_timestep_width   0.001)

(define monitoring_timesteps        1100)   ;; 2500/1000 represents 2.5/1 seconds - hence, 250/100 frames at dt_rec = 0.01
;;(define monitoring_timesteps      30) ;; 1500 represents 1.5 seconds - hence, 100 frames at dt_rec = 0.015

(define i 0)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p1)       ;; load all into main folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    (ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    
    (ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
    
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_user_src_dir))
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p2)       ;; compile everything into libudf_rcfd_prep
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "!rm -r libudf_rcfd_prep")

    (ti-menu-load-string "!mv  ./rCFD_user_prep.h ./rCFD_user.h")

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
        rCFD_report.h
        rCFD_run.h
        rCFD_shift.h
        rCFD_swap.h
        rCFD_topo.h
        rCFD_types.h
        rCFD_user.h
        rCFD_user_defaults.h
        rCFD_utilities.h
        \"\" ")

    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")   
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p3)       ;; load start file, allocate UDMI's, load libudf_rcfd_prep and init rCFD vars
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/read-case ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
    
    (ti-menu-load-string "/define/user-defined/user-defined-memory 50 q" )
    
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_cfd\"")
    
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_prep\"")
    
    (ti-menu-load-string (format #f "/file/read-data ./~a.dat.h5 OK" ANSYS_Fluent_case_file))
  
    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_prep\"")
    
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p4)       ;; write tracer_start_pos
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_write_Tracer_Positions::libudf_rcfd_prep\"")
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p5a)       ;; define anysy_fluent model settings for discrete phase,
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
        anthracite 
        tracer 
        yes
        constant 7000. 
        no 
        yes"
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
    
    ;;(ti-menu-load-string "/define/models/dpm/numerics/tracking-parameters 2000 no 5")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p5b)      ;; settings for calibration, ANSYS_Fluent_case_file = "mould_3M"
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/user-defined-scalars 
        3 no no
        yes \"mass flow rate\" \"default\"
        yes \"mass flow rate\" \"default\"
        yes \"mass flow rate\" \"default\"")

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

    (ti-menu-load-string "/define/boundary-conditions/set/pressure-inlet
        p_in ()
        uds 
            yes yes \"udf\" \"rCFD_calibration_bc::libudf_rcfd_prep\"
            yes yes \"udf\" \"rCFD_calibration_bc::libudf_rcfd_prep\"
            yes yes \"udf\" \"rCFD_calibration_bc::libudf_rcfd_prep\"
            q"
    )

    (ti-menu-load-string "/define/boundary-conditions/set/pressure-inlet
        p_in ()
        uds-bc 
            no yes
            no yes
            no yes
            q"
    )   
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_p6)       ;; run CFD for monitoring
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end
        \"rCFD_write_fields::libudf_rcfd_prep\"
        \"rCFD_generate_calibration_fields::libudf_rcfd_prep\"
        \"rCFD_generate_shifts_from_displacement::libudf_rcfd_prep\"
        \"rCFD_calibrate_C2Cs::libudf_rcfd_prep\"
        \"rCFD_write_C2Cs::libudf_rcfd_prep\"
        \"\""
    )
;
;;        \"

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

    (ti-menu-load-string "!mkdir  ./data/cal")
    (ti-menu-load-string "!mv  ./cal* ./data/cal/")
    
    (ti-menu-load-string "!mv  ./*.h5 ./ansys_fluent/")

    (ti-menu-load-string "!mv  ./*.trn ./data/")
    
    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")
    (ti-menu-load-string "!rm  ./fluent*")
    (ti-menu-load-string "!rm  ./log")
    (ti-menu-load-string "!rm  ./tmp*")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_prep)     ;; run all for preparation
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
    
    
    (set! ANSYS_Fluent_case_file  "mould_3M")

    (rCFD_p1)
    (rCFD_p2)
    (rCFD_p3)
    ;;(rCFD_p4)
    ;;(rCFD_p5a)
    (rCFD_p5b)

    (set! simulation_timestep_width   0.001)

    (set! monitoring_timesteps  1030)   ;; 1030/530 = 10 TSt/frame * 100/50 frames + 3 * 10 
    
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
    ;;(rCFD_p10)

)

