;; (C)  2022
;;  Daniel Queteschiner
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at

(define number_of_processors 24)
(define rCFD_src_dir  "../../src")
(define rCFD_user_src_dir  "./user_src")
(define ANSYS_Fluent_case_dir "./ansys_fluent")
(define ANSYS_Fluent_case_file_ip  "copper_conv_380k_t=163")
(define ANSYS_Fluent_case_file  "copper_conv_380k_rCFD_prep")
(define number_of_Timesteps_for_rCFD_analyse_CFD 5)
(define ANSYS_Fluent_simulation_timestep 0.001)
(define number_of_CFD_episodes 200)
(define number_of_timesteps_for_CFD_episode 20)
(define number_of_rCFD_prep_episodes 110)   ;; just more than number_of_frames (100)
(define ANSYS_Fluent_prep_timestep 0.019)   ;; just smaller than rCFD time-step (0.02)
(define i 0)
;;
;; create ip files
(ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file_ip))
(ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file_ip))
(ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_user_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
;;
(ti-menu-load-string "/define/user-defined/compiled-functions compile
    libudf_cfd
    yes
    adjust_air_vel.c
    adjust_mass.c
    bubbles.c
    drag_singh_dp.c
    init_vof.c
    react.c
    CFD_user.c
    \"\"
    slopping.h
    \"\" "
)
;;
(ti-menu-load-string (format #f "/file/read-case ./~a.cas.h5 OK" ANSYS_Fluent_case_file_ip))
(ti-menu-load-string "/define/user-defined/user-defined-memory 50 q" )
(ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_cfd\"")
(ti-menu-load-string (format #f "/file/read-data ./~a.dat.h5 OK" ANSYS_Fluent_case_file_ip))
;;
;; CFD_reset has to be called before CFD_monitor
(ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end
    \"init_bubble_UDMI::libudf_cfd\"
    \"adjust_reaction_rates::libudf_cfd\"
    \"adjust_mass_three_phase::libudf_cfd\"
    \"CFD_write_ip_at_end::libudf_cfd\"
    \"\""
)
;;
(do  ((i  0 (+ i  1)))
    ((= i  number_of_CFD_episodes))
    (ti-menu-load-string (format #f "/solve/set/time-step ~d" ANSYS_Fluent_simulation_timestep))
    (ti-menu-load-string (format #f "/solve/dual-time-iterate ~d 30" number_of_timesteps_for_CFD_episode))
)
;;
;; clean-up folder
(ti-menu-load-string "!rm  ./*.c")
(ti-menu-load-string "!rm  ./*.h")
(ti-menu-load-string "!rm  ./*.h5")
(ti-menu-load-string "!rm  ./fluent*")
(ti-menu-load-string "!rm  ./log")
;; end creation of ip files
;;
;; prepare rCFD
(ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))
(ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))
(ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
(ti-menu-load-string "!rm -r libudf_rcfd_prep")
;;
(ti-menu-load-string "/define/user-defined/compiled-functions compile
    libudf_rcfd_prep
    yes
    yes
    rCFD_library.c
    rCFD_C2C_prep.c
    \"\"
    yes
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
    rCFD_report.h
    rCFD_run.h
    rCFD_shift.h
    rCFD_swap.h
    rCFD_topo.h
    rCFD_types.h
    rCFD_user.h
    rCFD_user_defaults.h
    \"\" "
)
;;
(ti-menu-load-string (format #f "/file/read-case-data ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
(ti-menu-load-string "/define/user-defined/user-defined-memory 50 q" )
(ti-menu-load-string "/define/user-defined/user-defined-node-memory 2 q" )
(ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_prep\"")
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_prep\"")
;;
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_write_Tracer_Positions::libudf_rcfd_prep\"")
;;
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
(ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end
    \"rCFD_write_fields::libudf_rcfd_prep\"
    \"rCFD_write_C2Cs::libudf_rcfd_prep\"
    \"\""
)
(ti-menu-load-string (format #f "/file/write-case-data ./data/tmp/~a_Before_Monitoring.cas.h5 OK" ANSYS_Fluent_case_file))
;;
(ti-menu-load-string (format #f "!cp ./data/ip/~05d.ip ./data.ip" 0 ))
(ti-menu-load-string "/file/interpolate/read-data data.ip")
(do  ((i  1 (+ i  1)))
    ((= i  number_of_rCFD_prep_episodes))
    (ti-menu-load-string (format #f "/solve/set/time-step ~d" ANSYS_Fluent_prep_timestep))
    (ti-menu-load-string (format #f "/solve/dual-time-iterate ~d 1" 1))
    (ti-menu-load-string (format #f "!cp ./data/ip/~05d.ip ./data.ip" i ))
    (ti-menu-load-string "/file/interpolate/read-data yes data.ip")
)
;;
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_write_Rec::libudf_rcfd_prep\"")
;;
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_free_all::libudf_rcfd_prep\"")
(ti-menu-load-string "/define/injections/delete-injection rcfd_tracer")
;;
(ti-menu-load-string "!rm -r ./*.c")
(ti-menu-load-string "!rm -r ./*.h")
(ti-menu-load-string "!rm -r ./*.h5")
(ti-menu-load-string "!rm  ./fluent*")
(ti-menu-load-string "!rm  ./log")
;;
(ti-menu-load-string "/exit OK")

