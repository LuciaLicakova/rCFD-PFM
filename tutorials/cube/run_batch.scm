;; (C)  2022
;;  Daniel Queteschiner
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at
;;
(define rCFD_src_dir  "../../src")
(define rCFD_user_src_dir  "./user_src")
(define ANSYS_Fluent_case_dir "./ansys_fluent")
(define ANSYS_Fluent_case_file  "Cube_1.2M_fullCFD_t=2.5s")
(define number_of_Timesteps_for_rCFD_analyse_CFD 1)
(define ANSYS_Fluent_simulation_timestep 0.0002)
(define ANSYS_Fluent_number_of_simulation_timesteps 370)
(define number_of_rCFD_episodes 100)
(define i 0)
;;
(ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))
(ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))
(ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
(ti-menu-load-string "!rm -r libudf_rcfd_run")
;;
(ti-menu-load-string "/define/user-defined/compiled-functions compile
    libudf_rcfd_run
    yes
    rCFD_library.c
    rCFD_C2C_run.c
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
;;(ti-menu-load-string (format #f "/file/read-case-data ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
(ti-menu-load-string (format #f "/file/read-case-data ./~a.cas.h5" ANSYS_Fluent_case_file))
(ti-menu-load-string "/define/user-defined/user-defined-memory 30 q" )
(ti-menu-load-string "/define/user-defined/user-defined-node-memory 2 q" )
(ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_run\"")
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_run\"")
;;
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_read_DB::libudf_rcfd_run\"")
;;
(do ((i  0 (+ i  1)))
    ((= i  number_of_rCFD_episodes))
    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")
)
;;
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_free_all::libudf_rcfd_run\"")
(ti-menu-load-string "/define/injections/delete-injection rcfd_tracer")
;;
(ti-menu-load-string "!mv ./Run.trn ./post")
(ti-menu-load-string "!rm  ./*.c")
(ti-menu-load-string "!rm  ./*.h")
(ti-menu-load-string "!rm  ./*.h5")
(ti-menu-load-string "!rm  ./fluent*")
(ti-menu-load-string "!rm  ./log")
;;
(ti-menu-load-string "/exit OK")

