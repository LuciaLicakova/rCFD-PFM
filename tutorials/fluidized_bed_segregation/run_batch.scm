;; (C)  2022
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at
;;
(define rCFD_src_dir  "../../src")
(define rCFD_user_src_dir  "./user_src")
(define ANSYS_Fluent_case_dir "./ansys_fluent")
(define ANSYS_Fluent_case_file  "quad_80k")

(ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))
(ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))
;;
(ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
(ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
(ti-menu-load-string (format  #f "!mv ./rCFD_user_batch.h ./rCFD_user.h"))
(ti-menu-load-string "!rm -r libudf_rcfd_run")
;;
;; fluent_has_compiled lets the compile-scheme know if any udf has already been compiled
;; to enable recompilation
(if (not (symbol-bound? 'fluent_has_compiled (the-environment)))
    (begin
        (define fluent_has_compiled #f)
        (define fluent_has_compiled_headers #f)
    )
)
;; load compile scheme
(load (format  #f "~a/rCFD_C2C_run_compile.scm" rCFD_src_dir) )
;;
(ti-menu-load-string (format #f "/file/read-case-data ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
(ti-menu-load-string "/define/user-defined/user-defined-memory 30 q" )
(ti-menu-load-string "/define/user-defined/user-defined-node-memory 2 q" )
(ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_run\"")
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_run\"")
;;
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_read_DB::libudf_rcfd_run\"")
;;
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")
;;
(ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_free_all::libudf_rcfd_run\"")
;;
(ti-menu-load-string "!mv ./run_batch.trn ./post")
(ti-menu-load-string "!rm -r ./*.c")
(ti-menu-load-string "!rm -r ./*.h")
(ti-menu-load-string "!rm -r ./*.h5")
(ti-menu-load-string "!rm -r ./log")
(ti-menu-load-string "!rm -r ./*.log")
(ti-menu-load-string "!rm -r ./*.trn")
(ti-menu-load-string "!rm -r ./*.sh")
;;
(ti-menu-load-string "/exit OK")

