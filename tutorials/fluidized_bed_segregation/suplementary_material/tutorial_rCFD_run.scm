;; (C)  2023 
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at 


(define rCFD_src_dir  "../../src")

(define rCFD_user_src_dir  "./user_src")

(define rCFD_data_scratch_dir  "/scratch/k3b02/k3b1570/rCFD_data/tutorials/fluidized_bed_segregation")

(define rCFD_data_case_dir "I110_114")

(define rCFD_data_case "BD")

(define rCFD_ref_case "BD")

(define rCFD_post_case "BD")
 
(define ANSYS_Fluent_case_dir "./ansys_fluent")

(define ANSYS_Fluent_case_file  "quad_80k")

(define number_of_rCFD_episodes 496)    ;; i.e. number of frames for replay case

(define i_run 0)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R1)       ;; load source files
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    (ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))

    (ti-menu-load-string (format  #f "!cp ~a/rCFD_C2C_run.c ." rCFD_src_dir))
    
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
    
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))
    
    (ti-menu-load-string "!rm -r libudf_rcfd_run")      
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R2)       ;; load data from scratch
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    ;; rCFD database
    (ti-menu-load-string "!rm ./data/c2c/*")

    (ti-menu-load-string (format  #f "!cp ~a/~a~a/c2c/* ./data/c2c" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case)) 

    (ti-menu-load-string "!rm ./data/vof/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/vof/* ./data/vof" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))

    (ti-menu-load-string "!rm ./data/rec/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/rec/* ./data/rec" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))

    ;; ref data
    (ti-menu-load-string "!rm ./data/ip/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/ip/ref* ./data/ip" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_ref_case))  
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R3)       ;; compile everything into libudf_rcfd_run
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    ;; rCFD_user.h has to be set prior to (rCFD_R3), see e.g. (rCFD_run_replay)
    
    (ti-menu-load-string "/define/user-defined/compiled-functions compile 
        libudf_rcfd_run 
        yes
        rCFD_C2C_run.c
        \"\"
        rCFD_user.h
        rCFD_user_defaults.h
        rCFD_types.h
        rCFD_globals.h
        rCFD_parallel.h
        rCFD_defaults.h
        rCFD_macros.h
        rCFD_init.h
        rCFD_memory.h
        rCFD_run.h
        rCFD_layer.h
        rCFD_balance.h
        rCFD_topo.h
        rCFD_shift.h
        rCFD_swap.h
        rCFD_post.h
        rCFD_free.h     
        \"\" ")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R4)       ;; load start file, allocate UDMI's and init rCFD
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/read-case-data ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
    
    (ti-menu-load-string "/define/user-defined/user-defined-memory 30 q" )
    
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_run\"")

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_run\"")
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R5)       ;; read rCFD database
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_read_DB::libudf_rcfd_run\"")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R6)       ;; run simulation w/o post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (do  ((i_run  0 (+ i_run  1)))
        ((= i_run  number_of_rCFD_episodes))              

        ;; load ref. data
        (ti-menu-load-string (format #f "!cp ./data/ip/ref_~04d.ip ./data.ip" (* i_run 2)))
        (ti-menu-load-string "/file/interpolate/read-data yes data.ip")
        
        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")    
    )
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R7)       ;; write fluent file
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/write-case-data ./~a_After_Run.cas.h5 OK" ANSYS_Fluent_case_file))   
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R8)       ;; free all
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_free_all::libudf_rcfd_run\"")
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R9)       ;; clean-up folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    ;; data case post
    (ti-menu-load-string (format  #f "!mkdir ./post/~a~a" rCFD_data_case_dir rCFD_post_case))
    
    (ti-menu-load-string (format  #f "!mv ./rCFD_run.trn ./post/~a~a" rCFD_data_case_dir rCFD_post_case))

    (ti-menu-load-string (format  #f "!mv ./~a_After_Run* ./post/~a~a" ANSYS_Fluent_case_file rCFD_data_case_dir rCFD_post_case))
    
    (ti-menu-load-string (format  #f "!mv ./*.out ./post/~a~a" rCFD_data_case_dir rCFD_post_case))
    
    (ti-menu-load-string (format  #f "!mv ./post/balance_monitor.out ./post/~a~a" rCFD_data_case_dir rCFD_post_case))
    
    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")
    (ti-menu-load-string "!rm  ./fluent*")
    (ti-menu-load-string "!rm  ./*.log")
    (ti-menu-load-string "!rm  ./*.h5")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_replay)       ;; run single replay case
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case "BD")  ;; take data from bi-disperse simulation (full dataset, 496 frames)

    (set! rCFD_ref_case "BD")

    (set! rCFD_post_case "BD")
    
    (rCFD_R1)
    (rCFD_R2)
    
    (ti-menu-load-string "!mv rCFD_user_replay_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    (rCFD_R6)
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)   

)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_jump)         ;; run single jump case
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case "MS")      ;; take data from bi-disperse simulation (cropped dataset, 150 frames, MS or BD_J)

    (set! rCFD_ref_case "BD")

    (set! rCFD_post_case "MS")      ;; MS or PD_J

    (rCFD_R1)
    (rCFD_R2)
    
    (ti-menu-load-string "!mv rCFD_user_jump_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    (rCFD_R6)
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)   

)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_jump_psd2)    ;; run single jump case for poly-disperse (narrow part.-size-distr.)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case "BD_J")    ;; take data from bi-disperse simulation (cropped dataset, 150 frames)

    (set! rCFD_ref_case "PD2")

    (set! rCFD_post_case "PD2")

    (rCFD_R1)
    (rCFD_R2)
    
    (ti-menu-load-string "!mv rCFD_user_jump_penta2_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    (rCFD_R6)
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)   

)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_jump_psd4)    ;; run single jump case for poly-disperse (wide part.-size-distr.)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case "BD_J")    ;; take data from bi-disperse simulation (cropped dataset, 150 frames)

    (set! rCFD_ref_case "PD4")

    (set! rCFD_post_case "PD4")

    (rCFD_R1)
    (rCFD_R2)
    
    (ti-menu-load-string "!mv rCFD_user_jump_penta4_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    (rCFD_R6)
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)   

)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_jump_psd2_long)    ;; run single jump case for poly-disperse (narrow part.-size-distr.)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case "BD_J")    ;; take data from bi-disperse simulation (cropped dataset, 150 frames)

    (set! rCFD_post_case "PD2_L")

    (set! number_of_rCFD_episodes 2000)
    
    (rCFD_R1)
    ;;(rCFD_R2)
    
    ;; rCFD database (no ref data)
    
    (ti-menu-load-string "!rm ./data/c2c/*")

    (ti-menu-load-string (format  #f "!cp ~a/~a~a/c2c/* ./data/c2c" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case)) 

    (ti-menu-load-string "!rm ./data/vof/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/vof/* ./data/vof" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))

    (ti-menu-load-string "!rm ./data/rec/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/rec/* ./data/rec" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))
    
    
    (ti-menu-load-string "!mv rCFD_user_jump_penta2_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    ;;(rCFD_R6)
    
    (do  ((i_run  0 (+ i_run  1)))
        ((= i_run  number_of_rCFD_episodes))              

        ;; no ref. data
         
        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")    
    )
    
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_jump_psd4_long)    ;; run single jump case for poly-disperse (narrow part.-size-distr.)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case "BD_J")    ;; take data from bi-disperse simulation (cropped dataset, 150 frames)

    (set! rCFD_post_case "PD4_L")

    (set! number_of_rCFD_episodes 2000)
    
    (rCFD_R1)
    ;;(rCFD_R2)
    
    ;; rCFD database (no ref data)
    
    (ti-menu-load-string "!rm ./data/c2c/*")

    (ti-menu-load-string (format  #f "!cp ~a/~a~a/c2c/* ./data/c2c" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case)) 

    (ti-menu-load-string "!rm ./data/vof/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/vof/* ./data/vof" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))

    (ti-menu-load-string "!rm ./data/rec/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/rec/* ./data/rec" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))
    
    
    (ti-menu-load-string "!mv rCFD_user_jump_penta4_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    ;;(rCFD_R6)
    
    (do  ((i_run  0 (+ i_run  1)))
        ((= i_run  number_of_rCFD_episodes))              

        ;; no ref. data
         
        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")    
    )
    
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_jump_psd2_no_agg)    ;; run single jump case for agglomeration (narrow part.-size-distr.)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case_dir "I120_114")
    
    (set! rCFD_data_case "BD_J")    ;; take data from bi-disperse simulation (cropped dataset, 150 frames)

    (set! rCFD_post_case "PD2_AGG0")

    (set! number_of_rCFD_episodes 2000)
    
    (rCFD_R1)
    ;;(rCFD_R2)
    
    ;; rCFD database (no ref data)
    
    (ti-menu-load-string "!rm ./data/c2c/*")

    (ti-menu-load-string (format  #f "!cp ~a/~a~a/c2c/* ./data/c2c" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case)) 

    (ti-menu-load-string "!rm ./data/vof/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/vof/* ./data/vof" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))

    (ti-menu-load-string "!rm ./data/rec/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/rec/* ./data/rec" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))
    
    
    (ti-menu-load-string "!mv rCFD_user_jump_no_agglo_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    ;;(rCFD_R6)
    
    (do  ((i_run  0 (+ i_run  1)))
        ((= i_run  number_of_rCFD_episodes))              

        ;; no ref. data
         
        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")    
    )
    
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_jump_psd2_agg)    ;; run single jump case for agglomeration (narrow part.-size-distr.)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case_dir "I120_114")
    
    (set! rCFD_data_case "BD_J")    ;; take data from bi-disperse simulation (cropped dataset, 150 frames)

    (set! rCFD_post_case "PD2_AGG")

    (set! number_of_rCFD_episodes 2000)
    
    (rCFD_R1)
    ;;(rCFD_R2)
    
    ;; rCFD database (no ref data)
    
    (ti-menu-load-string "!rm ./data/c2c/*")

    (ti-menu-load-string (format  #f "!cp ~a/~a~a/c2c/* ./data/c2c" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case)) 

    (ti-menu-load-string "!rm ./data/vof/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/vof/* ./data/vof" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))

    (ti-menu-load-string "!rm ./data/rec/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/rec/* ./data/rec" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))
    
    
    (ti-menu-load-string "!mv rCFD_user_jump_agglo_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    ;;(rCFD_R6)
    
    (do  ((i_run  0 (+ i_run  1)))
        ((= i_run  number_of_rCFD_episodes))              

        ;; no ref. data
         
        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")    
    )
    
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_jump_psd2_agg_cont)    ;; run single jump case for agglomeration (narrow part.-size-distr.)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case_dir "I120_114")
    
    (set! rCFD_data_case "BD_J")    ;; take data from bi-disperse simulation (cropped dataset, 150 frames)

    (set! rCFD_post_case "PD2_AGG_C")

    (set! number_of_rCFD_episodes 2000)
    
    (rCFD_R1)
    ;;(rCFD_R2)
    
    ;; rCFD database (no ref data)
    
    (ti-menu-load-string "!rm ./data/c2c/*")

    (ti-menu-load-string (format  #f "!cp ~a/~a~a/c2c/* ./data/c2c" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case)) 

    (ti-menu-load-string "!rm ./data/vof/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/vof/* ./data/vof" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))

    (ti-menu-load-string "!rm ./data/rec/*")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/rec/* ./data/rec" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))
    
    
    (ti-menu-load-string "!mv rCFD_user_jump_agglo_cont_run.h rCFD_user.h")
    
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    ;;(rCFD_R6)
    
    (do  ((i_run  0 (+ i_run  1)))
        ((= i_run  number_of_rCFD_episodes))              

        ;; no ref. data
         
        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")    
    )
    
    (rCFD_R7)   
    (rCFD_R8)   
    (rCFD_R9)
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_all)          ;; run single case (bi-disp. replay, bi-disp. jump, psd2 jump, psd4 jump)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case_dir "I110_114")
    
    (rCFD_run_replay)
    
    (rCFD_run_jump)
    
    (rCFD_run_jump_psd2)
    
    (rCFD_run_jump_psd4) 
    
    (rCFD_run_jump_psd2_long)
    
    (rCFD_run_jump_psd4_long)
)

