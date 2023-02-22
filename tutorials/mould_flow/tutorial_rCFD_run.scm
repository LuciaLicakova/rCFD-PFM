;; (C)  2023 
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at 


(define ANSYS_Fluent_case_dir   "./ansys_fluent")

(define ANSYS_Fluent_case_file  "mould_3M_conc")

(define rCFD_src_dir  "../../src")
(define user_src_dir   "./user_src")

(define number_of_rCFD_episodes     10)      ;; 0.01/0.015 sec per rCFD timestep

(define i 0)

(define img-1 "conc_low_diff_")
(define img-2 "conc_high_diff_")
(define img-3 "conc_low_drift_")
(define img-4 "conc_high_drift_")


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r1)       ;; load all into main folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    ;;(ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    ;;(ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    
    (ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." user_src_dir))
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r2)       ;; compile everything into libudf_rcfd_run
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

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
        rCFD_layer.h
        rCFD_topo.h
        rCFD_run.h
        rCFD_shift.h
        rCFD_swap.h
        rCFD_balance.h
        rCFD_post.h
        rCFD_free.h     
        \"\" ")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r3)       ;; load start file, allocate UDMI's, load libudf_rcfd_run and init rCFD vars
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/read-case ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
    
    (ti-menu-load-string "/define/user-defined/user-defined-memory 10 q" )
    
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_run\"")
    
    (ti-menu-load-string (format #f "/file/read-data ./~a.dat.h5 OK" ANSYS_Fluent_case_file))
  
    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_run\"")
    
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r4)       ;; read C2Cs
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_read_DB::libudf_rcfd_run\"")
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r5)       ;; run simulation without post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (do  ((i  0 (+ i  1)))
        ((= i  number_of_rCFD_episodes))              

        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")
    )
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r5_post)  ;; run simulation with post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    ;; graphics setting 
    (ti-menu-load-string "/display/open-window 1")
    (ti-menu-load-string "/display/set-window 1")
    
    (ti-menu-load-string "/display/set/picture/driver tiff")
    (ti-menu-load-string "/display/set/picture/color-mode color")
    (ti-menu-load-string "/display/set/picture/invert-background? no")
    (ti-menu-load-string "/display/set/picture/invert-background? no")
    (ti-menu-load-string "/display/set/picture/use-window-resolution? no")
    (ti-menu-load-string "/display/set/picture/x-resolution 1200")
    (ti-menu-load-string "/display/set/picture/y-resolution 640")
    
    ;; generate contour plots for conc 
    (ti-menu-load-string "/display/objects/create
        contour
        contour-conc-low-diff
        field
            udm-0
        color-map
            visible yes 
            q
        boundary-values? no
        node-values? no
        range-option 
            auto-range-off
            minimum 0.0
            maximum 1.0
            clip-to-range? no
            q
        surfaces-list 
            6 ()
        q "
    )
    
    (ti-menu-load-string "/display/objects/create
        contour
        contour-conc-high-diff
        field
            udm-1
        color-map
            visible yes 
            q
        boundary-values? no
        node-values? no
        range-option 
            auto-range-off
            minimum 0.0
            maximum 1.0
            clip-to-range? no
            q
        surfaces-list 
            6 ()
        q "
    )   
    
    (ti-menu-load-string "/display/objects/create
        contour
        contour-conc-low-drift
        field
            udm-2
        color-map
            visible yes 
            q
        boundary-values? no
        node-values? no
        range-option 
            auto-range-off
            minimum 0.0
            maximum 1.0
            clip-to-range? no
            q
        surfaces-list 
            6 ()
        q "
    )

    (ti-menu-load-string "/display/objects/create
        contour
        contour-conc-high-drift
        field
            udm-3
        color-map
            visible yes 
            q
        boundary-values? no
        node-values? no
        range-option 
            auto-range-off
            minimum 0.0
            maximum 1.0
            clip-to-range? no
            q
        surfaces-list 
            6 ()
        q "
    )

    
    (do  ((i  0 (+ i  1)))
        ((= i  number_of_rCFD_episodes))              

        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")
        
        ;; contour plot
        (ti-menu-load-string "/display/objects/display contour-conc-low-diff")  
        (ti-menu-load-string "/display/views/restore-view view_front")
        (ti-menu-load-string "/display/set/overlays no")        
        (ti-menu-load-string "/display/set/lights/lights-on no")   
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-conc-low-diff-6 no no")
        (ti-menu-load-string "/display/update-scene/display yes no yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0 0 0 yes 0 0 0 0 0 0 no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-conc-low-diff-6")    
        
        (ti-menu-load-string "!rm temp1.tif")
        (ti-menu-load-string "display/hardcopy temp1.tif")
        (ti-menu-load-string (format #f "! convert temp1.tif ~a~04d.jpg &" img-1 i))                        

        (ti-menu-load-string "/display/objects/display contour-conc-high-diff")  
        (ti-menu-load-string "/display/views/restore-view view_front")
        (ti-menu-load-string "/display/set/overlays no")        
        (ti-menu-load-string "/display/set/lights/lights-on no")   
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-conc-high-diff-6 no no")
        (ti-menu-load-string "/display/update-scene/display yes no yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0 0 0 yes 0 0 0 0 0 0 no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-conc-high-diff-6")    
        
        (ti-menu-load-string "!rm temp2.tif")
        (ti-menu-load-string "display/hardcopy temp2.tif")
        (ti-menu-load-string (format #f "! convert temp2.tif ~a~04d.jpg &" img-2 i))                        

        (ti-menu-load-string "/display/objects/display contour-conc-low-drift")  
        (ti-menu-load-string "/display/views/restore-view view_front")
        (ti-menu-load-string "/display/set/overlays no")        
        (ti-menu-load-string "/display/set/lights/lights-on no")   
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-conc-low-drift-6 no no")
        (ti-menu-load-string "/display/update-scene/display yes no yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0 0 0 yes 0 0 0 0 0 0 no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-conc-low-drift-6")    
        
        (ti-menu-load-string "!rm temp3.tif")
        (ti-menu-load-string "display/hardcopy temp3.tif")
        (ti-menu-load-string (format #f "! convert temp3.tif ~a~04d.jpg &" img-3 i))                        

        (ti-menu-load-string "/display/objects/display contour-conc-high-drift")  
        (ti-menu-load-string "/display/views/restore-view view_front")
        (ti-menu-load-string "/display/set/overlays no")        
        (ti-menu-load-string "/display/set/lights/lights-on no")   
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-conc-high-drift-6 no no")
        (ti-menu-load-string "/display/update-scene/display yes no yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0 0 0 yes 0 0 0 0 0 0 no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-conc-high-drift-6")    
        
        (ti-menu-load-string "!rm temp4.tif")
        (ti-menu-load-string "display/hardcopy temp4.tif")
        (ti-menu-load-string (format #f "! convert temp4.tif ~a~04d.jpg &" img-4 i))                        
        
    )
    
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r6)       ;; write file
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/write-case-data ./~a_After_Run.cas.h5 OK" ANSYS_Fluent_case_file))
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r7)       ;; run.6: free memory
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_free_all::libudf_rcfd_run\"")
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_r8)       ;; run.7: clean-up folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "!mkdir ./post")
    
    (ti-menu-load-string "!mv ./*.jpg ./post")    
    
    (ti-menu-load-string "!mv ./rCFD_run.trn ./post")
    
    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")
    (ti-menu-load-string "!rm  ./*.h5") 
    (ti-menu-load-string "!rm  ./*.tiff")
    (ti-menu-load-string "!rm  ./*.tif")
    (ti-menu-load-string "!rm  ./fluent*")
    (ti-menu-load-string "!rm  ./log")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run)          ;; run.1-8
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (rCFD_r1)
    (rCFD_r2)
    (rCFD_r3)
    (rCFD_r4)
    (rCFD_r5)
    ;;(rCFD_r6)
    (rCFD_r7)   
    ;;(rCFD_r8)   
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_post)      ;; run.1-8
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (rCFD_r1)
    (rCFD_r2)
    (rCFD_r3)
    (rCFD_r4)
    (rCFD_r5_post)
    ;;(rCFD_r6)
    (rCFD_r7)   
    ;;(rCFD_r8)   
)

