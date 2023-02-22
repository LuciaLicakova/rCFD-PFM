;; (C)  2021-22 
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at 


(define rCFD_src_dir  "../../src")
(define rCFD_user_src_dir  "./user_src")
(define ANSYS_Fluent_case_dir "./ansys_fluent")
(define ANSYS_Fluent_case_file  "copper_conv_380k_rCFD_prep")
(define rCFD_data_scratch_dir  "/scratch/k3b02/k3b1570/rCFD_data/tutorials/copper_converter/data")

(define number_of_Timesteps_for_rCFD_analyse_CFD 5)

(define ANSYS_Fluent_simulation_timestep 0.001)
(define ANSYS_Fluent_number_of_simulation_timesteps 3050)

(define number_of_rCFD_episodes 1000)

(define number_of_CFD_episodes 200);; 10000
(define number_of_timesteps_for_CFD_episode 20)

(define i 0) 

(define img-1 			"rCFD_copper_slag_")
(define img-2 			"rCFD_copper_gas_")

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R1)       ;; run.1    clean-up folder and load source files
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    (ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    
    (ti-menu-load-string (format  #f "!cp ~a/*.c ." rCFD_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_src_dir))
    (ti-menu-load-string (format  #f "!cp ~a/*.h ." rCFD_user_src_dir))

    (ti-menu-load-string "!rm -r libudf_rcfd_run")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R2)       ;; run.2    compile everything needed for simulation
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/compiled-functions compile 
        libudf_rcfd_run 
        yes
        rCFD_C2C_run.c
        \"\"
        rCFD_balance.h
        rCFD_defaults.h
        rCFD_free.h
        rCFD_globals.h
        rCFD_init.h
        rCFD_layer.h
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
        \"\" ")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R3)       ;; run.3:   load start file, allocate UDMI's and init rCFD
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/read-case-data ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
    
    (ti-menu-load-string "/define/user-defined/user-defined-memory 30 q" )
    
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_rcfd_run\"")

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_init_all::libudf_rcfd_run\"")
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R4)       ;; run.4:   read c2c's
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_read_C2Cs::libudf_rcfd_run\"")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R5)       ;; run.5:   run simulation with post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (do  ((i  0 (+ i  1)))
        ((= i  number_of_rCFD_episodes))              

        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")
    )
)


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R5_post)  ;; run.5:   run simulation with post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    ;; set graphics setting 
    (ti-menu-load-string "/display/open-window 1")
    (ti-menu-load-string "/display/set-window 1")
    (ti-menu-load-string "/display/set/picture/driver tiff")
    (ti-menu-load-string "/display/set/picture/color-mode color")
    (ti-menu-load-string "/display/set/picture/invert-background? no")
    (ti-menu-load-string "/display/set/picture/invert-background? no")
    (ti-menu-load-string "/display/set/picture/use-window-resolution? no")
    (ti-menu-load-string "/display/set/picture/x-resolution 1189")
    (ti-menu-load-string "/display/set/picture/y-resolution 642")
    (ti-menu-load-string "/display/set/overlays no")        
        
    (do  ((i  0 (+ i  1)))
        ((= i  number_of_rCFD_episodes))              

        (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_run::libudf_rcfd_run\"")

        (ti-menu-load-string "/display/set/overlays no")            
        
		;; copper-slag
		
		(ti-menu-load-string "/display/objects/edit contour-1 range-option auto-range-off minimum 0.0 q q")
		(ti-menu-load-string "/display/objects/edit contour-1 range-option auto-range-off maximum 0.01 q q")
		(ti-menu-load-string "/display/objects/edit contour-1 range-option auto-range-off clip-to-range? no q q")
		
        (ti-menu-load-string "/display/objects/display contour-1")  
        (ti-menu-load-string "/display/set/overlays yes")
        (ti-menu-load-string "/display/views/restore-view view_2x")
        (ti-menu-load-string "/display/set/lights/lights-on yes")        
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-1-5 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0.0 0.0 0.0 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-1-5")    
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-1-16 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0.0 0.0 0.0 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-1-16")    

		(ti-menu-load-string "/display/objects/edit contour-2 range-option auto-range-off minimum 0.0 q q")
		(ti-menu-load-string "/display/objects/edit contour-2 range-option auto-range-off maximum 0.01 q q")
		(ti-menu-load-string "/display/objects/edit contour-2 range-option auto-range-off clip-to-range? no q q")
		
        (ti-menu-load-string "/display/objects/display contour-2")  
        (ti-menu-load-string "/display/set/overlays yes")
        (ti-menu-load-string "/display/views/restore-view view_2x")
        (ti-menu-load-string "/display/set/lights/lights-on yes")        
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-2-5 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 2.5 2.5 -0.4 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-2-5")    
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-2-16 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 2.5 2.5 -0.4 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-2-16")    
        
		(ti-menu-load-string "/display/surface/edit-surface ph_slag=0.5 mixture udm-7 ph_slag=0.5 () () 0.5 ()")
		;;(ti-menu-load-string "/display/surface/edit-surface slag_a=0.005 mixture udm-0 slag_a=0.005 () () 0.005 ()")
		;;(ti-menu-load-string "/display/surface/edit-surface copper_a=0.005 mixture udm-2 copper_a=0.005 () () 0.005 ()")
		
        (ti-menu-load-string "/display/objects/display mesh-1")  
        (ti-menu-load-string "/display/set/overlays yes")
        (ti-menu-load-string "/display/views/restore-view view_2x")
        (ti-menu-load-string "/display/set/lights/lights-on yes")        
        (ti-menu-load-string "/display/update-scene/select-geometry yes mesh-1-18 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 100 100 100 75")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0.0 0.0 0.0 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes mesh-1-18")    
        
        (ti-menu-load-string "/display/objects/display mesh-2")  
        (ti-menu-load-string "/display/set/overlays yes")
        (ti-menu-load-string "/display/views/restore-view view_2x")
        (ti-menu-load-string "/display/set/lights/lights-on yes")        
        (ti-menu-load-string "/display/update-scene/select-geometry yes mesh-2-18 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 100 100 100 75")  
        (ti-menu-load-string "/display/update-scene/transform no yes 2.5 2.5 -0.4 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes mesh-2-18")    
        
        (ti-menu-load-string "!rm temp1.tif")
        (ti-menu-load-string "display/hardcopy temp1.tif")
        (ti-menu-load-string (format #f "! convert temp1.tif ~a~04d.jpg &" img-1 i))                

        (ti-menu-load-string "/display/set/overlays no")            
        
		;; copper-gas
		
		(ti-menu-load-string "/display/objects/edit contour-3 range-option auto-range-off minimum 0.0 q q")
		(ti-menu-load-string "/display/objects/edit contour-3 range-option auto-range-off maximum 0.0001 q q")
		(ti-menu-load-string "/display/objects/edit contour-3 range-option auto-range-off clip-to-range? no q q")
		
        (ti-menu-load-string "/display/objects/display contour-3")  
        (ti-menu-load-string "/display/set/overlays yes")
        (ti-menu-load-string "/display/views/restore-view view_2x")
        (ti-menu-load-string "/display/set/lights/lights-on yes")        
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-3-5 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0.0 0.0 0.0 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-3-5")    
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-3-16 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0.0 0.0 0.0 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-3-16")    

		(ti-menu-load-string "/display/objects/edit contour-4 range-option auto-range-off minimum 0.0 q q")
		(ti-menu-load-string "/display/objects/edit contour-4 range-option auto-range-off maximum 0.1 q q")
		(ti-menu-load-string "/display/objects/edit contour-4 range-option auto-range-off clip-to-range? no q q")
		
        (ti-menu-load-string "/display/objects/display contour-4")  
        (ti-menu-load-string "/display/set/overlays yes")
        (ti-menu-load-string "/display/views/restore-view view_2x")
        (ti-menu-load-string "/display/set/lights/lights-on yes")        
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-4-5 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 2.5 2.5 -0.4 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-4-5")    
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-4-16 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 2.5 2.5 -0.4 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-4-16")    
        
        (ti-menu-load-string "/display/objects/display mesh-3")  
        (ti-menu-load-string "/display/set/overlays yes")
        (ti-menu-load-string "/display/views/restore-view view_2x")
        (ti-menu-load-string "/display/set/lights/lights-on yes")        
        (ti-menu-load-string "/display/update-scene/select-geometry yes mesh-3-18 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 100 100 100 75")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0.0 0.0 0.0 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes mesh-3-18")    
        
        (ti-menu-load-string "/display/objects/display mesh-4")  
        (ti-menu-load-string "/display/set/overlays yes")
        (ti-menu-load-string "/display/views/restore-view view_2x")
        (ti-menu-load-string "/display/set/lights/lights-on yes")        
        (ti-menu-load-string "/display/update-scene/select-geometry yes mesh-4-18 no no") 
        (ti-menu-load-string "/display/update-scene/display yes yes yes yes no no no no no 100 100 100 75")  
        (ti-menu-load-string "/display/update-scene/transform no yes 2.5 2.5 -0.4 no no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes mesh-4-18")    
        
        (ti-menu-load-string "!rm temp1.tif")
        (ti-menu-load-string "display/hardcopy temp1.tif")
        (ti-menu-load-string (format #f "! convert temp1.tif ~a~04d.jpg &" img-2 i))                
      
    )
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R6)       ;; run.6: free memory
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/execute-on-demand \"rCFD_free_all::libudf_rcfd_run\"")
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_R7)       ;; run.7: clean-up folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "!mv ./*.jpg ./post")      
    (ti-menu-load-string "!mv ./Run.trn ./post")
    
    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")
    (ti-menu-load-string "!rm  ./*.h5") 
    (ti-menu-load-string "!rm  ./*.tiff")
    (ti-menu-load-string "!rm  ./*.tif")
    (ti-menu-load-string "!rm  ./fluent*")
    (ti-menu-load-string "!rm  ./log")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run)      ;; run.1-7
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (rCFD_R1)
    (rCFD_R2)
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5)
    (rCFD_R6)
    (rCFD_R7)   
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (rCFD_run_post) ;; run.1-7  with post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (rCFD_R1)
    (rCFD_R2)
    (rCFD_R3)
    (rCFD_R4)
    (rCFD_R5_post)
    (rCFD_R6)
    (rCFD_R7)   
)
