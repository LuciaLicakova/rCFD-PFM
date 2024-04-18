;; (C)  2021-22 
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at 


(define ANSYS_Fluent_case_dir   "./ansys_fluent")

(define ANSYS_Fluent_case_file  "mould_3M")

(define CFD_user_src_dir    "./user_src")

(define number_of_CFD_episodes      1000)

(define simulation_timestep_width   0.001)

(define timesteps_per_CFD_episode   10)

(define i 0)

(define img-1 "conc_") 
(define img-2 "cal_x_") 
(define img-3 "cal_dx_") 


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_1)     ;; load all into main folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    (ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    
    (ti-menu-load-string (format  #f "!cp ~a/*.c ." CFD_user_src_dir))
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_2)     ;; compile everything into libudf_cfd
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/compiled-functions compile 
        libudf_cfd 
        yes
        CFD_user.c
        \"\"
        \"\" ")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_3)     ;; load start file, allocate UDMI's and load libudf_cfd
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/read-case ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
    
    (ti-menu-load-string "/define/user-defined/user-defined-memory 10 q" )
    (ti-menu-load-string "/define/user-defined/user-defined-node-memory 2 q" )
    
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_cfd\"")
    
    (ti-menu-load-string (format #f "/file/read-data ./~a.dat.h5 OK" ANSYS_Fluent_case_file))

    
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_4)     ;; case-specific settings for validation for ANSYS_Fluent_case_file = "mould_3M_conc"
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/materials/change-create steel steel_cal_x
        no no no no no no no  no")
    
    (ti-menu-load-string "/define/materials/change-create steel steel_cal_y
        no no no no no no no  no")

    (ti-menu-load-string "/define/materials/change-create steel steel_cal_z
        no no no no no no no  no")
    
    (ti-menu-load-string "/define/models/species/species-transport? yes mixture-template") 
    
    (ti-menu-load-string "/define/materials/change-create mixture-template steel_cal_mix
        yes 4 steel_cal_x steel_cal_y steel_cal_z steel 
        0 0
        yes volume-weighted-mixing-law
        no
        no
        yes constant 0.005
        yes constant-dilute-appx 1 1e-10
        no yes")
        
    (ti-menu-load-string "/define/models/energy? no")   

    (ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end
        \"run_calibration::libudf_cfd\"
        \"\""
    )
    
    (ti-menu-load-string "/define/boundary-conditions/set/pressure-inlet
        p_in ()
        mf 
            yes yes \"udf\" \"inflow_calibration::libudf_cfd\"
            yes yes \"udf\" \"inflow_calibration::libudf_cfd\"
            yes yes \"udf\" \"inflow_calibration::libudf_cfd\"
            q"
    )
)



  
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_5)         ;; run simulation
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (do  ((i  0 (+ i  1)))
        ((= i  number_of_CFD_episodes))              

        (ti-menu-load-string (format #f "/solve/set/time-step ~d" simulation_timestep_width)) 
        (ti-menu-load-string (format #f "/solve/dual-time-iterate ~d 30" timesteps_per_CFD_episode))
    )
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_5_post)    ;; run simulation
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
        contour-conc
        field
            steel_new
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
        ((= i  number_of_CFD_episodes))              

        (ti-menu-load-string (format #f "/solve/set/time-step ~d" simulation_timestep_width)) 
        (ti-menu-load-string (format #f "/solve/dual-time-iterate ~d 30" timesteps_per_CFD_episode))
        
        ;; contour plot
        (ti-menu-load-string "/display/objects/display contour-conc")  
        (ti-menu-load-string "/display/views/restore-view view_front")
        (ti-menu-load-string "/display/set/overlays no")        
        (ti-menu-load-string "/display/set/lights/lights-on no")   
        (ti-menu-load-string "/display/update-scene/select-geometry yes contour-conc-6 no no")
        (ti-menu-load-string "/display/update-scene/display yes no yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0 0 0 yes 0 0 0 0 0 0 no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes contour-conc-6")    
        
        (ti-menu-load-string "!rm temp1.tif")
        (ti-menu-load-string "display/hardcopy temp1.tif")
        (ti-menu-load-string (format #f "! convert temp1.tif ~a~04d.jpg &" img-1 i))                        
    )
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_5_cal_post)    ;; run simulation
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
    

    ;; generate contour plots for cal_x 
    (ti-menu-load-string "/display/objects/create
        contour
        cal_x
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
            maximum 0.33
            clip-to-range? no
            q
        surfaces-list 
            6 ()
        q "
    )
    
    ;; generate contour plots for cal_dx 
    (ti-menu-load-string "/display/objects/create
        contour
        cal_dx
        field
            udm-3
        color-map
            visible yes 
            q
        boundary-values? no
        node-values? no
        range-option 
            auto-range-off
            minimum -0.01
            maximum 0.01
            clip-to-range? no
            q
        surfaces-list 
            6 ()
        q "
    )
    
    
    (do  ((i  0 (+ i  1)))
        ((= i  number_of_CFD_episodes))              

        (ti-menu-load-string (format #f "/solve/set/time-step ~d" simulation_timestep_width)) 
        (ti-menu-load-string (format #f "/solve/dual-time-iterate ~d 30" timesteps_per_CFD_episode))
        
        ;; contour plot
        (ti-menu-load-string "/display/objects/display cal_x")  
        (ti-menu-load-string "/display/views/restore-view view_front")
        (ti-menu-load-string "/display/set/overlays no")        
        (ti-menu-load-string "/display/set/lights/lights-on no")   
        (ti-menu-load-string "/display/update-scene/select-geometry yes cal_x-6 no no")
        (ti-menu-load-string "/display/update-scene/display yes no yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0 0 0 yes 0 0 0 0 0 0 no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes cal_x-6")    
        
        (ti-menu-load-string "!rm temp1.tif")
        (ti-menu-load-string "display/hardcopy temp1.tif")
        (ti-menu-load-string (format #f "! convert temp1.tif ~a~04d.jpg &" img-2 i))                        
        
        ;; contour plot
        (ti-menu-load-string "/display/objects/display cal_dx")  
        (ti-menu-load-string "/display/views/restore-view view_front")
        (ti-menu-load-string "/display/set/overlays no")        
        (ti-menu-load-string "/display/set/lights/lights-on no")   
        (ti-menu-load-string "/display/update-scene/select-geometry yes cal_dx-6 no no")
        (ti-menu-load-string "/display/update-scene/display yes no yes yes no no no no no 0 0 0 0")  
        (ti-menu-load-string "/display/update-scene/transform no yes 0 0 0 yes 0 0 0 0 0 0 no")    
        (ti-menu-load-string "/display/update-scene/select-geometry no yes cal_dx-6")    
        
        (ti-menu-load-string "!rm temp1.tif")
        (ti-menu-load-string "display/hardcopy temp1.tif")
        (ti-menu-load-string (format #f "! convert temp1.tif ~a~04d.jpg &" img-3 i))                        
        
    )
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_6)     ;; write file
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/write-case-data ./~a_After_Run.cas.h5 OK" ANSYS_Fluent_case_file))
)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_7)     ;; clean-up folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "!mkdir ./post")
    
    (ti-menu-load-string "!mv ./*.out ./post")
    
    (ti-menu-load-string "!mv ./*_After_Run* ./post")

    (ti-menu-load-string "!mv ./*.jpg ./post")
    
    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")
    (ti-menu-load-string "!rm  ./*.h5") 
    (ti-menu-load-string "!rm  ./*.tiff")
    (ti-menu-load-string "!rm  ./*.tif")
    (ti-menu-load-string "!rm  ./fluent*")
    (ti-menu-load-string "!rm  ./log")
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_run)       ;; set up and run cfd simulation w/o post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
    
    (CFD_1)
    (CFD_2)
    (CFD_3)
    (CFD_4)
    (CFD_5)
    (CFD_6)
    (CFD_7)
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_run_post)  ;; set up and run cfd simulation with post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
    
    (CFD_1)
    (CFD_2)
    (CFD_3)
    (CFD_4)
    (CFD_5_post)
    (CFD_6)
    (CFD_7)
)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_run_cal_post)  ;; set up and run cfd simulation with post-processing
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
    
    (CFD_1)
    (CFD_2)
    (CFD_3)
    (CFD_4)
    
    (set! number_of_CFD_episodes    3)

    (set! simulation_timestep_width 0.001)

    (set! timesteps_per_CFD_episode 10)
    
    (CFD_5_cal_post)
    ;;(CFD_6)
    ;;(CFD_7)
)
