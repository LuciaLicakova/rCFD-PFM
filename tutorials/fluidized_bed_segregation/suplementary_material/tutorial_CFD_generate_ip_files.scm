;; (C)  2021-22 
;;  Stefan Pirker
;;  Particulate Flow Modelling
;;  Johannes Kepler University, Linz, Austria
;;  www.particulate-flow.at 


(define rCFD_src_dir  "../../src")

(define rCFD_user_src_dir  "./user_src")

(define rCFD_data_scratch_dir  "/scratch/k3b02/k3b1570/rCFD_data/tutorials/fluidized_bed_segregation")

(define rCFD_data_case_dir "I110_114")

(define rCFD_data_case "BD")

(define ANSYS_Fluent_case_dir "./ansys_fluent")

(define ANSYS_Fluent_case_file  "quad_80k")

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_1)         ;; load fluent case and CFD_user.c
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format  #f "!cp ~a/~a.cas.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    (ti-menu-load-string (format  #f "!cp ~a/~a.dat.h5 ." ANSYS_Fluent_case_dir ANSYS_Fluent_case_file))    
    
    (ti-menu-load-string (format  #f "!cp ~a/CFD_user.c ." rCFD_user_src_dir))
    
    (ti-menu-load-string "!rm -r libudf_cfd")
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_2)         ;; load csv files
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "!mkdir ./data")
    
    (ti-menu-load-string "!mkdir ./data/csv")
    
    (ti-menu-load-string "!mkdir ./data/ip")
    
    (ti-menu-load-string "!rm ./data/csv/*.txt")

    (ti-menu-load-string "!rm ./data/ip/*.ip")
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/data/*.txt ./data/csv/" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))    
    
    (ti-menu-load-string (format  #f "!cp ~a/~a~a/ref/*.txt ./data/csv/" rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))    
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_3)         ;; compile CFD_user.c into libudf_cfd
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "/define/user-defined/compiled-functions compile 
        libudf_cfd
        yes
        CFD_user.c
        \"\"
        \"\" ")
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_4)         ;; generate ip files (flow and particle counts)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format #f "/file/read-case-data ./~a.cas.h5 OK" ANSYS_Fluent_case_file))
    
    (ti-menu-load-string "/define/user-defined/compiled-functions load \"libudf_cfd\"")
    
    (ti-menu-load-string "/define/user-defined/execute-on-demand \"CFD_convert_csv2ip_flow::libudf_cfd\"")  
    
    (ti-menu-load-string "/define/user-defined/execute-on-demand \"CFD_convert_csv2ip_diam::libudf_cfd\"")  
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_5)         ;; archive ip files
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string (format  #f "!mkdir ~a/~a~a/ip " rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))
    
    (ti-menu-load-string (format  #f "!cp ./data/ip/????.ip ~a/~a~a/ip/ " rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))    
    
    (ti-menu-load-string (format  #f "!cp ./data/ip/ref_????.ip ~a/~a~a/ip/ " rCFD_data_scratch_dir rCFD_data_case_dir rCFD_data_case))    
)   
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_6)         ;; clean-up folder
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (ti-menu-load-string "!rm  ./*.c")
    (ti-menu-load-string "!rm  ./*.h")
    (ti-menu-load-string "!rm  ./*.h5") 
    (ti-menu-load-string "!rm  ./*.tiff")
    (ti-menu-load-string "!rm  ./*.tif")
    (ti-menu-load-string "!rm  ./*.trn")
    (ti-menu-load-string "!rm  ./fluent*")
    (ti-menu-load-string "!rm  ./log")
)   
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_run)       ;; generate ip files for single case (e.g. bi-disp)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case_dir "I110_114")
    
    (set! rCFD_data_case "BD")
    
    (CFD_1)
    (CFD_2)
    (CFD_3)
    (CFD_4) 
    (CFD_5) 
    (CFD_6) 
)   

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
(define (CFD_run_all)   ;; generate ip files (bi-disp, mono-disp, poly-2, poly-4)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

    (set! rCFD_data_case_dir "I110_114")
    
    (set! rCFD_data_case "BD")
    
    (CFD_1)
    (CFD_2)
    (CFD_3)
    (CFD_4) 
    (CFD_5)     
    (CFD_6) 
    
    (set! rCFD_data_case "MS")
    
    (CFD_1)
    (CFD_2)
    (CFD_3)
    (CFD_4) 
    (CFD_5)     
    (CFD_6)
    
    (set! rCFD_data_case "PD2")
    
    (CFD_1)
    (CFD_2)
    (CFD_3)
    (CFD_4) 
    (CFD_5)     
    (CFD_6)
    
    (set! rCFD_data_case "PD4")
    
    (CFD_1)
    (CFD_2)
    (CFD_3)
    (CFD_4) 
    (CFD_5) 
    (CFD_6) 
)   
