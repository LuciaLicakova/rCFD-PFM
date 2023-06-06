; (C)   Damir Kahrimanovic, K1MET GmbH, (2023)

;       minor additions {(set00), (set01), (set04), (set07), (set10), (set13)} by Stefan Pirker, JKU|PFM (6/23)


; -------------- important: start Fluent new! (serial or parallel, version 21)


(define mesh_name  "01-mesh.msh")

(define UDM_places 30)
(define DPM_places 14)

; ----------------------------------------------------- load everything

(define (set00)

  (ti-menu-load-string (format #f "!cp ./ansys_fluent/~a ." mesh_name))
  
  (ti-menu-load-string "!cp ./user_src/udf* .")
  
  (ti-menu-load-string "!cp ./ansys_fluent/views.vw .")
)

; ----------------------------------------------------- compile and load udf's

(define (set01)
  
    (ti-menu-load-string "!rm -r libudf_cfd")
    
    (ti-menu-load-string "/define/user-defined/compiled-functions compile 
                        \"libudf_cfd\" yes 
                        \"udf1_init.c\" 
                        \"udf2_DPM.c\" 
                        \"udf5_VOF_LES.c\" 
                        \"udf6_limit_velocity.c\"                       
                        \"udf7_limit_gas_in_melt.c\"                        
                        \"udf8_adjust_mass.c\"                      
                        \"\" 
                        \"udfs.h\" 
                        \"udfsDPM.h\" 
                        \"udfsVOFLES.h\" 
                        \"\"")
  
  (ti-menu-load-string "/define/user-defined/compiled-functions load 
                        \"libudf_cfd\"")
)

; ------------------------------------------------------------------ read mesh

(define (set02)
  (ti-menu-load-string (format #f "/file/read-case ~a" mesh_name))
  (ti-menu-load-string "/mesh/check")
  (ti-menu-load-string "/mesh/mesh-info 0")
                                                                 ; set gravity
  (ti-menu-load-string "/define/operating-conditions/gravity yes 0 0 -9.81")
)

; ------------------------------------------------------------------------ SAS

(define (set03)
  (ti-menu-load-string "/define/models/viscous/sas? yes")
  (ti-menu-load-string "/define/models/viscous/curvature-correction? yes")
)

; --------------------------------------------------- materials and multiphase

(define (set04)
  (ti-menu-load-string "/define/materials/change-create air metal 
                        yes constant 7800 no no yes constant 0.005 
                        no no no yes")
  (ti-menu-load-string "/define/materials/change-create metal gas 
                        yes constant 1 no no yes constant 0.001 
                        no no no no")
  
  (ti-menu-load-string "/define/models/energy? no")               ; energy off
                                                                         ; VOF
  (ti-menu-load-string "/define/models/multiphase/model vof")
  (ti-menu-load-string "/define/models/multiphase/body-force-formulation yes")
  (ti-menu-load-string "/define/models/multiphase/number-of-phases 2")
  (ti-menu-load-string "/define/models/multiphase/interface-modeling-options 
                        0 no")
                                                                      ; phases
  (ti-menu-load-string "/define/phases/phase-domain phase-1 phase1-metal yes metal")
  (ti-menu-load-string "/define/phases/phase-domain phase-2 phase2-gas yes gas")
)

; ------------------------------------------------------------------------ DPM

(define (set05)
  (ti-menu-load-string "/define/models/dpm/options/virtual-mass-force 
                        yes 0.5")
  (ti-menu-load-string "/define/models/dpm/options/pressure-gradient-force 
                        yes")
  (ti-menu-load-string "/define/models/dpm/interaction/coupled-calculations? 
                        yes")
  (ti-menu-load-string "/define/models/dpm/interaction/dpm-iteration-interval 
                        30")
  (ti-menu-load-string "/define/models/dpm/interaction/update-dpm-sources-every-flow-iteration? 
                        yes")
  (ti-menu-load-string "/define/models/dpm/numerics/automated-scheme-selection? 
                        yes implicit trapezoidal")
  (ti-menu-load-string "/define/models/dpm/unsteady-tracking yes yes")
  (ti-menu-load-string "/define/models/dpm/numerics/tracking-parameters 
                        1000 no 5")
)

; ----------------------------------------------------------------- injections

(define (set06)
  (ti-menu-load-string "/define/injections/create-injection a1 
                        no yes group no 5 yes no 1 0.15 no no no no no 
                        -0.5275 -0.5325 
                        0.188 0.169 
                        2.9 2.9 
                        0 0 0 0 0 0 
                        0.01 0.01 
                        0.00106 0.00106 
                        0 1000000")
  (ti-menu-load-string "/define/injections/inj-prop/set/pick no a1 () no")
  (ti-menu-load-string "/define/injections/inj-prop/set/physical/drag 
                        \"drag_singh_dp::libudf_cfd\"")
  
  (ti-menu-load-string "/define/injections/create-injection a2 
                        no yes group no 5 yes no 1 0.15 no no no no no 
                        -0.6275 -0.6225 
                        -0.188 -0.169 
                        2.9 2.9 
                        0 0 0 0 0 0 
                        0.01 0.01 
                        0.00106 0.00106 
                        0 1000000")
  (ti-menu-load-string "/define/injections/inj-prop/set/pick no a2 () no")
  (ti-menu-load-string "/define/injections/inj-prop/set/physical/drag 
                        \"drag_singh_dp::libudf_cfd\"")
  
  (ti-menu-load-string "/define/injections/create-injection a3 
                        no yes group no 5 yes no 1 0.15 no no no no no 
                        -0.3895 -0.4085 
                        -0.05 -0.045 
                        2.9 2.9 
                        0 0 0 0 0 0 
                        0.01 0.01 
                        0.00106 0.00106 
                        0 1000000")
  (ti-menu-load-string "/define/injections/inj-prop/set/pick no a3 () no")
  (ti-menu-load-string "/define/injections/inj-prop/set/physical/drag 
                        \"drag_singh_dp::libudf_cfd\"")
  
  (ti-menu-load-string "/define/injections/create-injection a4 
                        no yes group no 5 yes no 1 0.15 no no no no no 
                        -0.7655 -0.7465 
                        0.05 0.045 
                        2.9 2.9 
                        0 0 0 0 0 0 
                        0.01 0.01 
                        0.00106 0.00106 
                        0 1000000")
  (ti-menu-load-string "/define/injections/inj-prop/set/pick no a4 () no")
  (ti-menu-load-string "/define/injections/inj-prop/set/physical/drag 
                        \"drag_singh_dp::libudf_cfd\"")
  
  (ti-menu-load-string "/define/injections/create-injection b1 
                        no yes group no 5 yes no 1 0.15 no no no no no 
                        -0.4175 -0.4345 
                        0.122 0.1 
                        3.15 3.15 
                        0 0 0 0 0 0 
                        0.01 0.01 
                        0.00106 0.00106 
                        0 1000000")
  (ti-menu-load-string "/define/injections/inj-prop/set/pick no b1 () no")
  (ti-menu-load-string "/define/injections/inj-prop/set/physical/drag 
                        \"drag_singh_dp::libudf_cfd\"")
  
  (ti-menu-load-string "/define/injections/create-injection b2 
                        no yes group no 5 yes no 1 0.15 no no no no no 
                        -0.7375 -0.7205 
                        -0.122 -0.1 
                        3.15 3.15 
                        0 0 0 0 0 0 
                        0.01 0.01 
                        0.00106 0.00106 
                        0 1000000")
  (ti-menu-load-string "/define/injections/inj-prop/set/pick no b2 () no")
  (ti-menu-load-string "/define/injections/inj-prop/set/physical/drag 
                        \"drag_singh_dp::libudf_cfd\"")
  
  (ti-menu-load-string "/define/injections/create-injection b3 
                        no yes group no 5 yes no 1 0.15 no no no no no 
                        -0.6895 -0.6775 
                        0.16 0.143 
                        3.15 3.15 
                        0 0 0 0 0 0 
                        0.01 0.01 
                        0.00106 0.00106 
                        0 1000000")
  (ti-menu-load-string "/define/injections/inj-prop/set/pick no b3 () no")
  (ti-menu-load-string "/define/injections/inj-prop/set/physical/drag 
                        \"drag_singh_dp::libudf_cfd\"")
  
  (ti-menu-load-string "/define/injections/create-injection b4 
                        no yes group no 5 yes no 1 0.15 no no no no no 
                        -0.4655 -0.4775 
                        -0.16 -0.143 
                        3.15 3.15 
                        0 0 0 0 0 0 
                        0.01 0.01 
                        0.00106 0.00106 
                        0 1000000")
  (ti-menu-load-string "/define/injections/inj-prop/set/pick no b4 () no")
  (ti-menu-load-string "/define/injections/inj-prop/set/physical/drag 
                        \"drag_singh_dp::libudf_cfd\"")
  
  (ti-menu-load-string "/define/materials/change-create anthracite part_bubble 
                        yes constant 1 no yes")
)

; -------------------------------------------------------- boundary conditions

(define (set07)
  (ti-menu-load-string "/mesh/modify-zones/fuse-face-zones int_down_1 
                        int_down_1_slave () int_down")
  (ti-menu-load-string "/mesh/modify-zones/fuse-face-zones int_up_1 
                        int_up_1_slave () int_up")
                        
  (ti-menu-load-string "/define/boundary-conditions/modify-zones/zone-type 
                        sym_ladle_surf symmetry")
  
  (ti-menu-load-string "/define/boundary-conditions/pressure-outlet p_out 
                        mixture no 0 no yes 
                        no no yes 5 10
                        no
                        yes
                        no")
                        
  (ti-menu-load-string "/define/boundary-conditions/pressure-outlet p_out 
                        phase2-gas yes no 1")
)

; ----------------------------------------------------------- solution methods

(define (set08)
                                                           ; vof - compressive
  (ti-menu-load-string "/solve/set/discretization-scheme/mp 28")
                                                     ; momentum - second order
  ;(ti-menu-load-string "/solve/set/discretization-scheme/mom 1")
)

; ------------------------------------------------------------------- monitors

(define (set09)
  (ti-menu-load-string "/solve/report-definitions/add mass_int_vel 
                        volume-massintegral field mixture velocity-magnitude 
                        zone-names 1 () quit")
  (ti-menu-load-string "/solve/report-plots/add mass_int_vel 
                        report-defs mass_int_vel () 
                        title \"mass_int_vel\" quit")
  
  (ti-menu-load-string "/solve/report-definitions/add mass_metal 
                        volume-mass phase phase1-metal 
                        zone-names 1 () quit")
  (ti-menu-load-string "/solve/report-plots/add mass_metal 
                        report-defs mass_metal () 
                        title \"mass_metal\" quit")
)

; ----------------------------------------------------- user defined functions

(define (set10)

  (ti-menu-load-string "/define/user-defined/compiled-functions load 
                        \"libudf_cfd\"")
  (ti-menu-load-string (format #f "/define/user-defined/user-defined-memory 
                                   ~d" UDM_places))
  (ti-menu-load-string "/define/user-defined/function-hooks/initialization 
                        \"init_VOF::libudf_cfd\" \"\"")
  (ti-menu-load-string "/define/user-defined/function-hooks/execute-at-end 
                        \"setDPMvalues::libudf_cfd\" 
                        \"DPM_4way_coupling::libudf_cfd\" 
                        \"VOF_LES_values::libudf_cfd\" 
                        \"limit_vel::libudf_cfd\"
                        \"limit_gas_in_melt::libudf_cfd\"
                        \"adjust_global_steel_mass::libudf_cfd\"
                        \"\"")
  (ti-menu-load-string (format #f "/define/models/dpm/user-defined 
                                   \"DPM_body_force::libudf_cfd\" 
                                   \"none\" \"none\" 
                                   \"particle_scalar_update::libudf_cfd\" 
                                   \"none\" ~d" DPM_places))
  (ti-menu-load-string "/define/boundary-conditions/fluid fluid-1 mixture 
                        yes 
                        1 no yes \"xmom_source::libudf_cfd\" 
                        1 no yes \"ymom_source::libudf_cfd\"  
                        1 no yes \"zmom_source::libudf_cfd\" 
                        0
                        0
                        no no no 0 no 0 no 0 no 0 no 0 no 1 no no no no")
                        
  (ti-menu-load-string "/define/boundary-conditions/fluid fluid-1 phase1-metal 
                        yes 1 no yes \"steel_mass_control_source::libudf_cfd\" 
                        no no 0 no 0 no 0 no 0 no 0 no 1 no no no no no")
)

; -------------------------------------------------------------- miscellaneous

(define (set11)
      ; keep temporary solver from beeing freed - something, i've forgotten...
  (ti-menu-load-string "/solve/set/expert no no no no")
  (ti-menu-load-string "(rpsetvar 'amg/protective-enhanced? #t)")
  (ti-menu-load-string "/solve/set/flow-warnings? no")
                                                           ; graphics settings
  (ti-menu-load-string "/views/read-views \"views.vw\"")
  (ti-menu-load-string "/views/camera/projection orthographic")
  (ti-menu-load-string "/display/set/lights/headlight-on? no")
  (ti-menu-load-string "/display/set/lights/lights-on? no")
)

; --------------------------------------------------------- init and some more

(define (set12)
  (ti-menu-load-string "/solve/initialize/initialize-flow")
  (ti-menu-load-string "/solve/set/transient-controls/max-iterations-per-time-step 30")
  (ti-menu-load-string "/solve/set/transient-controls/number-of-time-steps 500")
  (ti-menu-load-string "/solve/set/transient-controls/time-step-size 0.005")
  (ti-menu-load-string "/solve/set/reporting-interval 10")
  
  (ti-menu-load-string "/surface/iso-surface mixture y-coordinate y=0 
                        () () 0 ()")
  (ti-menu-load-string "/surface/iso-surface phase1-metal vof 
                        surface-metal-0.5 () () 0.5 ()")
  (ti-menu-load-string "/surface/zone-surface interior-surface interior-1")
  
  (ti-menu-load-string "/display/objects/create mesh mesh-1 
                        edge-type outline quit 
                        options edges? yes faces? no quit 
                        surfaces-list w_down_1 w_up_1 w_vc w_vc_bottom wall 
                        () quit")
  (ti-menu-load-string "/display/objects/create mesh mesh-2 
                        coloring manual faces \"light-red\" quit 
                        surfaces-list surface-metal-0.5 () quit")
  (ti-menu-load-string "/display/objects/create create particle-tracks 
                        particle-tracks-1 
                        color-map color \"bgr\" quit 
                        field mixture velocity-magnitude 
                        injections-list a1 a2 a3 a4 b1 b2 b3 b4 () 
                        options quit 
                        range auto-range quit 
                        style-attribute sphere-lod 8 
                        sphere-settings scale 5 quit style sphere quit quit")
  (ti-menu-load-string "/display/objects/create create scene scene-1 
                        graphics-objects add mesh-1 transparency 40 quit 
                        add mesh-2 transparency 50 quit 
                        add particle-tracks-1 quit quit quit")
  
  ;(ti-menu-load-string "/display/objects/display mesh-1")
  (ti-menu-load-string "/display/objects/display scene-1")
  (ti-menu-load-string "/display/views/restore-view view-0")
  
  ;(ti-menu-load-string "")
  
  (ti-menu-load-string "/file/write-case-data \"01_setup.cas.h5\" ok")
)

; ----------------------------------------------------- clean up

(define (set13)

  (ti-menu-load-string "!mv 01_setup.* ./ansys_fluent/")
  
  (ti-menu-load-string "!mv *.trn ./ansys_fluent/")
  
  (ti-menu-load-string "!rm *.msh")
   
  (ti-menu-load-string "!rm udf*")
   
  (ti-menu-load-string "!rm *.vw")
  
)

; ----------------------------------------------------------------------------
; -------------------------------------------------------------------- SET ALL

(define (set_case)
    (set00)
    (set01)
    (set02)
    (set03)
    (set04)
    (set05)
    (set06)
    (set07)
    (set08)
    (set09)
    (set10)
    (set11)
    (set12)
    (set13)
)

; ----------------------------------------------------------------------------

