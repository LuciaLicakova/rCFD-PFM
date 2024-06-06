;; fluent 3ddp -t8 -g < prep_auto.scm | tee prep_auto.trn

(load "./rCFD_prep.scm" )
(rCFD_prep)
(ti-menu-load-string "/exit OK")

