;; fluent 3ddp -t8 -g < prep_auto.scm | tee prep_auto.trn

(load "./rCFD_run.scm" )
(rCFD_run)
(ti-menu-load-string "/exit OK")

