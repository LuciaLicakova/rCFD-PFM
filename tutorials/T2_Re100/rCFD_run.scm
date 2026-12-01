; T2 Re100 rCFD wash-out run

(define (rCFD_t2_call udf)
    (ti-menu-load-string
        (format #f "/define/user-defined/execute-on-demand \"~a\"" udf))
)

(define (rCFD_t2_init)
    (ti-menu-load-string "/file/read-case-data box_Re100_END_rCFD_PREP.cas.h5")
    (ti-menu-load-string "/define/user-defined/compiled-functions load libudf_rcfd_run")
    (rCFD_t2_call "rCFD_init_all::libudf_rcfd_run")
    (rCFD_t2_call "rCFD_read_DB::libudf_rcfd_run")
)

(define (rCFD_t2_run_block)
    (rCFD_t2_call "rCFD_run::libudf_rcfd_run")
)

(define (rCFD_t2_run_blocks n)
    (do ((i 0 (+ i 1)))
        ((>= i n))
        (rCFD_t2_run_block)
    )
)

(define (rCFD_t2_save)
    (ti-menu-load-string "/file/write-case-data box_Re100_END_rCFD_RUN.cas.h5")
    (rCFD_t2_call "rCFD_free_all::libudf_rcfd_run")
)