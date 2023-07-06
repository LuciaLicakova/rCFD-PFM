#include "udf.h"
#include "time.h"
#include "sg_mem.h"


/* (C)  2015,2016
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

/* record data */

#define REC_T0          40.2        /* start of recording */
#define REC_DT          0.1         /* interval of recording */
#define REC_N           100         /* number of recorded data frames */

#define REC_CELL_DATA_PER_FRAME 2       /* number of recorded dats sets per frame */
#define REC_N_CELLS_MAX         46000   /* max number of cells per partition
                                           this could be improved by switching to dynamic
                                           allocation of storage */

#define REC_FACE_DATA_PER_FRAME 1       /* number of recorded dats sets per frame */
#define REC_N_FACES_MAX         140000  /* max number of faces per partition */

#define    REC_NORM_MIN         1.0     /* min difference for norm */

#define REC_SEQ_MIN     5           /* min displayed seq length (in frames) */
#define REC_SEQ_MAX     25          /* max displayed seq length */
