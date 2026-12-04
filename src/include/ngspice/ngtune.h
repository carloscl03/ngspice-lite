/* ngtune.h - num_threads=auto: on-line choice of the thread count of the
 * parallel device loops (ngpool). See src/maths/ni/ngtune.c. */
#ifndef ngspice_NGTUNE_H
#define ngspice_NGTUNE_H

#include "ngspice/cktdefs.h"

/* true if `set num_threads=auto` or NGSPICE_THREADS=auto */
int ngtune_requested(void);

/* largest thread count the tuner may use: `set autotune_max`, else the
 * online CPUs (at most 64); CKTsetup creates the pool with this many */
int ngtune_max_threads(void);

/* called from CKTsetup after the pool was configured with `capacity`
 * threads (0 when the pool is off and OpenMP threads are tuned instead);
 * reads the autotune_* options and starts the tuner for this circuit */
void ngtune_setup(CKTcircuit *ckt, int capacity);

/* called at the top of every Newton iteration (NIiter): measures the time
 * of the iteration that just ended and may change the thread count */
void ngtune_iter(CKTcircuit *ckt);

/* thread count currently in use by the tuner (0 if the tuner is off) */
int ngtune_threads(void);

#endif
