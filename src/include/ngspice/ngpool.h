/* ngpool.h - persistent worker pool for the parallel device load loops.
 * See src/maths/ni/ngpool.c. */
#ifndef ngspice_NGPOOL_H
#define ngspice_NGPOOL_H

#include "ngspice/cktdefs.h"

typedef int (*ngpool_item_fn)(int idx, void *arg);

/* job shared by the device loaders: the instance array and the circuit */
struct ngpool_devjob {
    void **inst;
    CKTcircuit *ckt;
};

/* start (or resize) the pool with nthreads threads including the caller;
 * returns the number in use, 0 when the pool is off */
int ngpool_configure(int nthreads);
/* number of threads the device loops should use: the logical limit (see
 * ngpool_set_limit), 1..ngpool_capacity(); 0 when the pool is off */
int ngpool_threads(void);
/* threads the pool has created (including the caller); 0 when off */
int ngpool_capacity(void);
/* use only the first `limit` threads (clamped to 1..capacity) for the
 * following runs; the others stay asleep. Changing it costs nothing: no
 * thread is created or joined. Call only between runs, from the master.
 * Returns the limit in effect. Used by num_threads=auto (ngtune.c). */
int ngpool_set_limit(int limit);
/* index of the calling thread inside the pool: 0 for the master */
int ngpool_tid(void);
void ngpool_stop(void);

/* run fn(i, arg) for i in [0, n) on the pool; returns the last non-zero
 * value returned by fn, 0 if all returned 0 */
int ngpool_run(int n, ngpool_item_fn fn, void *arg);
/* same, with an explicit chunk size (1 = one item per grab) */
int ngpool_run_chunk(int n, ngpool_item_fn fn, void *arg, int chunk);
/* same, on the first nworkers threads only (0 = all); for memory-latency
   bound work that gets slower on SMT siblings */
int ngpool_run_n(int n, ngpool_item_fn fn, void *arg, int chunk, int nworkers);

#endif
