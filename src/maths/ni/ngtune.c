/* ngtune.c - `set num_threads=auto`: choose the thread count of the
 * parallel device loops on line, from measured Newton iterations.
 *
 * Why on line: the best thread count depends on the machine (per-core
 * speed falls as cores wake up on a power-limited laptop, P- and E-cores,
 * memory bandwidth) and on the circuit (instances that do not fit in the
 * cache saturate the memory earlier; tiny circuits do not pay for waking
 * threads). Measured on a Core 7 230H (WSL2, 16 logical CPUs), a
 * ~20 k-transistor sky130 netlist: 4 threads give the same wall time as 16
 * with a third of the CPU time; on the 4-core Ryzen the optimum differs.
 * A formula fitted on one machine is wrong on the next, but every Newton
 * iteration repeats the same work, so it can simply be measured.
 *
 * How:
 *  - The pool is created once with the maximum thread count; a candidate
 *    is applied with ngpool_set_limit(), which only changes how many
 *    threads are woken (no thread is created or joined).
 *  - The metric is the wall time of a whole Newton iteration (top of NIiter
 *    to top of NIiter): load, factorisation, solve, convergence test and,
 *    between time points, step control. Spinning workers can slow the
 *    serial phases, so measuring only the parallel region would mislead.
 *  - Candidates 1,2,3,4,6,8,12,16,24,32,48,64 (up to autotune_max) run in
 *    interleaved blocks: round r runs a block of `autotune_block` iterations
 *    of every live candidate, ascending on even rounds and descending on
 *    odd ones, so a change of phase (operating point -> transient, a
 *    warming CPU) affects all candidates alike. The first iteration of a
 *    block is discarded (it rebuilds the per-thread stamp tables and the
 *    KLU level schedule).
 *  - From the second round on (one ascending and one descending round must
 *    be in, so that phase changes have hit every candidate), candidates
 *    whose median is above autotune_prune x the best median are dropped.
 *  - Decision: the SMALLEST thread count whose median is within
 *    autotune_tol of the best (same speed with fewer cores means less heat
 *    and less throttling of the serial parts).
 *  - Every autotune_recheck iterations the chosen count and its neighbours
 *    in the list are measured again (2 rounds) and the choice may move.
 *  - The decision is cached per CPU model, CPU count and circuit size
 *    (log2 buckets of instances and equations); a later run of a similar
 *    circuit only checks the cached count and its neighbours.
 *  - Circuits whose largest device model has fewer instances than
 *    omp_min_inst never run a parallel loop: 1 thread, no exploration.
 *
 * Options (.spiceinit / .control `set`):
 *   num_threads=auto        enable (or environment NGSPICE_THREADS=auto)
 *   autotune_max=N          largest count tried (default: online CPUs)
 *   autotune_tol=R          tolerance of the decision (default 0.05)
 *   autotune_prune=R        drop candidates slower than R x best (1.25)
 *   autotune_block=N        measured iterations per block (6)
 *   autotune_rounds=N       rounds of the first exploration (3)
 *   autotune_warmup=N       iterations before exploring (6)
 *   autotune_recheck=N      iterations between re-checks, 0 = never (4000)
 *   autotune_cache=PATH     decision cache, "off" to disable
 *                           (default $HOME/.cache/ngspice-lite/autotune.txt;
 *                           environment NGSPICE_TUNE_CACHE overrides)
 * Diagnostics: NGSPICE_TUNETRACE=1 prints every block, every pruning and
 * decision with the medians, and at exit the iterations and time spent
 * with each thread count. Without it only one "Note:" line per decision.
 *
 * Note: different thread counts sum the shared matrix entries in a
 * different order, so runs are not bit-identical across counts (differences
 * at the rounding level). For bit-reproducible runs set a fixed count.
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/devdefs.h"
#include "ngspice/gendefs.h"
#include "ngspice/cpextern.h"
#include "ngspice/ngpool.h"
#include "ngspice/ngtune.h"

#include <stddef.h>
#include <time.h>
#include <math.h>
#include <errno.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef USE_OMP
#include <omp.h>
#endif

#define NT_MAXC 16                /* candidates per exploration */
#define NT_MAXS 512               /* samples kept per candidate */
#define NT_MAXT 64                /* largest thread count */
#define NT_MAXDT 2.0              /* samples above this (s) are ignored */

enum { NT_OFF, NT_WARMUP, NT_EXPLORE, NT_STEADY };
enum { NT_FULL, NT_CACHED, NT_RECHECK };

static const int nt_sched[] = { 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64 };
#define NT_NSCHED ((int) (sizeof nt_sched / sizeof nt_sched[0]))

static struct ntstate {
    CKTcircuit *ckt;
    int state, trace, usepool, maxthreads;
    /* options */
    double tol, prune;
    int block, rounds, warmup, discard, recheck;
    char cache[512];
    /* circuit */
    long ninst, maxmodel;
    int neq;
    char key[320];
    /* current exploration */
    int reason, nc, nrounds;
    int cand[NT_MAXC], alive[NT_MAXC], ns[NT_MAXC];
    double s[NT_MAXC][NT_MAXS];
    int ci, pos, round, dir;
    long explore_start;
    /* state */
    int cur;                      /* thread count in effect now */
    int chosen;
    double chosen_med;
    long iter, steady_since, explore_iters;
    double tprev;
    int ndecisions;
    /* statistics (kept across setups: must stay last, from used_n on) */
    long used_n[NT_MAXT + 1];
    long pauses;
    double paused_t;
    double used_t[NT_MAXT + 1];
} nt;

static int nt_report_registered = 0;


/* ------------------------------------------------------------- helpers */

static double nt_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1e-9 * (double) ts.tv_nsec;
}

static int nt_cmp(const void *a, const void *b)
{
    double x = *(const double *) a, y = *(const double *) b;
    return (x > y) - (x < y);
}

/* median of the samples of candidate k (inf if none) */
static double nt_median(int k)
{
    double tmp[NT_MAXS];
    int n = nt.ns[k];
    if (n <= 0)
        return HUGE_VAL;
    memcpy(tmp, nt.s[k], (size_t) n * sizeof(double));
    qsort(tmp, (size_t) n, sizeof(double), nt_cmp);
    return n % 2 ? tmp[n / 2] : 0.5 * (tmp[n / 2 - 1] + tmp[n / 2]);
}

static int nt_online_cpus(void)
{
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (int) n : 1;
}

static void nt_apply(int T)
{
    if (T < 1)
        T = 1;
    if (T > nt.maxthreads)
        T = nt.maxthreads;
    if (nt.usepool)
        T = ngpool_set_limit(T);
#ifdef USE_OMP
    else
        omp_set_num_threads(T);
#endif
    nt.cur = T;
}

static int nt_sched_index(int T)
{
    int i;
    for (i = 0; i < NT_NSCHED; i++)
        if (nt_sched[i] >= T)
            return i;
    return NT_NSCHED - 1;
}

static int nt_ilog2(long v)
{
    int r = 0;
    while (v > 1) {
        v >>= 1;
        r++;
    }
    return r;
}


/* ------------------------------------------------- circuit size and key */

static void nt_measure_circuit(CKTcircuit *ckt)
{
    int i;
    nt.ninst = 0;
    nt.maxmodel = 0;
    for (i = 0; i < DEVmaxnum; i++) {
        GENmodel *m;
        if (!DEVices[i] || !ckt->CKThead[i])
            continue;
        for (m = ckt->CKThead[i]; m; m = m->GENnextModel) {
            GENinstance *in;
            long c = 0;
            for (in = m->GENinstances; in; in = in->GENnextInstance)
                c++;
            nt.ninst += c;
            if (c > nt.maxmodel)
                nt.maxmodel = c;
        }
    }
    nt.neq = ckt->CKTmaxEqNum;
}

static void nt_make_key(void)
{
    char model[128] = "unknown-cpu";
    FILE *f = fopen("/proc/cpuinfo", "r");
    if (f) {
        char line[512];
        while (fgets(line, sizeof line, f))
            if (!strncmp(line, "model name", 10)) {
                char *p = strchr(line, ':');
                if (p) {
                    size_t n;
                    p++;
                    while (*p == ' ' || *p == '\t')
                        p++;
                    strncpy(model, p, sizeof model - 1);
                    model[sizeof model - 1] = '\0';
                    n = strlen(model);
                    while (n && (model[n - 1] == '\n' || model[n - 1] == ' '))
                        model[--n] = '\0';
                }
                break;
            }
        fclose(f);
    }
    {   /* tabs separate the fields of the cache file */
        char *p;
        for (p = model; *p; p++)
            if (*p == '\t')
                *p = ' ';
    }
    snprintf(nt.key, sizeof nt.key, "%s|cpus=%d|max=%d|inst=2^%d|eq=2^%d|pool=%d",
             model, nt_online_cpus(), nt.maxthreads, nt_ilog2(nt.ninst), nt_ilog2(nt.neq), nt.usepool);
}


/* ----------------------------------------------------------- the cache */

static void nt_mkdirs(const char *path)
{
    char tmp[512], *p;
    strncpy(tmp, path, sizeof tmp - 1);
    tmp[sizeof tmp - 1] = '\0';
    for (p = tmp + 1; *p; p++)
        if (*p == '/') {
            *p = '\0';
            if (mkdir(tmp, 0755) && errno != EEXIST)
                return;
            *p = '/';
        }
}

/* last cached thread count for the key, 0 if none */
static int nt_cache_lookup(void)
{
    FILE *f;
    char line[1024];
    int T = 0;
    size_t kl = strlen(nt.key);
    if (!nt.cache[0])
        return 0;
    f = fopen(nt.cache, "r");
    if (!f)
        return 0;
    while (fgets(line, sizeof line, f))
        if (!strncmp(line, nt.key, kl) && line[kl] == '\t') {
            int t = atoi(line + kl + 1);
            if (t >= 1 && t <= nt.maxthreads)
                T = t;
        }
    fclose(f);
    return T;
}

static void nt_cache_store(int T, double med)
{
    FILE *f;
    time_t now = time(NULL);
    char date[32];
    if (!nt.cache[0])
        return;
    nt_mkdirs(nt.cache);
    f = fopen(nt.cache, "a");
    if (!f) {
        if (nt.trace)
            fprintf(stderr, "TUNE cache: cannot write %s: %s\n", nt.cache, strerror(errno));
        return;
    }
    strftime(date, sizeof date, "%Y-%m-%dT%H:%M:%S", localtime(&now));
    fprintf(f, "%s\t%d\t%.4f\t%s\n", nt.key, T, 1e3 * med, date);
    fclose(f);
}


/* --------------------------------------------------------- exploration */

static int nt_next_alive(int from, int dir)
{
    int k;
    for (k = from; k >= 0 && k < nt.nc; k += dir)
        if (nt.alive[k])
            return k;
    return -1;
}

static int nt_nalive(void)
{
    int k, n = 0;
    for (k = 0; k < nt.nc; k++)
        n += nt.alive[k];
    return n;
}

static const char *nt_reason_name(int r)
{
    return r == NT_FULL ? "full" : r == NT_CACHED ? "cached" : "recheck";
}

static void nt_start_explore(const int *cand, int n, int nrounds, int reason)
{
    int k;
    if (n > NT_MAXC)
        n = NT_MAXC;
    nt.reason = reason;
    nt.nc = n;
    nt.nrounds = nrounds;
    for (k = 0; k < n; k++) {
        nt.cand[k] = cand[k];
        nt.alive[k] = 1;
        nt.ns[k] = 0;
    }
    nt.round = 0;
    nt.dir = 1;
    nt.ci = 0;
    nt.pos = 0;
    nt.explore_start = nt.iter;
    nt.state = NT_EXPLORE;
    nt_apply(nt.cand[0]);
    if (nt.trace) {
        fprintf(stderr, "TUNE explore (%s) at iteration %ld: candidates", nt_reason_name(reason), nt.iter);
        for (k = 0; k < n; k++)
            fprintf(stderr, " %d", cand[k]);
        fprintf(stderr, ", %d rounds of %d+%d iterations\n", nrounds, nt.discard, nt.block);
    }
}

/* the chosen count and its neighbours in the schedule */
static int nt_neighbours(int T, int *out)
{
    int i = nt_sched_index(T), n = 0;
    if (i > 0 && nt_sched[i - 1] <= nt.maxthreads)
        out[n++] = nt_sched[i - 1];
    if (nt_sched[i] <= nt.maxthreads)
        out[n++] = nt_sched[i];
    if (i + 1 < NT_NSCHED && nt_sched[i + 1] <= nt.maxthreads)
        out[n++] = nt_sched[i + 1];
    return n;
}

static void nt_decide(void)
{
    int k, best = -1, pick = -1, prev = nt.chosen;
    double med[NT_MAXC], bmed = HUGE_VAL;
    for (k = 0; k < nt.nc; k++) {
        med[k] = nt_median(k);
        if (nt.alive[k] && med[k] < bmed) {
            bmed = med[k];
            best = k;
        }
    }
    if (best < 0) {             /* no sample at all: keep what we had */
        nt.state = NT_STEADY;
        nt.steady_since = nt.iter;
        if (prev > 0)
            nt_apply(prev);
        return;
    }
    for (k = 0; k < nt.nc; k++)   /* candidates are ascending */
        if (nt.alive[k] && med[k] <= bmed * (1.0 + nt.tol)) {
            pick = k;
            break;
        }
    /* hysteresis on re-checks: the thread count in use stays unless the
       pick beats it by more than tol (a 2-round re-check is short and
       transient phases move the medians; flapping costs table rebuilds) */
    if (nt.reason == NT_RECHECK && prev > 0)
        for (k = 0; k < nt.nc; k++)
            if (nt.cand[k] == prev && nt.alive[k] && nt.ns[k] > 0 &&
                med[k] <= med[pick] * (1.0 + nt.tol)) {
                if (nt.trace && k != pick)
                    fprintf(stderr, "TUNE hysteresis: keep %d threads (%.3f ms) over %d (%.3f ms), within tol\n",
                            prev, 1e3 * med[k], nt.cand[pick], 1e3 * med[pick]);
                pick = k;
                break;
            }
    nt.chosen = nt.cand[pick];
    nt.chosen_med = med[pick];
    nt.explore_iters += nt.iter - nt.explore_start;
    nt.state = NT_STEADY;
    nt.steady_since = nt.iter;
    nt.ndecisions++;
    nt_apply(nt.chosen);

    if (nt.trace) {
        fprintf(stderr, "TUNE decide (%s) at iteration %ld after %ld exploring:", nt_reason_name(nt.reason),
                nt.iter, nt.iter - nt.explore_start);
        for (k = 0; k < nt.nc; k++)
            fprintf(stderr, " %d:%s%.3fms(n=%d)", nt.cand[k], nt.alive[k] ? "" : "x", 1e3 * med[k], nt.ns[k]);
        fprintf(stderr, " -> %d threads (best %d at %.3f ms, tol %.0f%%)\n", nt.chosen, nt.cand[best],
                1e3 * bmed, 100 * nt.tol);
    }
    if (nt.chosen != prev)
        printf("Note: num_threads=auto: %d thread%s (%.2f ms per iteration; fastest: %d at %.2f ms; %s)\n",
               nt.chosen, nt.chosen == 1 ? "" : "s", 1e3 * nt.chosen_med, nt.cand[best], 1e3 * bmed,
               nt.reason == NT_RECHECK ? "re-check" : nt.reason == NT_CACHED ? "cache confirmed" : "explored");
    if (nt.reason != NT_RECHECK || nt.chosen != prev)
        nt_cache_store(nt.chosen, nt.chosen_med);
}

static void nt_end_round(void)
{
    int k;
    double bmed = HUGE_VAL, med[NT_MAXC];
    for (k = 0; k < nt.nc; k++) {
        med[k] = nt_median(k);
        if (nt.alive[k] && med[k] < bmed)
            bmed = med[k];
    }
    if (nt.trace) {
        fprintf(stderr, "TUNE round %d:", nt.round);
        for (k = 0; k < nt.nc; k++)
            if (nt.alive[k])
                fprintf(stderr, " %d:%.3fms", nt.cand[k], 1e3 * med[k]);
        fprintf(stderr, "\n");
    }
    /* no pruning before an ascending and a descending round are both in:
       with one round a candidate whose block fell on an expensive phase
       (e.g. the operating-point iterations) looks slow for no reason
       (seen: 3 threads 2.25 ms vs 1.1 ms for 2 and 4 in round 0) */
    if (nt.round < 1) {
        nt.round++;
        return;
    }
    for (k = 0; k < nt.nc; k++)
        if (nt.alive[k] && med[k] > nt.prune * bmed && nt_nalive() > 1) {
            nt.alive[k] = 0;
            if (nt.trace)
                fprintf(stderr, "TUNE prune %d threads: %.3f ms > %.2f x best %.3f ms\n", nt.cand[k],
                        1e3 * med[k], nt.prune, 1e3 * bmed);
        }
    nt.round++;
}

/* the block of candidate nt.ci is complete: move to the next one */
static void nt_advance(void)
{
    int k;
    nt.pos = 0;
    k = nt_next_alive(nt.ci + nt.dir, nt.dir);
    if (k < 0) {
        nt_end_round();
        if (nt.round >= nt.nrounds || nt_nalive() <= 1) {
            nt_decide();
            return;
        }
        nt.dir = (nt.round % 2 == 0) ? 1 : -1;
        k = nt_next_alive(nt.dir > 0 ? 0 : nt.nc - 1, nt.dir);
    }
    nt.ci = k;
    nt_apply(nt.cand[k]);
}

static void nt_begin(CKTcircuit *ckt)
{
    int cand[NT_MAXC], n = 0, i, T0;
    nt_measure_circuit(ckt);
    nt_make_key();
    if (nt.trace)
        fprintf(stderr, "TUNE circuit: %ld instances (largest model %ld, omp_min_inst %d), %d equations; key %s\n",
                nt.ninst, nt.maxmodel, ckt->CKTompMinInst, nt.neq, nt.key);
    if (nt.maxmodel < ckt->CKTompMinInst || nt.maxthreads < 2) {
        nt.chosen = 1;
        nt_apply(1);
        nt.state = NT_STEADY;
        nt.recheck = 0;
        nt.steady_since = nt.iter;
        printf("Note: num_threads=auto: 1 thread (no device model has %d instances or more)\n", ckt->CKTompMinInst);
        return;
    }
    T0 = nt_cache_lookup();
    if (T0 > 0) {
        if (nt.trace)
            fprintf(stderr, "TUNE cache hit: %d threads in %s\n", T0, nt.cache);
        n = nt_neighbours(T0, cand);
        nt_start_explore(cand, n, 2, NT_CACHED);
        return;
    }
    for (i = 0; i < NT_NSCHED && nt_sched[i] <= nt.maxthreads && n < NT_MAXC; i++)
        cand[n++] = nt_sched[i];
    nt_start_explore(cand, n, nt.rounds, NT_FULL);
}


/* ---------------------------------------------------------------- API */

static void nt_report(void)
{
    int T;
    if (!nt.trace || nt.state == NT_OFF)
        return;
    fprintf(stderr, "TUNE summary: chosen %d threads, %d decisions, %ld of %ld iterations spent exploring\n",
            nt.chosen, nt.ndecisions, nt.explore_iters + (nt.state == NT_EXPLORE ? nt.iter - nt.explore_start : 0),
            nt.iter);
    if (nt.pauses)
        fprintf(stderr, "TUNE   %ld pause%s of %.1f s in total left out (suspend, stopped process, prompt)\n",
                nt.pauses, nt.pauses == 1 ? "" : "s", nt.paused_t);
    for (T = 1; T <= NT_MAXT; T++)
        if (nt.used_n[T])
            fprintf(stderr, "TUNE   %2d threads: %7ld iterations, %8.3f s, %.3f ms/iteration\n", T, nt.used_n[T],
                    nt.used_t[T], 1e3 * nt.used_t[T] / (double) nt.used_n[T]);
}

int ngtune_requested(void)
{
    char buf[64];
    const char *e = getenv("NGSPICE_THREADS");
    if (e)
        return !strcmp(e, "auto");
    if (cp_getvar("num_threads", CP_STRING, buf, sizeof buf))
        return !strcmp(buf, "auto");
    return 0;
}

int ngtune_max_threads(void)
{
    int m = 0;
    if (!cp_getvar("autotune_max", CP_NUM, &m, 0) || m < 1)
        m = nt_online_cpus();
    if (m > NT_MAXT)
        m = NT_MAXT;
    return m;
}

void ngtune_setup(CKTcircuit *ckt, int capacity)
{
    char buf[512];
    const char *e;

    memset(&nt, 0, offsetof(struct ntstate, used_n));   /* keep the statistics across setups */
    nt.ckt = ckt;
    if (capacity < 0) {
        nt.state = NT_OFF;
        return;
    }
    e = getenv("NGSPICE_TUNETRACE");      /* 1: decisions, 2: also every sample */
    nt.trace = e ? (atoi(e) > 1 ? atoi(e) : 1) : 0;
    nt.usepool = capacity >= 2;
    nt.maxthreads = nt.usepool ? capacity : ngtune_max_threads();

    if (!cp_getvar("autotune_tol", CP_REAL, &nt.tol, 0) || nt.tol < 0)
        nt.tol = 0.05;
    if (!cp_getvar("autotune_prune", CP_REAL, &nt.prune, 0) || nt.prune < 1.0)
        nt.prune = 1.25;
    if (!cp_getvar("autotune_block", CP_NUM, &nt.block, 0) || nt.block < 1)
        nt.block = 6;
    if (!cp_getvar("autotune_rounds", CP_NUM, &nt.rounds, 0) || nt.rounds < 1)
        nt.rounds = 3;
    if (!cp_getvar("autotune_warmup", CP_NUM, &nt.warmup, 0) || nt.warmup < 0)
        nt.warmup = 6;
    if (!cp_getvar("autotune_recheck", CP_NUM, &nt.recheck, 0) || nt.recheck < 0)
        nt.recheck = 4000;
    nt.discard = 1;

    e = getenv("NGSPICE_TUNE_CACHE");
    if (e)
        snprintf(nt.cache, sizeof nt.cache, "%s", e);
    else if (cp_getvar("autotune_cache", CP_STRING, buf, sizeof buf))
        snprintf(nt.cache, sizeof nt.cache, "%s", buf);
    else if ((e = getenv("HOME")) != NULL)
        snprintf(nt.cache, sizeof nt.cache, "%s/.cache/ngspice-lite/autotune.txt", e);
    if (!strcmp(nt.cache, "off") || !strcmp(nt.cache, "none"))
        nt.cache[0] = '\0';

    /* until the exploration starts, run with a middle count */
    nt_apply(nt.maxthreads < 4 ? nt.maxthreads : 4);
    nt.state = NT_WARMUP;
    if (nt.trace) {
        fprintf(stderr, "TUNE setup: %s, up to %d threads, tol %.2f prune %.2f block %d rounds %d warmup %d recheck %d cache %s\n",
                nt.usepool ? "pool" : "OpenMP", nt.maxthreads, nt.tol, nt.prune, nt.block, nt.rounds, nt.warmup,
                nt.recheck, nt.cache[0] ? nt.cache : "off");
        if (!nt_report_registered) {
            atexit(nt_report);
            nt_report_registered = 1;
        }
    }
}

int ngtune_threads(void)
{
    return nt.state == NT_OFF ? 0 : nt.cur;
}

void ngtune_iter(CKTcircuit *ckt)
{
    double t;
    if (nt.state == NT_OFF || ckt != nt.ckt)
        return;
    t = nt_now();
    if (nt.tprev > 0) {
        double dt = t - nt.tprev;
        int ran = nt.cur;       /* count in effect during the iteration that ended */
        if (dt >= NT_MAXDT) {
            /* a pause, not an iteration: host suspend (seen: a laptop that
               went to sleep added 318 s to one run), a stopped process, an
               interactive prompt. Kept out of samples and statistics. */
            nt.pauses++;
            nt.paused_t += dt;
            if (nt.trace)
                fprintf(stderr, "TUNE pause of %.1f s at iteration %ld ignored\n", dt, nt.iter);
        } else if (ran >= 1 && ran <= NT_MAXT) {
            nt.used_n[ran]++;
            nt.used_t[ran] += dt;
        }
        nt.iter++;
        switch (nt.state) {
        case NT_WARMUP:
            if (nt.iter >= nt.warmup)
                nt_begin(ckt);
            break;
        case NT_EXPLORE:
            if (nt.pos >= nt.discard && dt < NT_MAXDT && nt.ns[nt.ci] < NT_MAXS)
                nt.s[nt.ci][nt.ns[nt.ci]++] = dt;
            if (nt.trace > 1)
                fprintf(stderr, "TUNE sample %d threads pos %d: %.3f ms\n", ran, nt.pos, 1e3 * dt);
            if (++nt.pos >= nt.discard + nt.block)
                nt_advance();
            break;
        case NT_STEADY:
            if (nt.recheck > 0 && nt.iter - nt.steady_since >= nt.recheck) {
                int cand[NT_MAXC], n = nt_neighbours(nt.chosen, cand);
                if (n > 1)
                    nt_start_explore(cand, n, 2, NT_RECHECK);
                else
                    nt.steady_since = nt.iter;
            }
            break;
        }
    }
    nt.tprev = nt_now();
}
