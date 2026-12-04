/* gpu-experimental: dense ids for matrix-entry pointers.

   The parallel-stamp tables (BSIM4v5, CAP) need, for every matrix pointer a
   device holds, "which thread range touches it" and "which shared slot it
   got". Keyed by pointer through nghash this cost ~140 ms per build on the
   ~20 k-instance netlist (x 70 pointers, three hashed passes plus
   freeing the tables), paid again every time num_threads=auto switches T.

   With KLU every stamped entry lives in the CSC value array Ax, so its offset
   in Ax is already a dense id in [0, nz): two int arrays indexed by it replace
   the hashes. Pointers outside Ax (the ground trash cell, or every pointer
   when the Sparse 1.3 path is used) get ids nz, nz+1, ... through a small
   hash, so the map is correct for any pointer, only slower for those. */
#ifndef NGSPICE_NGSMAP_H
#define NGSPICE_NGSMAP_H

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/smpdefs.h"
#include "ngspice/hash.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    uintptr_t ax;         /* KLU Ax base address, 0 when not in KLU mode */
    size_t nax;           /* entries of Ax: ids [0, nax) */
    NGHASHPTR extra;      /* pointer -> (index + 1) for pointers outside Ax */
    size_t nextra;        /* ids [nax, nax + nextra) */
    size_t cap;           /* allocated length of owner and slot */
    int *owner;           /* per id: 0 untouched, t+1 one thread range, -1 shared */
    int *slot;            /* per id: 0 none, s+1 shared slot s */
} ngsmap;

static inline void
ngsmap_init(ngsmap *m, CKTcircuit *ckt, int hint)
{
    memset(m, 0, sizeof *m);
#ifdef KLU
    if (ckt && ckt->CKTmatrix && ckt->CKTmatrix->CKTkluMODE == CKTkluON &&
        ckt->CKTmatrix->SMPkluMatrix && ckt->CKTmatrix->SMPkluMatrix->KLUmatrixAx) {
        m->ax = (uintptr_t) ckt->CKTmatrix->SMPkluMatrix->KLUmatrixAx;
        m->nax = ckt->CKTmatrix->SMPkluMatrix->KLUmatrixNZ;
    }
#else
    NG_IGNORE(ckt);
#endif
    m->cap = m->nax + 64;
    m->owner = (int *) calloc(m->cap, sizeof(int));
    m->slot = (int *) calloc(m->cap, sizeof(int));
    m->extra = nghash_init_pointer(m->nax ? 64 : (hint > 64 ? hint : 64));
}

static inline size_t
ngsmap_id(ngsmap *m, double *p)
{
    uintptr_t d = (uintptr_t) p - m->ax;      /* wraps to huge when p < ax */
    void *v;
    size_t id;

    if (m->ax && d < m->nax * sizeof(double) && d % sizeof(double) == 0)
        return d / sizeof(double);
    v = nghash_find(m->extra, p);
    if (v)
        return m->nax + (size_t)((intptr_t) v - 1);
    id = m->nax + m->nextra;
    m->nextra++;
    nghash_insert(m->extra, p, (void *)(intptr_t) m->nextra);
    if (id >= m->cap) {
        size_t nc = 2 * m->cap;
        m->owner = (int *) realloc(m->owner, nc * sizeof(int));
        m->slot = (int *) realloc(m->slot, nc * sizeof(int));
        memset(m->owner + m->cap, 0, (nc - m->cap) * sizeof(int));
        memset(m->slot + m->cap, 0, (nc - m->cap) * sizeof(int));
        m->cap = nc;
    }
    return id;
}

/* thread t touches the entry: returns 1 when it has just become shared
   (that happens exactly once per entry, so the caller can count them) */
static inline int
ngsmap_touch(ngsmap *m, size_t id, int t)
{
    int o = m->owner[id];
    if (o == 0) {
        m->owner[id] = t + 1;
    } else if (o != t + 1 && o != -1) {
        m->owner[id] = -1;
        return 1;
    }
    return 0;
}

static inline void
ngsmap_free(ngsmap *m)
{
    free(m->owner);
    free(m->slot);
    nghash_free(m->extra, NULL, NULL);
    memset(m, 0, sizeof *m);
}

#endif
