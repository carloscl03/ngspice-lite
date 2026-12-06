/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: September 2003 Paolo Nenzi
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "capdefs.h"
#include "ngspice/trandefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"
#include "ngspice/ngpool.h"
#include "ngspice/hash.h"
#include "ngspice/ngsmap.h"
#include <string.h>

/* fork-lite: the capacitor loop is a walk over every instance that reads two
   node voltages and the charge history and writes four matrix entries and two
   RHS entries. On post-layout netlists (156 k capacitors) the pass is bound
   by memory traffic: each instance struct costs several cache lines for five
   fields, and the stamping is scattered read-modify-writes.

   The load is split in two parallel passes:
   1. evaluation by instance ranges, from flat copies of the instance fields
      (cap_values) into flat arrays of m*geq and m*ceq, with the trapezoidal
      integration inlined (2.1 -> 0.7 ms per call on 4 threads);
   2. accumulation by matrix entry and by RHS node: every entry or node a
      capacitor touches has the list of the instances that add to it, in
      instance order, and the entries are sorted by address and split into
      thread ranges of equal work.
   Each entry and node receives the same sequence of additions as in the
   serial instance loop, so the result does not depend on the thread count.
   The lists depend only on the matrix binding (dropped by setup and the
   CSC bindings). */

static struct {
    int valid, ninst;
    CAPinstance **inst;
    double *geq, *ceq;     /* ninst: m*geq, m*ceq of the current load */
    int nent, nnode;
    double **ent;          /* nent matrix entries, ascending address */
    int *eoff, *esrc;      /* eoff[nent+1]; esrc: 2*instance + (1 to subtract) */
    int *node, *noff, *nsrc; /* RHS nodes ascending; nsrc: 2*instance + (1 to subtract) */
    int T, *elo, *nlo, *ilo; /* thread ranges: entries, nodes, instances */
    int vvalid;            /* compact copies of the instance fields the evaluation reads */
    double *cap, *mul, *ic;
    int *pn, *nn, *qs;
} cst;

void CAPStampTablesInvalidate(void) { cst.valid = 0; }
void CAPValuesInvalidate(void) { cst.vvalid = 0; }

static inline double *cap_ptr(CAPinstance *h, int k)
{
    switch (k) {
    case 0: return h->CAPposPosPtr;
    case 1: return h->CAPnegNegPtr;
    case 2: return h->CAPposNegPtr;
    default: return h->CAPnegPosPtr;
    }
}

static void
cap_tables_free(void)
{
    free(cst.geq); free(cst.ceq); free(cst.ent); free(cst.eoff); free(cst.esrc);
    free(cst.node); free(cst.noff); free(cst.nsrc); free(cst.elo); free(cst.nlo); free(cst.ilo);
    free(cst.cap); free(cst.mul); free(cst.ic); free(cst.pn); free(cst.nn); free(cst.qs);
    memset(&cst, 0, sizeof cst);
}

/* the evaluation reads five fields of every instance; read from the
   instances they cost several cache lines each (the pass is bound by
   memory traffic and barely scales with threads), so they are copied into
   flat arrays, refreshed after CAPtemp, CAPparam and CAPgetic */
static void
cap_values(void)
{
    int i, n = cst.ninst;
    if (!cst.cap) {
        cst.cap = TMALLOC(double, n); cst.mul = TMALLOC(double, n); cst.ic = TMALLOC(double, n);
        cst.pn = TMALLOC(int, n); cst.nn = TMALLOC(int, n); cst.qs = TMALLOC(int, n);
    }
    for (i = 0; i < n; i++) {
        CAPinstance *h = cst.inst[i];
        cst.cap[i] = h->CAPcapac; cst.mul[i] = h->CAPm; cst.ic[i] = h->CAPinitCond;
        cst.pn[i] = h->CAPposNode; cst.nn[i] = h->CAPnegNode; cst.qs[i] = h->CAPqcap;
    }
    cst.vvalid = 1;
}

/* group (key, source) pairs given in source order by key, keys ascending */
static int
cap_group(const int *key, int npairs, int nkeys, const int *src,
          int **keys_out, int **off_out, int **src_out)
{
    int *cnt = TMALLOC(int, nkeys + 1), *pos = TMALLOC(int, nkeys + 1);
    int k, p, n = 0;
    for (k = 0; k <= nkeys; k++) cnt[k] = 0;
    for (p = 0; p < npairs; p++)
        if (key[p] >= 0) cnt[key[p]]++;
    for (k = 0; k < nkeys; k++)
        if (cnt[k]) n++;
    *keys_out = TMALLOC(int, n ? n : 1);
    *off_out = TMALLOC(int, n + 1);
    *src_out = TMALLOC(int, npairs ? npairs : 1);
    (*off_out)[0] = 0;
    n = 0;
    for (k = 0; k < nkeys; k++) {
        pos[k] = -1;
        if (!cnt[k]) continue;
        (*keys_out)[n] = k;
        pos[k] = (*off_out)[n];
        (*off_out)[n + 1] = (*off_out)[n] + cnt[k];
        n++;
    }
    for (p = 0; p < npairs; p++)
        if (key[p] >= 0) (*src_out)[pos[key[p]]++] = src[p];
    free(cnt); free(pos);
    return n;
}

static void
cap_tables_build(CAPmodel *model, CKTcircuit *ckt)
{
    CAPinstance **inst = model->CAPinstArray;
    int n = model->CAPinstCount, i, k, nid = 0, rhs_n, *key, *src, *ids;
    double **first;
    ngsmap m;

    cap_tables_free();
    cst.valid = 1; cst.ninst = n; cst.inst = inst;
    if (n == 0)
        return;
    cst.geq = TMALLOC(double, n);
    cst.ceq = TMALLOC(double, n);

    /* matrix entries: dense ids (Ax offsets first, so ascending id is
       ascending address); pairs in instance order, posPos negNeg add,
       posNeg negPos subtract */
    key = TMALLOC(int, 4 * (size_t) n);
    src = TMALLOC(int, 4 * (size_t) n);
    ngsmap_init(&m, ckt, 4 * n);
    for (i = 0; i < n; i++)
        for (k = 0; k < 4; k++) {
            double *p = cap_ptr(inst[i], k);
            int id = p ? (int) ngsmap_id(&m, p) : -1;
            key[4 * i + k] = id;
            src[4 * i + k] = 2 * i + (k >= 2);
            if (id + 1 > nid) nid = id + 1;
        }
    first = TMALLOC(double *, nid + 1);
    for (i = 0; i < n; i++)
        for (k = 0; k < 4; k++)
            if (key[4 * i + k] >= 0)
                first[key[4 * i + k]] = cap_ptr(inst[i], k);
    cst.nent = cap_group(key, 4 * n, nid, src, &ids, &cst.eoff, &cst.esrc);
    cst.ent = TMALLOC(double *, cst.nent ? cst.nent : 1);
    for (k = 0; k < cst.nent; k++)
        cst.ent[k] = first[ids[k]];
    free(ids); free(first);
    ngsmap_free(&m);

    /* RHS: rhs[pos] -= ceq, rhs[neg] += ceq (ground row included, as in the
       instance loop) */
    rhs_n = SMPmatSize(ckt->CKTmatrix) + 1;
    for (i = 0; i < n; i++) {
        int np = inst[i]->CAPposNode, nn = inst[i]->CAPnegNode;
        key[2 * i] = (np >= 0 && np < rhs_n) ? np : -1;
        src[2 * i] = 2 * i + 1;
        key[2 * i + 1] = (nn >= 0 && nn < rhs_n) ? nn : -1;
        src[2 * i + 1] = 2 * i;
    }
    cst.nnode = cap_group(key, 2 * n, rhs_n, src, &cst.node, &cst.noff, &cst.nsrc);
    free(key); free(src);
}

/* split [0, n) with prefix work w (w[n] = total; NULL: unit work) into T ranges */
static void
cap_split(int *lo, int n, const int *w, int T)
{
    int t, e = 0;
    long total = w ? w[n] : n;
    lo[0] = 0;
    for (t = 1; t < T; t++) {
        long target = total * t / T;
        if (w) { while (e < n && w[e] < target) e++; }
        else e = (int) target;
        lo[t] = e;
    }
    lo[T] = n;
}

static void
cap_ranges(int T)
{
    free(cst.elo); free(cst.nlo); free(cst.ilo);
    cst.T = T;
    cst.elo = TMALLOC(int, T + 1);
    cst.nlo = TMALLOC(int, T + 1);
    cst.ilo = TMALLOC(int, T + 1);
    cap_split(cst.elo, cst.nent, cst.eoff, T);
    cap_split(cst.nlo, cst.nnode, cst.noff, T);
    cap_split(cst.ilo, cst.ninst, NULL, T);
}

/* evaluate one instance: charge state and integration -> m*geq, m*ceq */
static inline int
CAPevalOne(CAPinstance *here, CKTcircuit *ckt, int cond1, double *geqM, double *ceqM)
{
    double vcap, geq, ceq;
    int error;

    if(cond1) {
        vcap = here->CAPinitCond;
    } else {
        vcap = *(ckt->CKTrhsOld+here->CAPposNode) -
               *(ckt->CKTrhsOld+here->CAPnegNode) ;
    }
    if(ckt->CKTmode & (MODETRAN | MODEAC)) {
#ifndef PREDICTOR
        if(ckt->CKTmode & MODEINITPRED) {
            *(ckt->CKTstate0+here->CAPqcap) =
                *(ckt->CKTstate1+here->CAPqcap);
        } else { /* only const caps - no poly's */
#endif /* PREDICTOR */
            *(ckt->CKTstate0+here->CAPqcap) = here->CAPcapac * vcap;
            if((ckt->CKTmode & MODEINITTRAN)) {
                *(ckt->CKTstate1+here->CAPqcap) =
                    *(ckt->CKTstate0+here->CAPqcap);
            }
#ifndef PREDICTOR
        }
#endif /* PREDICTOR */
        error = NIintegrate(ckt,&geq,&ceq,here->CAPcapac,
                            here->CAPqcap);
        if(error) return(error);
        if(ckt->CKTmode & MODEINITTRAN) {
            *(ckt->CKTstate1+here->CAPccap) =
                *(ckt->CKTstate0+here->CAPccap);
        }
        *geqM = here->CAPm * geq;
        *ceqM = here->CAPm * ceq;
    } else {
        *(ckt->CKTstate0+here->CAPqcap) = here->CAPcapac * vcap;
        *geqM = 0.0;
        *ceqM = 0.0;
    }
    return(OK);
}

struct CAPjob { CKTcircuit *ckt; int cond1; int err[64]; };

/* CAPevalOne on the flat arrays, with NIintegrate inlined for the
   trapezoidal rule (orders 1 and 2): the same operations in the same order */
static void
CAPevalTrap(int i0, int i1, CKTcircuit *ckt, int cond1)
{
    const double *rhsOld = ckt->CKTrhsOld;
    double *s0 = ckt->CKTstate0, *s1 = ckt->CKTstate1;
    const double ag0 = ckt->CKTag[0], ag1 = ckt->CKTag[1];
    const long mode = ckt->CKTmode;
    const int order2 = ckt->CKTorder == 2;
    const int initpred = (mode & MODEINITPRED) != 0, inittran = (mode & MODEINITTRAN) != 0;
    int i;

    NG_IGNORE(initpred);
    for (i = i0; i < i1; i++) {
        int q = cst.qs[i];
        double vcap, geq, ceq;
        if (cond1)
            vcap = cst.ic[i];
        else
            vcap = rhsOld[cst.pn[i]] - rhsOld[cst.nn[i]];
#ifndef PREDICTOR
        if (initpred) {
            s0[q] = s1[q];
        } else {
#endif
            s0[q] = cst.cap[i] * vcap;
            if (inittran)
                s1[q] = s0[q];
#ifndef PREDICTOR
        }
#endif
        if (order2)
            s0[q + 1] = - s1[q + 1] * ag1 + ag0 * (s0[q] - s1[q]);
        else
            s0[q + 1] = ag0 * s0[q] + ag1 * s1[q];
        ceq = s0[q + 1] - ag0 * s0[q];
        geq = ag0 * cst.cap[i];
        if (inittran)
            s1[q + 1] = s0[q + 1];
        cst.geq[i] = cst.mul[i] * geq;
        cst.ceq[i] = cst.mul[i] * ceq;
    }
}

static int
CAPevalItem(int t, void *arg)
{
    struct CAPjob *j = (struct CAPjob *) arg;
    int i, e = 0;
    CKTcircuit *ckt = j->ckt;
    if ((ckt->CKTmode & (MODETRAN | MODEAC)) && ckt->CKTintegrateMethod == TRAPEZOIDAL &&
        (ckt->CKTorder == 1 || ckt->CKTorder == 2)) {
        CAPevalTrap(cst.ilo[t], cst.ilo[t + 1], ckt, j->cond1);
        j->err[t] = 0;
        return 0;
    }
    for (i = cst.ilo[t]; i < cst.ilo[t + 1]; i++) {
        e = CAPevalOne(cst.inst[i], j->ckt, j->cond1, &cst.geq[i], &cst.ceq[i]);
        if (e) break;
    }
    j->err[t] = e;
    return 0;
}

static int
CAPstampItem(int t, void *arg)
{
    struct CAPjob *j = (struct CAPjob *) arg;
    double *rhs = j->ckt->CKTrhs;
    const double *g = cst.geq, *c = cst.ceq;
    int e, k;
    for (e = cst.elo[t]; e < cst.elo[t + 1]; e++) {
        double *p = cst.ent[e];
        double s = *p;
        for (k = cst.eoff[e]; k < cst.eoff[e + 1]; k++) {
            int q = cst.esrc[k];
            if (q & 1) s -= g[q >> 1]; else s += g[q >> 1];
        }
        *p = s;
    }
    for (e = cst.nlo[t]; e < cst.nlo[t + 1]; e++) {
        double s = rhs[cst.node[e]];
        for (k = cst.noff[e]; k < cst.noff[e + 1]; k++) {
            int q = cst.nsrc[k];
            if (q & 1) s -= c[q >> 1]; else s += c[q >> 1];
        }
        rhs[cst.node[e]] = s;
    }
    return 0;
}

static inline void
CAPstampOne(CAPinstance *here, CKTcircuit *ckt, double geqM, double ceqM)
{
    *(here->CAPposPosPtr) += geqM;
    *(here->CAPnegNegPtr) += geqM;
    *(here->CAPposNegPtr) -= geqM;
    *(here->CAPnegPosPtr) -= geqM;
    *(ckt->CKTrhs+here->CAPposNode) -= ceqM;
    *(ckt->CKTrhs+here->CAPnegNode) += ceqM;
}

int
CAPload(GENmodel *inModel, CKTcircuit *ckt)
/* actually load the current capacitance value into the
 * sparse matrix previously provided
 */
{
    CAPmodel *model = (CAPmodel*)inModel;
    CAPinstance *here;
    int cond1;
    int error;

    /* check if capacitors are in the circuit or are open circuited */
    if(ckt->CKTmode & (MODETRAN|MODEAC|MODETRANOP) ) {
        /* evaluate device independent analysis conditions */
        cond1=
            ( ( (ckt->CKTmode & MODEDC) &&
                (ckt->CKTmode & MODEINITJCT) )
              || ( ( ckt->CKTmode & MODEUIC) &&
                   ( ckt->CKTmode & MODEINITTRAN) ) ) ;

        {
            int T = ngpool_threads();
            if (T > 1 && T <= 64 && model->CAPinstArray &&
                model->CAPinstCount >= ckt->CKTompMinInst) {
                struct CAPjob j;
                int t;
                if (!cst.valid || cst.ninst != model->CAPinstCount || cst.inst != model->CAPinstArray)
                    cap_tables_build(model, ckt);
                if (cst.T != T || !cst.elo)
                    cap_ranges(T);
                if (!cst.vvalid)
                    cap_values();
                j.ckt = ckt; j.cond1 = cond1;
                ngpool_run_chunk(T, CAPevalItem, &j, 1);
                for (t = 0; t < T; t++)
                    if (j.err[t]) return(j.err[t]);
                ngpool_run_chunk(T, CAPstampItem, &j, 1);
                return(OK);
            }
        }

        /*  loop through all the capacitor models */
        for( ; model != NULL; model = CAPnextModel(model)) {

            /* loop through all the instances of the model */
            for (here = CAPinstances(model); here != NULL ;
                    here=CAPnextInstance(here)) {
                double geqM, ceqM;
                error = CAPevalOne(here, ckt, cond1, &geqM, &ceqM);
                if(error) return(error);
                CAPstampOne(here, ckt, geqM, ceqM);
            }
        }
    }
    return(OK);
}
