/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: Apr 2000 - Paolo Nenzi
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "resdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/ngpool.h"
#include "ngspice/ngsmap.h"
#include <string.h>

/* fork-lite: resistor stamping grouped by matrix entry.

   A resistor stamps the same four conductances at every load, but the
   instance loop is a pointer walk that does four scattered read-modify-write
   adds per resistor. On a netlist extracted with RC parasitics (217 k
   resistors) it was the largest part of the load: 8.3 ms per iteration,
   serial.

   The conductances only change through REStemp, a parameter change or a new
   matrix binding, all of which drop the table. The table lists, for every
   matrix entry a resistor touches, the signed conductances it receives, in
   the order the instance loop adds them; entries are sorted by address and
   split into thread ranges of equal work. Each entry is then accumulated by
   exactly the same sequence of additions as before (a - g == a + (-g)), so the
   matrix is bitwise identical; only the order across distinct entries
   changes, which does not matter. REScurrent, read only by the noise analysis
   after its operating point, is updated in DC modes only. */

static struct {
    int valid;
    CKTcircuit *ckt;
    GENmodel *model;
    int ninst, nent;
    RESinstance **inst;
    double **ent;          /* nent: matrix entries, ascending */
    int *off;              /* nent + 1 */
    double *val;           /* signed conductances, per entry in instance order */
    int T, *lo;            /* entry ranges for T threads */
} rst;

void RESLoadTablesInvalidate(void) { rst.valid = 0; }

static void
res_tables_free(void)
{
    free(rst.inst); free(rst.ent); free(rst.off); free(rst.val); free(rst.lo);
    memset(&rst, 0, sizeof rst);
}

static void
res_tables_build(RESmodel *model0, CKTcircuit *ckt)
{
    RESmodel *model;
    RESinstance *here;
    ngsmap m;
    int n = 0, i, k, e, nid;
    int *cid, *cnt, *pos;
    double **first;

    res_tables_free();
    for (model = model0; model; model = RESnextModel(model))
        for (here = RESinstances(model); here; here = RESnextInstance(here))
            n++;
    rst.valid = 1; rst.ckt = ckt; rst.model = (GENmodel *) model0; rst.ninst = n;
    if (n == 0)
        return;
    rst.inst = TMALLOC(RESinstance *, n);
    cid = TMALLOC(int, 4 * (size_t) n);
    ngsmap_init(&m, ckt, 4 * n);
    i = 0; nid = 0;
    for (model = model0; model; model = RESnextModel(model))
        for (here = RESinstances(model); here; here = RESnextInstance(here)) {
            double *p[4];
            p[0] = here->RESposPosPtr; p[1] = here->RESnegNegPtr;
            p[2] = here->RESposNegPtr; p[3] = here->RESnegPosPtr;
            rst.inst[i] = here;
            for (k = 0; k < 4; k++) {
                int id = p[k] ? (int) ngsmap_id(&m, p[k]) : -1;
                cid[4 * i + k] = id;
                if (id + 1 > nid) nid = id + 1;
            }
            i++;
        }
    cnt = TMALLOC(int, nid + 1);
    first = TMALLOC(double *, nid + 1);
    for (k = 0; k <= nid; k++) { cnt[k] = 0; first[k] = NULL; }
    for (i = 0; i < n; i++)
        for (k = 0; k < 4; k++)
            if (cid[4 * i + k] >= 0)
                cnt[cid[4 * i + k]]++;
    i = 0;
    for (model = model0; model; model = RESnextModel(model))
        for (here = RESinstances(model); here; here = RESnextInstance(here), i++) {
            double *p[4];
            p[0] = here->RESposPosPtr; p[1] = here->RESnegNegPtr;
            p[2] = here->RESposNegPtr; p[3] = here->RESnegPosPtr;
            for (k = 0; k < 4; k++)
                if (cid[4 * i + k] >= 0)
                    first[cid[4 * i + k]] = p[k];
        }

    /* ids below nax are Ax offsets: ascending id is ascending address */
    rst.nent = 0;
    for (k = 0; k < nid; k++)
        if (cnt[k]) rst.nent++;
    rst.ent = TMALLOC(double *, rst.nent);
    rst.off = TMALLOC(int, rst.nent + 1);
    rst.val = TMALLOC(double, 4 * (size_t) n);
    pos = TMALLOC(int, nid + 1);
    e = 0; rst.off[0] = 0;
    for (k = 0; k < nid; k++) {
        pos[k] = -1;
        if (!cnt[k]) continue;
        rst.ent[e] = first[k];
        pos[k] = rst.off[e];
        rst.off[e + 1] = rst.off[e] + cnt[k];
        e++;
    }
    for (i = 0; i < n; i++) {
        double g = rst.inst[i]->RESconduct;
        for (k = 0; k < 4; k++) {
            int id = cid[4 * i + k];
            if (id < 0) continue;
            rst.val[pos[id]++] = k < 2 ? g : -g;
        }
    }
    ngsmap_free(&m);
    free(cid); free(cnt); free(first); free(pos);
}

static void
res_ranges(int T)
{
    int t, e = 0, total = rst.off[rst.nent];
    free(rst.lo);
    rst.T = T;
    rst.lo = TMALLOC(int, T + 1);
    rst.lo[0] = 0;
    for (t = 1; t < T; t++) {
        long target = (long) total * t / T;
        while (e < rst.nent && rst.off[e] < target)
            e++;
        rst.lo[t] = e;
    }
    rst.lo[T] = rst.nent;
}

static int
RESstampItem(int t, void *arg)
{
    int e, k;
    NG_IGNORE(arg);
    for (e = rst.lo[t]; e < rst.lo[t + 1]; e++) {
        double *p = rst.ent[e];
        double s = *p;
        for (k = rst.off[e]; k < rst.off[e + 1]; k++)
            s += rst.val[k];
        *p = s;
    }
    return 0;
}

/* actually load the current resistance value into the sparse matrix
 * previously provided */
int
RESload(GENmodel *inModel, CKTcircuit *ckt)
{
    RESmodel *model = (RESmodel *)inModel;

#ifdef KLU
    if (ckt->CKTmatrix && ckt->CKTmatrix->CKTkluMODE) {
        if (!rst.valid || rst.ckt != ckt || rst.model != inModel)
            res_tables_build(model, ckt);
        if (rst.ninst >= ckt->CKTompMinInst) {
            int T = ngpool_threads(), i;
            if (T < 1 || T > 64)
                T = 1;
            if (ckt->CKTmode & MODEDC)
                for (i = 0; i < rst.ninst; i++) {
                    RESinstance *here = rst.inst[i];
                    here->REScurrent = (*(ckt->CKTrhsOld+here->RESposNode) -
                                        *(ckt->CKTrhsOld+here->RESnegNode)) * here->RESconduct;
                }
            if (rst.T != T || !rst.lo)
                res_ranges(T);
            if (T > 1)
                ngpool_run_chunk(T, RESstampItem, NULL, 1);
            else
                RESstampItem(0, NULL);
            return(OK);
        }
    }
#endif

    /*  loop through all the resistor models */
    for( ; model != NULL; model = RESnextModel(model)) {
        RESinstance *here;

        /* loop through all the instances of the model */
        for (here = RESinstances(model); here != NULL ;
                here = RESnextInstance(here)) {

            here->REScurrent = (*(ckt->CKTrhsOld+here->RESposNode) -
                                *(ckt->CKTrhsOld+here->RESnegNode)) * here->RESconduct;

            *(here->RESposPosPtr) += here->RESconduct;
            *(here->RESnegNegPtr) += here->RESconduct;
            *(here->RESposNegPtr) -= here->RESconduct;
            *(here->RESnegPosPtr) -= here->RESconduct;
        }
    }
    return(OK);
}


/* actually load the current resistance value into the sparse matrix
 * previously provided */
int
RESacload(GENmodel *inModel, CKTcircuit *ckt)
{
    RESmodel *model = (RESmodel *)inModel;
    double g;

    NG_IGNORE(ckt);

    /*  loop through all the resistor models */
    for( ; model != NULL; model = RESnextModel(model)) {
        RESinstance *here;

        /* loop through all the instances of the model */
        for (here = RESinstances(model); here != NULL ;
             here = RESnextInstance(here)) {

            if (here->RESacresGiven)
                g = here->RESacConduct;
            else
                g = here->RESconduct;

            *(here->RESposPosPtr) += g;
            *(here->RESnegNegPtr) += g;
            *(here->RESposNegPtr) -= g;
            *(here->RESnegPosPtr) -= g;
        }
    }
    return(OK);
}
