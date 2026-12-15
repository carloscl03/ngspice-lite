/**** BSIM4.5.0 Released by Xuemei (Jane) Xi 07/29/2005 ****/

/**********
 * Copyright 2004 Regents of the University of California. All rights reserved.
 * File: b4trunc.c of BSIM4.5.0.
 * Author: 2000 Weidong Liu
 * Authors: 2001- Xuemei Xi, Mohan Dunga, Ali Niknejad, Chenming Hu.
 * Project Director: Prof. Chenming Hu.
 **********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "bsim4v5def.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


#include "ngspice/ngpool.h"

/* fork-lite: truncation-error pass over a compact list.

   The pass used to read the charge-state indices and the trnqs/rbody/rgate
   flags of every instance (one cache miss in a 4.5 kB struct per
   instance) and redo, for every charge, the divided-difference
   denominators, which depend only on the time steps. The charge-state
   indices are now collected once after setup, in the order of the serial
   loop, and the denominators are computed once per call with the same
   operations as CKTterr, so each charge gets exactly the CKTterr value.
   On the pool each thread takes a range of charges and keeps its own
   minimum; the minimum is order independent, so the result is exactly the
   serial one. */

static struct {
    BSIM4v5instance **key ;   /* instance array the list was built for */
    int ninst, nq ;
    int *q ;                  /* charge state indices */
} tq ;

void BSIM4v5TruncInvalidate(void) ;
void
BSIM4v5TruncInvalidate(void)
{
    tq.key = NULL ;
    tq.ninst = 0 ;
}

#ifdef USE_OMP
static int
BSIM4v5TruncList(BSIM4v5model *model)
{
    BSIM4v5instance **inst = model->BSIM4v5InstanceArray ;
    int n = model->BSIM4v5InstCount, i, nq = 0, *q ;

    if (tq.q && tq.key == inst && tq.ninst == n)
        return 1 ;
    if (!inst || n <= 0)
        return 0 ;
    for (i = 0 ; i < n ; i++)
    {
        BSIM4v5instance *here = inst[i] ;
        nq += 3 ;
        if (here->BSIM4v5trnqsMod) nq++ ;
        if (here->BSIM4v5rbodyMod) nq += 2 ;
        if (here->BSIM4v5rgateMod == 3) nq++ ;
    }
    q = (int *) realloc (tq.q, (size_t) nq * sizeof (int)) ;
    if (!q)
        return 0 ;
    tq.q = q ;
    nq = 0 ;
    for (i = 0 ; i < n ; i++)
    {
        BSIM4v5instance *here = inst[i] ;
        q[nq++] = here->BSIM4v5qb ;
        q[nq++] = here->BSIM4v5qg ;
        q[nq++] = here->BSIM4v5qd ;
        if (here->BSIM4v5trnqsMod)
            q[nq++] = here->BSIM4v5qcdump ;
        if (here->BSIM4v5rbodyMod)
        {   q[nq++] = here->BSIM4v5qbs ;
            q[nq++] = here->BSIM4v5qbd ;
        }
        if (here->BSIM4v5rgateMod == 3)
            q[nq++] = here->BSIM4v5qgmid ;
    }
    tq.nq = nq ;
    tq.key = inst ;
    tq.ninst = n ;
    return 1 ;
}

/* the per-call constants of CKTterr */
struct BSIM4v5TerrPre {
    double *st[8] ;
    double dt[8][8] ;         /* denominators of each divided-difference stage */
    double factor ;
    int order ;
} ;

static int
BSIM4v5TerrPrep(struct BSIM4v5TerrPre *p, CKTcircuit *ckt)
{
    static const double gearCoeff[] = {
        .5,
        .2222222222,
        .1363636364,
        .096,
        .07299270073,
        .05830903790
    } ;
    static const double trapCoeff[] = {
        .5,
        .08333333333
    } ;
    double deltmp[8] ;
    int i, j, stage = 0, order = ckt->CKTorder ;

    if (order < 1 || order > 6)
        return 0 ;
    p->order = order ;
    for (i = 0 ; i <= order + 1 ; i++)
        p->st[i] = ckt->CKTstates[i] ;
    for (i = 0 ; i <= order ; i++)
        deltmp[i] = ckt->CKTdeltaOld[i] ;
    j = order ;
    for (;;)
    {
        for (i = 0 ; i <= j ; i++)
            p->dt[stage][i] = deltmp[i] ;
        stage++ ;
        if (--j < 0) break ;
        for (i = 0 ; i <= j ; i++)
            deltmp[i] = deltmp[i+1] + ckt->CKTdeltaOld[i] ;
    }
    p->factor = 0 ;
    switch (ckt->CKTintegrateMethod)
    {
        case GEAR:
            p->factor = gearCoeff[order - 1] ;
            break ;
        case TRAPEZOIDAL:
            if (order > 2)
                return 0 ;
            p->factor = trapCoeff[order - 1] ;
            break ;
    }
    return 1 ;
}

/* CKTterr for one charge, with the per-call constants hoisted */
static inline double
BSIM4v5TerrOne(int qcap, const struct BSIM4v5TerrPre *p, const CKTcircuit *ckt)
{
    double volttol, chargetol, tol, del, diff[8] ;
    const double *s0 = p->st[0], *s1 = p->st[1] ;
    int i, j, stage = 0, ccap = qcap + 1 ;

    volttol = ckt->CKTabstol + ckt->CKTreltol *
            MAX( fabs(s0[ccap]), fabs(s1[ccap])) ;
    chargetol = MAX(fabs(s0[qcap]),fabs(s1[qcap])) ;
    chargetol = ckt->CKTreltol * MAX(chargetol,ckt->CKTchgtol)/ckt->CKTdelta ;
    tol = MAX(volttol,chargetol) ;
    for (i = p->order + 1 ; i >= 0 ; i--)
        diff[i] = p->st[i][qcap] ;
    j = p->order ;
    for (;;)
    {
        for (i = 0 ; i <= j ; i++)
            diff[i] = (diff[i] - diff[i+1]) / p->dt[stage][i] ;
        stage++ ;
        if (--j < 0) break ;
    }
    del = ckt->CKTtrtol * tol/MAX(ckt->CKTabstol,p->factor * fabs(diff[0])) ;
    if (p->order == 2) {
        del = sqrt(del) ;
    } else if (p->order == 3) {
        del = cbrt(del) ;
    } else if (p->order > 3) {
        del = exp(log(del)/p->order) ;
    }
    return del ;
}

struct BSIM4v5TruncJob { const struct BSIM4v5TerrPre *p ; CKTcircuit *ckt ; int T ; double ts[64] ; } ;

static int
BSIM4v5TruncItem(int t, void *arg)
{
    struct BSIM4v5TruncJob *j = (struct BSIM4v5TruncJob *) arg ;
    int lo = (int)((long) tq.nq * t / j->T), hi = (int)((long) tq.nq * (t + 1) / j->T), i ;
    double ts = j->ts[t] ;
    for (i = lo ; i < hi ; i++)
    {
        double del = BSIM4v5TerrOne (tq.q[i], j->p, j->ckt) ;
        ts = MIN(ts, del) ;
    }
    j->ts[t] = ts ;
    return 0 ;
}

#endif /* USE_OMP */

int
BSIM4v5trunc(
GENmodel *inModel,
CKTcircuit *ckt,
double *timeStep)
{
BSIM4v5model *model = (BSIM4v5model*)inModel;
BSIM4v5instance *here;
#if defined(USE_OMP) && !defined(STEPDEBUG)
    {
        struct BSIM4v5TerrPre pre ;
        if (BSIM4v5TruncList (model) && BSIM4v5TerrPrep (&pre, ckt))
        {
            struct BSIM4v5TruncJob j ;
            int t, T = 1 ;
            T = ngpool_threads () ;
            if (T < 1 || T > 64 || model->BSIM4v5InstCount < ckt->CKTompMinInst)
                T = 1 ;
            j.p = &pre ; j.ckt = ckt ; j.T = T ;
            for (t = 0 ; t < T ; t++) j.ts[t] = *timeStep ;
            if (T > 1)
                ngpool_run_chunk (T, BSIM4v5TruncItem, &j, 1) ;
            else
                BSIM4v5TruncItem (0, &j) ;
            for (t = 0 ; t < T ; t++)
                if (j.ts[t] < *timeStep) *timeStep = j.ts[t] ;
            return(OK) ;
        }
    }
#endif

#ifdef STEPDEBUG
    double debugtemp;
#endif /* STEPDEBUG */

    for (; model != NULL; model = BSIM4v5nextModel(model))
    {    for (here = BSIM4v5instances(model); here != NULL;
	      here = BSIM4v5nextInstance(here))
	 {

#ifdef STEPDEBUG
            debugtemp = *timeStep;
#endif /* STEPDEBUG */
            CKTterr(here->BSIM4v5qb,ckt,timeStep);
            CKTterr(here->BSIM4v5qg,ckt,timeStep);
            CKTterr(here->BSIM4v5qd,ckt,timeStep);
            if (here->BSIM4v5trnqsMod)
                CKTterr(here->BSIM4v5qcdump,ckt,timeStep);
            if (here->BSIM4v5rbodyMod)
            {   CKTterr(here->BSIM4v5qbs,ckt,timeStep);
                CKTterr(here->BSIM4v5qbd,ckt,timeStep);
	    }
	    if (here->BSIM4v5rgateMod == 3)
		CKTterr(here->BSIM4v5qgmid,ckt,timeStep);
#ifdef STEPDEBUG
            if(debugtemp != *timeStep)
	    {  printf("device %s reduces step from %g to %g\n",
                       here->BSIM4v5name,debugtemp,*timeStep);
            }
#endif /* STEPDEBUG */
        }
    }
    return(OK);
}
