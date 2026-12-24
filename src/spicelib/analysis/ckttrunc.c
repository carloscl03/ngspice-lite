/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/

    /* CKTtrunc(ckt)
     * this is a driver program to iterate through all the various
     * truncation error functions provided for the circuit elements in the
     * given circuit 
     */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/smpdefs.h"
#include "ngspice/devdefs.h"
#include "ngspice/sperror.h"
#include "vsrc/vsrcdefs.h"

/* Step limit for regenerating modes (.options regenlimit).
 *
 * A growing mode (a latch resolving from its metastable point) with
 * h*lambda beyond the stability boundary of the integration formula has a
 * negative amplification per step: the computed solution alternates and
 * grows, and the latch may resolve to the wrong side. The local truncation
 * error does not see it, the error is tiny while it happens.
 *
 * Trigger: a voltage node whose last increments alternate and grow twice
 * in a row, rho = dn/dp <= -M and dp/dpp <= -M, every increment above
 * lteabstol (dn uses the solution of the step under test). The growth
 * rho = z gives x = h*lambda:
 *   trapezoidal:  z = (1 + x/2) / (1 - x/2)         x = 2 (z - 1) / (z + 1)
 *   gear 2:       (3/2 - x) z^2 - 2 z + 1/2 = 0     x = 3/2 - (2 z - 1/2) / z^2
 *   order 1:      z = 1 / (1 - x)                   x = 1 - 1/z
 * Verification: the step [t0, t1] is rejected and redone with
 * nsub = max(2, ceil(x)) substeps (h*lambda <= 1 each). At t1 the trigger
 * node of the fine solution is compared with the rejected one:
 *   r = |fine - trial| / |trial - x(t0)|
 * r > 1/2: the step was wrong, hold the step at 1/lambda for 10 time
 * constants. Otherwise it was a real turning point of the waveform, and
 * the step control continues unchanged. */
#define REGEN_HOLD 10.0
#define REGEN_R 0.5

struct CKTregen {
    int verify;        /* 1 while the substeps of a rejected step run */
    int idx;           /* trigger node */
    double t1;         /* end of the step under verification */
    double h;          /* its length */
    double x;          /* h * lambda of the trigger */
    double hsub;       /* substep */
    double base;       /* x(t0) of the trigger node */
    double trial;      /* rejected x(t1) of the trigger node */
    double lambda;     /* growth rate while the step is held */
    double until;      /* end of the hold */
};

void
CKTregenReset(CKTcircuit *ckt)
{
    if (ckt->CKTregen)
        memset(ckt->CKTregen, 0, sizeof(struct CKTregen));
}

void
CKTregenFree(CKTcircuit *ckt)
{
    FREE(ckt->CKTregen);
}

/* Trapezoidal ringing (.options trapring, on by default).
 *
 * The trapezoidal rule does not damp modes with h*lambda >> 1: after a fast
 * event a capacitive current (an inductor or controlled source branch, or a
 * node driven through a small capacitance) keeps alternating around its
 * true value at every step, for as long as the step stays large. The charges
 * are consistent, so the truncation error estimate does not see it, but the
 * currents, and every quantity integrated from them, are wrong.
 *
 * Detector, run on every accepted trapezoidal point: an unknown whose last
 * increments alternate in sign RING_N times in a row, with amplitudes within
 * a factor RING_R of each other and above RING_K tolerances. The tolerance
 * is taken against the scale of the unknown over the analysis (the largest
 * |i| of that branch, the largest |v| of all nodes), not its instantaneous
 * value: ringing of a few nA on a branch carrying mA is harmless and is not
 * treated, ringing comparable to the signal is. On a hit the next step is
 * taken with backward Euler (order 1), which removes the alternating
 * component; the usual order test raises the order again afterwards. */
#define RING_K 10.0
#define RING_R 2.0
#define RING_N 2

struct CKTring {
    int size;              /* number of unknowns, -1: history not started */
    double *x;             /* last accepted solution */
    double *d;             /* last increment */
    double *m;             /* largest |x| so far (branch currents) */
    unsigned char *n;      /* consecutive alternations */
    unsigned char *v;      /* 1: voltage node, 2: voltage source branch (not checked) */
    double vmax;           /* largest |v| over the voltage nodes */
};

void
CKTringReset(CKTcircuit *ckt)
{
    if (ckt->CKTring)
        ckt->CKTring->size = -1;
}

void
CKTringFree(CKTcircuit *ckt)
{
    struct CKTring *r = ckt->CKTring;
    if (!r)
        return;
    FREE(r->x);
    FREE(r->d);
    FREE(r->m);
    FREE(r->n);
    FREE(r->v);
    FREE(ckt->CKTring);
}

/* called with the accepted solution in CKTrhs; returns 1 on ringing */
int
CKTringCheck(CKTcircuit *ckt)
{
    struct CKTring *r = ckt->CKTring;
    int size = SMPmatSize(ckt->CKTmatrix), i, hit = 0;
    const double *x = ckt->CKTrhs;

    if (!r)
        r = ckt->CKTring = TMALLOC(struct CKTring, 1);
    if (r->size != size) {
        CKTnode *node = ckt->CKTnodes;
        FREE(r->x);
        FREE(r->d);
        FREE(r->m);
        FREE(r->n);
        FREE(r->v);
        r->x = TMALLOC(double, size + 1);
        r->d = TMALLOC(double, size + 1);
        r->m = TMALLOC(double, size + 1);
        r->n = TMALLOC(unsigned char, size + 1);
        r->v = TMALLOC(unsigned char, size + 1);
        r->vmax = 0;
        for (i = 1; i <= size; i++) {
            node = node->next;
            r->v[i] = node->type == SP_VOLTAGE;
            r->x[i] = x[i];
            r->m[i] = fabs(x[i]);
            if (r->v[i] && fabs(x[i]) > r->vmax)
                r->vmax = fabs(x[i]);
        }
        /* the branch current of a voltage source is not a state of the
           circuit but what the source delivers to it: when a source with a
           ramp drives a capacitance (a clock on a gate) it alternates at
           the ramp corners although nothing else rings, and a backward
           Euler step there only damps the edge it drives (the charge a
           switch injects).  Ringing inside the circuit shows on its own
           unknowns. */
        {
            int vcode = CKTtypelook("Vsource");
            if (vcode >= 0) {
                VSRCmodel *model;
                VSRCinstance *here;
                for (model = (VSRCmodel *) ckt->CKThead[vcode]; model; model = VSRCnextModel(model))
                    for (here = VSRCinstances(model); here; here = VSRCnextInstance(here))
                        if (here->VSRCbranch > 0 && here->VSRCbranch <= size)
                            r->v[here->VSRCbranch] = 2;
            }
        }
        r->size = size;
        return 0;
    }
    for (i = 1; i <= size; i++) {
        double d0 = x[i] - r->x[i], d1 = r->d[i], a0 = fabs(d0), a1 = fabs(d1), tol;
        if (r->v[i] == 2)
            continue;
        if (fabs(x[i]) > r->m[i])
            r->m[i] = fabs(x[i]);
        if (r->v[i] == 1) {
            if (fabs(x[i]) > r->vmax)
                r->vmax = fabs(x[i]);
            tol = ckt->CKTreltol * r->vmax + ckt->CKTvoltTol;
        } else
            tol = ckt->CKTreltol * r->m[i] + ckt->CKTabstol;
        if (d0 * d1 < 0 && a0 > RING_K * tol && a1 > RING_K * tol &&
            a0 < RING_R * a1 && a1 < RING_R * a0) {
            if (++r->n[i] >= RING_N)
                hit = 1;
        } else
            r->n[i] = 0;
        r->d[i] = d0;
        r->x[i] = x[i];
    }
    if (hit)
        memset(r->n, 0, (size_t) (size + 1));
    return hit;
}

/* hlte: step proposed by the truncation error, returns the step limit */
static double
regen_limit(CKTcircuit *ckt, double hlte, int size)
{
    struct CKTregen *rg;
    double h0 = ckt->CKTdeltaOld[0];
    double t = ckt->CKTtime;
    double floor = ckt->CKTlteAbstol;
    double M, hcap = HUGE;
    const char *volt;
    int i;

    if (ckt->CKTtruncOrderTest || !ckt->CKTsols[0] || !ckt->CKTsols[1] || !ckt->CKTsols[2])
        return hlte;
    if (!ckt->CKTregen)
        ckt->CKTregen = TMALLOC(struct CKTregen, 1);
    rg = ckt->CKTregen;

    if (rg->verify) {
        double step = MIN(hlte, rg->hsub);
        if (step > 0.9 * h0 && t >= rg->t1 - 1e-6 * rg->h) {
            /* last substep, accepted: compare at t1 */
            int j = rg->idx;
            double f = (rg->t1 - (t - h0)) / h0;
            double fine = ckt->CKTsols[0][j] + f * (ckt->CKTrhs[j] - ckt->CKTsols[0][j]);
            double inc = fabs(rg->trial - rg->base);
            rg->verify = 0;
            if (inc > 0 && fabs(fine - rg->trial) > REGEN_R * inc) {
                rg->lambda = rg->x / rg->h;
                rg->until = rg->t1 + REGEN_HOLD / rg->lambda;
                /* this step is accepted, limit the next ones */
                return MIN(hlte, MAX(1 / rg->lambda, 0.91 * h0));
            }
            rg->lambda = 0;
            return hlte;
        }
        return step;
    }

    if (rg->lambda > 0 && t > rg->until)
        rg->lambda = 0;
    if (rg->lambda > 0)
        hcap = 1 / rg->lambda;
    /* a step already at the limit is not tested: its rho mixes step sizes */
    if (rg->lambda == 0 || h0 > 1.2 * hcap) {
        double bx = 0;
        int bi = 0;
        M = ckt->CKTregenM > 0 ? ckt->CKTregenM :
            (ckt->CKTintegrateMethod == GEAR ? 2 : 3);
        volt = NIvoltNodes(ckt);
        for (i = 1; i <= size; i++) {
            double dn, dp, dpp, rho, x;
            if (!volt[i])
                continue;
            dn = ckt->CKTrhs[i] - ckt->CKTsols[0][i];
            dp = ckt->CKTsols[0][i] - ckt->CKTsols[1][i];
            if (fabs(dn) <= floor || fabs(dp) <= floor)
                continue;
            rho = dn / dp;
            if (rho > -M)
                continue;
            dpp = ckt->CKTsols[1][i] - ckt->CKTsols[2][i];
            if (fabs(dpp) <= floor || dp / dpp > -M)
                continue;
            if (ckt->CKTorder == 1)
                x = 1 - 1 / rho;
            else if (ckt->CKTintegrateMethod == GEAR)
                x = 1.5 - (2 * rho - 0.5) / (rho * rho);
            else
                x = 2 * (rho - 1) / (rho + 1);
            if (x > bx) {
                bx = x;
                bi = i;
            }
        }
        if (bi) {
            int nsub = (int) ceil(bx);
            if (nsub < 2)
                nsub = 2;
            rg->verify = 1;
            rg->idx = bi;
            rg->t1 = t;
            rg->h = h0;
            rg->x = bx;
            rg->hsub = h0 / nsub * (1 + 1e-9);
            rg->base = ckt->CKTsols[0][bi];
            rg->trial = ckt->CKTrhs[bi];
            hcap = rg->hsub;
        }
    }
    return MIN(hlte, hcap);
}

//#define STEPDEBUG
int
CKTtrunc(CKTcircuit *ckt, double *timeStep)
{
    if (ckt->CKTnewtrunc == 0) {
        int i;
        double timetemp;
#ifdef STEPDEBUG
        double debugtemp;
#endif /* STEPDEBUG */
        double startTime;
        int error = OK;

        startTime = SPfrontEnd->IFseconds();

        timetemp = HUGE;
        for (i = 0; i < DEVmaxnum; i++) {
            if (DEVices[i] && DEVices[i]->DEVtrunc && ckt->CKThead[i]) {
#ifdef STEPDEBUG
                debugtemp = timetemp;
#endif /* STEPDEBUG */
                error = DEVices[i]->DEVtrunc(ckt->CKThead[i], ckt, &timetemp);
                if (error) {
                    ckt->CKTstat->STATtranTruncTime += SPfrontEnd->IFseconds()
                        - startTime;
                    return(error);
                }
#ifdef STEPDEBUG
                if (debugtemp != timetemp) {
                    printf("timestep cut by device type %s from %g to %g\n",
                        DEVices[i]->DEVpublic.name, debugtemp, timetemp);
                }
#endif /* STEPDEBUG */
            }
        }
        *timeStep = MIN(2 * *timeStep, timetemp);

        ckt->CKTstat->STATtranTruncTime += SPfrontEnd->IFseconds() - startTime;
        return(OK);
    }
    else {
        /* Voltage based truncation error (newtrunc).
         *
         * CKTpred holds the predictor, the polynomial through the last
         * k+1 accepted solutions extrapolated to the new time point (k is
         * the integration order, see NIcomCof and NIpred), so the
         * predictor error is x(k+1)/(k+1)! * prod_{m=1..k+1} (t - t_m).
         * The corrector error has the same derivative, so the local
         * truncation error is a fixed fraction of the corrector-predictor
         * difference (Milne's estimate):
         *
         *   gear order k:      lte = |cor - pred| / (1 + a0 * D)
         *                      a0 = sum_{m=1..k} 1/(t - t_m),  D = t - t_{k+1}
         *   trapezoidal (k=2): lte = |cor - pred| * h0^2 / (h0^2 + 2 H1 H2)
         *                      H1 = h0 + h1,  H2 = h0 + h1 + h2
         *   order 1:           backward Euler, the gear k=1 expression
         *
         * where h0 is the step just taken and h1, h2 the steps before it.
         * The error scales with h^(k+1), so the step that brings it to
         * trtol * tol is h0 * (trtol * tol / lte)^(1/(k+1)).
         * The trapezoidal expression assumes xmu = 0.5. */
        int i, k;
        const char *volt;
        const double *cor, *pred;
        double timetemp;
        double tmp;
        double worst;
        double vmax;
        double diff;
        double tol;
        double frac;
        double startTime;
        int size;

        startTime = SPfrontEnd->IFseconds();

        timetemp = HUGE;
        size = SMPmatSize(ckt->CKTmatrix);
        k = ckt->CKTorder;

        if (k < 1 || k > 6)
            return(E_ORDER);
        if (ckt->CKTintegrateMethod != TRAPEZOIDAL && ckt->CKTintegrateMethod != GEAR)
            return(E_METHOD);
        if (ckt->CKTintegrateMethod == TRAPEZOIDAL && k > 2)
            return(E_ORDER);

        if (ckt->CKTintegrateMethod == TRAPEZOIDAL && k == 2) {
            double h0 = ckt->CKTdeltaOld[0];
            double H1 = h0 + ckt->CKTdeltaOld[1];
            double H2 = H1 + ckt->CKTdeltaOld[2];
            frac = h0 * h0 / (h0 * h0 + 2 * H1 * H2);
        } else {
            double a0 = 0, span = 0;
            for (i = 0; i < k; i++) {
                span += ckt->CKTdeltaOld[i];
                a0 += 1 / span;
            }
            span += ckt->CKTdeltaOld[k];
            frac = 1 / (1 + a0 * span);
        }
#ifdef STEPDEBUG
        printf("\nNEWTRUNC at time %g, delta %g, method %d, order %d, lte/diff %g\n",
               ckt->CKTtime, ckt->CKTdeltaOld[0], ckt->CKTintegrateMethod, k, frac);
#endif
        /* ltevglobal: the relative part of the tolerance uses the largest
           node voltage of the analysis instead of the node's own value, so
           nodes resting near 0 V (bodies, internal nodes) do not get a
           tolerance of a few microvolts. */
        volt = NIvoltNodes(ckt);
        cor = ckt->CKTrhs;
        pred = ckt->CKTpred;
        vmax = 0;
        if (ckt->CKTlteVglobal) {
            vmax = ckt->CKTlteVmax;
            for (i = 1; i <= size; i++)
                if (volt[i] && fabs(cor[i]) > vmax)
                    vmax = fabs(cor[i]);
            ckt->CKTlteVmax = vmax;
        }
        /* the node with the smallest trtol * tol / lte sets the step; the
           root is taken once, for that node */
        worst = HUGE;
        for (i = 1; i <= size; i++) {
            if (!volt[i])
                continue;
            diff = cor[i] - pred[i];
            if (diff == 0)
                continue;
            tol = MAX(fabs(cor[i]), fabs(pred[i]));
            tol = MAX(tol, vmax);
            tol = tol * ckt->CKTlteReltol + ckt->CKTlteAbstol;
            tmp = ckt->CKTlteTrtol * tol / (frac * fabs(diff));
            worst = MIN(worst, tmp);
#ifdef STEPDEBUG
            printf("%s: cor=%g, pred=%g, tol=%g, tol/lte=%g\n", CKTnodName(ckt, i),
                   cor[i], pred[i], tol, tmp);
#endif
        }
        if (worst < HUGE) {
            switch (k) {
            case 1:  tmp = sqrt(worst); break;
            case 2:  tmp = cbrt(worst); break;
            default: tmp = pow(worst, 1.0 / (k + 1)); break;
            }
            timetemp = MIN(timetemp, tmp * ckt->CKTdeltaOld[0]);
        }
        if (ckt->CKTregenLimit)
            timetemp = regen_limit(ckt, timetemp, size);
        *timeStep = MIN(2 * *timeStep, timetemp);
        ckt->CKTstat->STATtranTruncTime += SPfrontEnd->IFseconds() - startTime;
        return(OK);
    }
}
