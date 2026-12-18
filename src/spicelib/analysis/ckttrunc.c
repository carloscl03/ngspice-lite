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

#ifdef PREDICTOR
/* hlte: step proposed by the truncation error, returns the step limit */
static double
regen_limit(CKTcircuit *ckt, double hlte, int size)
{
    struct CKTregen *rg;
    double h0 = ckt->CKTdeltaOld[0];
    double t = ckt->CKTtime;
    double floor = ckt->CKTlteAbstol;
    double M, hcap = HUGE;
    CKTnode *node;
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
        node = ckt->CKTnodes;
        for (i = 1; i <= size; i++) {
            double dn, dp, dpp, rho, x;
            node = node->next;
            if (node->type != SP_VOLTAGE)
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
#endif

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
        CKTnode* node;
        double timetemp;
        double tmp;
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
        if (ckt->CKTlteVglobal) {
            node = ckt->CKTnodes;
            for (i = 1; i <= size; i++) {
                node = node->next;
                if (node->type == SP_VOLTAGE && fabs(ckt->CKTrhs[i]) > ckt->CKTlteVmax)
                    ckt->CKTlteVmax = fabs(ckt->CKTrhs[i]);
            }
        }
        node = ckt->CKTnodes;
        for (i = 1; i <= size; i++) {
            node = node->next;
            if (node->type != SP_VOLTAGE)
                continue;
            diff = ckt->CKTrhs[i] - ckt->CKTpred[i];
            if (diff == 0)
                continue;
            tol = MAX(fabs(ckt->CKTrhs[i]), fabs(ckt->CKTpred[i]));
            if (ckt->CKTlteVglobal)
                tol = MAX(tol, ckt->CKTlteVmax);
            tol = tol * ckt->CKTlteReltol + ckt->CKTlteAbstol;
            tmp = ckt->CKTlteTrtol * tol / (frac * fabs(diff));
            switch (k) {
            case 1:  tmp = sqrt(tmp); break;
            case 2:  tmp = cbrt(tmp); break;
            default: tmp = pow(tmp, 1.0 / (k + 1)); break;
            }
            tmp *= ckt->CKTdeltaOld[0];
            timetemp = MIN(timetemp, tmp);
#ifdef STEPDEBUG
            printf("%s: cor=%g, pred=%g, tol=%g, h->%g\n", node->name,
                   ckt->CKTrhs[i], ckt->CKTpred[i], tol, tmp);
#endif
        }
#ifdef PREDICTOR
        if (ckt->CKTregenLimit)
            timetemp = regen_limit(ckt, timetemp, size);
#endif
        *timeStep = MIN(2 * *timeStep, timetemp);
        ckt->CKTstat->STATtranTruncTime += SPfrontEnd->IFseconds() - startTime;
        return(OK);
    }
}
