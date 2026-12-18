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
        node = ckt->CKTnodes;
        for (i = 1; i <= size; i++) {
            node = node->next;
            if (node->type != SP_VOLTAGE)
                continue;
            diff = ckt->CKTrhs[i] - ckt->CKTpred[i];
            if (diff == 0)
                continue;
            tol = MAX(fabs(ckt->CKTrhs[i]), fabs(ckt->CKTpred[i])) *
                ckt->CKTlteReltol + ckt->CKTlteAbstol;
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
        *timeStep = MIN(2 * *timeStep, timetemp);
        ckt->CKTstat->STATtranTruncTime += SPfrontEnd->IFseconds() - startTime;
        return(OK);
    }
}
