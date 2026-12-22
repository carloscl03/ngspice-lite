/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/

/*
 * NIpred(ckt)
 *
 *  This subroutine does node voltage prediction based on the
 *  integration method
 */

#include "ngspice/ngspice.h"
#include "ngspice/trandefs.h"
#include "ngspice/cktdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/smpdefs.h"

int
NIpred(CKTcircuit * ckt)
{
    int i, k;
    int size;
    double p;

    /* for our prediction, we have:
     *  ckt->CKTrhs[] is the current solution
     *  ckt->CKTsols[8][] is the set of previous solutions
     *
     * we want:
     *  ckt->CKTpred[] = prediction based on proper number of
     *      previous time steps.
     *  With PREDICTOR defined it is also copied to ckt->CKTrhs[], the
     *  starting point of the Newton iteration. Without it the predictor
     *  is only the reference of the voltage based truncation (newtrunc)
     *  and the starting point is left to the devices (see CKTusePred).
     */


    size = SMPmatSize(ckt->CKTmatrix);

    switch (ckt->CKTintegrateMethod) {

    /* Both methods: CKTagp (NIcomCof) extrapolates the polynomial through the
     * last order+1 solutions to the new time point.  The trapezoidal
     * predictor used to apply Adams-Bashforth weights to divided
     * differences, which are derivatives at mid-interval, not at the
     * solution points: its error was O(h^2) against the O(h^3) error of
     * the corrector. */
    case TRAPEZOIDAL:
    case GEAR:
        if (ckt->CKTorder < 1 || ckt->CKTorder > 6)
            return(E_ORDER);
        for (i = 0; i <= size; i++) {
            p = 0;
            for (k = 0; k <= ckt->CKTorder; k++)
                p += ckt->CKTagp[k] * ckt->CKTsols[k][i];
            ckt->CKTpred[i] = p;
#ifdef PREDICTOR
            ckt->CKTrhs[i] = p;
#endif
        }
        break;

    default:
        return(E_METHOD);
    }

    return(OK);
}
