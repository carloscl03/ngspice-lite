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

#ifdef PREDICTOR

int
NIpred(CKTcircuit * ckt)
{
    int i;
    int size;
    CKTnode *node;

    /* for our prediction, we have:
     *  ckt->CKTrhs[] is the current solution
     *  ckt->CKTsols[8][] is the set of previous solutions
     *
     * we want:
     *  ckt->CKTpred[] = ckt->CKTrhs = prediction based on proper number of
     *      previous time steps.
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
        node = ckt->CKTnodes;
        switch (ckt->CKTorder) {

        case 1:
            for (i = 0; i <= size; i++) {
                ckt->CKTpred[i] = ckt->CKTrhs[i] =
                    ckt->CKTagp[0] * ckt->CKTsols[0][i] +
                    ckt->CKTagp[1] * ckt->CKTsols[1][i] ;
                node = node->next;
            }
            break;
        case 2:
            for (i = 0; i <= size; i++) {
                ckt->CKTpred[i] = ckt->CKTrhs[i] =
                    ckt->CKTagp[0] * ckt->CKTsols[0][i] +
                    ckt->CKTagp[1] * ckt->CKTsols[1][i] +
                    ckt->CKTagp[2] * ckt->CKTsols[2][i] ;
                node = node->next;
            }
            break;
        case 3:
            for (i = 0; i <= size; i++) {
                ckt->CKTpred[i] = ckt->CKTrhs[i] =
                    ckt->CKTagp[0] * ckt->CKTsols[0][i] +
                    ckt->CKTagp[1] * ckt->CKTsols[1][i] +
                    ckt->CKTagp[2] * ckt->CKTsols[2][i] +
                    ckt->CKTagp[3] * ckt->CKTsols[3][i] ;
            }
            break;
        case 4:
            for (i = 0; i <= size; i++) {
                ckt->CKTpred[i] = ckt->CKTrhs[i] =
                    ckt->CKTagp[0] * ckt->CKTsols[0][i] +
                    ckt->CKTagp[1] * ckt->CKTsols[1][i] +
                    ckt->CKTagp[2] * ckt->CKTsols[2][i] +
                    ckt->CKTagp[3] * ckt->CKTsols[3][i] +
                    ckt->CKTagp[4] * ckt->CKTsols[4][i] ;
            }
            break;
        case 5:
            for (i = 0; i <= size; i++) {
                ckt->CKTpred[i] = ckt->CKTrhs[i] =
                    ckt->CKTagp[0] * ckt->CKTsols[0][i] +
                    ckt->CKTagp[1] * ckt->CKTsols[1][i] +
                    ckt->CKTagp[2] * ckt->CKTsols[2][i] +
                    ckt->CKTagp[3] * ckt->CKTsols[3][i] +
                    ckt->CKTagp[4] * ckt->CKTsols[4][i] +
                    ckt->CKTagp[5] * ckt->CKTsols[5][i] ;
            }
            break;
        case 6:
            for (i = 0; i <= size; i++) {
                ckt->CKTpred[i] = ckt->CKTrhs[i] =
                    ckt->CKTagp[0] * ckt->CKTsols[0][i] +
                    ckt->CKTagp[1] * ckt->CKTsols[1][i] +
                    ckt->CKTagp[2] * ckt->CKTsols[2][i] +
                    ckt->CKTagp[3] * ckt->CKTsols[3][i] +
                    ckt->CKTagp[4] * ckt->CKTsols[4][i] +
                    ckt->CKTagp[5] * ckt->CKTsols[5][i] +
                    ckt->CKTagp[6] * ckt->CKTsols[6][i] ;
            }
            break;
        default:
            return(E_ORDER);
        }
        break;

    default:
        return(E_METHOD);
    }

    return(OK);
}

#else
int Dummy_Symbol;
#endif /* PREDICTOR */
