/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/

/*
 * NIconvTest(ckt)
 *  perform the convergence test - returns 1 if any of the 
 *  values in the old and new arrays have changed by more 
 *  than absTol + relTol*(max(old,new)), otherwise returns 0
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/smpdefs.h"

extern bool ft_ngdebug;


/* fork-lite: 1 for the equations that are node voltages, as a flat array;
   walking the node list costs about one cache miss per equation, more than
   the loops over the solution that need the type */
const char *
NIvoltNodes(CKTcircuit *ckt)
{
    int i, size = SMPmatSize(ckt->CKTmatrix);
    CKTnode *node = ckt->CKTnodes;

    if (!ckt->CKTconvVolt || ckt->CKTconvVoltSize != size) {
        FREE(ckt->CKTconvVolt);
        ckt->CKTconvVolt = TMALLOC(char, size + 1);
        for (i = 1; i <= size; i++) {
            node = node->next;
            ckt->CKTconvVolt[i] = (node->type == SP_VOLTAGE);
        }
        ckt->CKTconvVoltSize = size;
    }
    return ckt->CKTconvVolt;
}

int
NIconvTest(CKTcircuit *ckt)
{
    int i; /* generic loop variable */
    int size;  /* size of the matrix */
    double old;
    double new;
    double tol;
    const char *volt;
    const double *rhs, *rhsOld;
    static int nancount = 0;

    size = SMPmatSize(ckt->CKTmatrix);
#ifdef STEPDEBUG
    for (i=1;i<=size;i++) {
        new =  ckt->CKTrhs [i] ;
        old =  ckt->CKTrhsOld [i] ;
        printf("chk for convergence:   %s    new: %g    old: %g\n",CKTnodName(ckt,i),new,old);
    }
#endif /* STEPDEBUG */
    volt = NIvoltNodes(ckt);
    rhs = ckt->CKTrhs;
    rhsOld = ckt->CKTrhsOld;
    for (i=1;i<=size;i++) {
        new =  rhs [i] ;
        old =  rhsOld [i] ;
        if (isnan(new)) {
            if (ft_ngdebug && nancount < 10) {
                fprintf(stderr, "Warning: non-convergence, node %s is nan\n", CKTnodName(ckt, i));
                nancount++;
            }
            else if (ft_ngdebug && nancount == 10) {
                fprintf(stderr, "    non-convergence warnings (nan) limited to 10 node %s\n", CKTnodName(ckt, i));
                nancount++;
            }
            return 1;
        }
        if (volt[i]) {
            tol =  ckt->CKTreltol * (MAX(fabs(old),fabs(new))) +
                    ckt->CKTvoltTol;
            if (fabs(new-old) >tol ) {
#ifdef STEPDEBUG
                printf(" non-convergence at node (type=3) %s (fabs(new-old)>tol --> fabs(%g-%g)>%g)\n",CKTnodName(ckt,i),new,old,tol);
                printf("    reltol: %g    voltTol: %g   (tol=reltol*(MAX(fabs(old),fabs(new))) + voltTol)\n",ckt->CKTreltol,ckt->CKTvoltTol);
#endif /* STEPDEBUG */
                ckt->CKTtroubleNode = i;
                ckt->CKTtroubleElt = NULL;
                return(1);
            }
        } else {
            tol =  ckt->CKTreltol * (MAX(fabs(old),fabs(new))) +
                    ckt->CKTabstol;
            if (fabs(new-old) >tol ) {
#ifdef STEPDEBUG
                printf(" non-convergence at node (current) %s (fabs(new-old)>tol --> fabs(%g-%g)>%g)\n",CKTnodName(ckt,i),new,old,tol);
                printf("    reltol: %g    abstol: %g   (tol=reltol*(MAX(fabs(old),fabs(new))) + abstol)\n",ckt->CKTreltol,ckt->CKTabstol);
#endif /* STEPDEBUG */
                ckt->CKTtroubleNode = i;
                ckt->CKTtroubleElt = NULL;
                return(1);
            }
        }
    }

#ifdef NEWCONV
    i = CKTconvTest(ckt);
    /* The individual testers, called by CKTconvTest, set
     * ckt->CKTnoncon and ckt->CKTtroubleElt appropriately. */
    if (ckt->CKTnoncon != 0) {
        /* fork-lite: the node voltages converged, only device current tests
         * failed. curconv=0 ignores them (ngspice <= 46), 1 insists (47),
         * 2 insists until they have failed curconvmax consecutive times, then accepts until they pass again (see CKTsetup) */
        int give_up = ckt->CKTcurConv == 0 ||
            (ckt->CKTcurConv == 2 && ++ckt->CKTcurConvFails >= ckt->CKTcurConvMax);
        if (!give_up) {
            ckt->CKTtroubleNode = 0;
            return(1);
        }
        ckt->CKTnoncon = 0;
    } else {
        /* currents converged: insist on them again from now on */
        ckt->CKTcurConvFails = 0;
    }
    /* CKTconvTest early-returns nonzero 'i' on the first error
     * in evaluating convergence (such as parameter out of range) so
     * there may be untested devices that have not yet converged */
    if (i)
	ckt->CKTtroubleNode = 0;
    return(i);
#else /* NEWCONV */
    return(0);
#endif /* NEWCONV */
}
