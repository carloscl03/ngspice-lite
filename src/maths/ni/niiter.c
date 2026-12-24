/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: 2001 AlansFixes
**********/

/*
 * NIiter(ckt,maxIter)
 *
 *  This subroutine performs the actual numerical iteration.
 *  It uses the sparse matrix stored in the circuit struct
 *  along with the matrix loading program, the load data, the
 *  convergence test function, and the convergence parameters
 */

#include "ngspice/ngspice.h"
#include "ngspice/trandefs.h"
#include "ngspice/cktdefs.h"
#include "ngspice/smpdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/fteext.h"
#include "ngspice/ngtune.h"

/* Limit the number of 'singular matrix' warnings */
static int msgcount = 0;

/* fork-lite: with latent devices (.options bypass=2, see b4v5lat.c) most
 * second iterations find every transistor within reach of the linear model
 * it was stamped with in the first one.  If nothing else changed either, the
 * system is the one just solved, and the iterate CKTrhsOld is its solution:
 * the step has converged without factoring the matrix again.  The test is on
 * the loaded system itself, so it holds for any other device.  The absolute
 * part covers nodes that only carry leakage, where rounding is large next to
 * the terms of the equation. */
#define LAT_RESTOL 1e-11
#define LAT_RESABS 1e-12

static double *
lat_work(CKTcircuit *ckt, int size)
{
    if (size > ckt->CKTlatWorkSize) {
        FREE(ckt->CKTlatWork);
        ckt->CKTlatWork = TMALLOC(double, 3 * (size + 1));
        ckt->CKTlatWorkSize = size;
    }
    return ckt->CKTlatWork;
}

static int
ni_unchanged(CKTcircuit *ckt)
{
    int size = SMPmatSize(ckt->CKTmatrix);
    double *work = lat_work(ckt, size);

    if (!SMPunchanged(ckt->CKTmatrix, ckt->CKTrhsOld, ckt->CKTrhs,
                      ckt->CKTdiagGmin, LAT_RESTOL,
                      MIN(ckt->CKTabstol, LAT_RESABS), work))
        return 0;
    memcpy(ckt->CKTrhs, ckt->CKTrhsOld, (size_t) (size + 1) * sizeof(double));
    return 1;
}

#ifdef KLU
/* fork-lite: a refactorisation keeps the pivots of the last factorisation.
 * When the matrix has moved far from the one they were chosen for (a circuit
 * that powers up), they can lose all accuracy without any of them being
 * zero.  Newton then wanders until the iteration limit, and the caller's
 * retry starts with new pivots; with latent devices the wrong solutions can
 * also repeat and pass for a converged point.  So the solution is checked
 * against the system in the iterations beyond the third and in one of every
 * LAT_CHECK others, and new pivots are chosen when it does not satisfy it. */
#define LAT_CHECK 64
#define LAT_PIVTOL 1e-9

static int
lat_check_due(CKTcircuit *ckt, int iterno)
{
    return ckt->CKTlatSkip > 0 && ckt->CKTkluMODE && (ckt->CKTmode & MODETRAN) &&
        (iterno > 3 || ++ckt->CKTlatSolves % LAT_CHECK == 0);
}
#endif

/* Newton iteration with exactly maxIter iterations allowed.
 * Return value is non-zero for convergence failure. */

static int
ni_iterate(CKTcircuit *ckt, int maxIter)
{
    double startTime, *OldCKTstate0 = NULL;
    int error, i, j;

    int iterno = 0;
    int ipass = 0;
#ifdef KLU
    double *latb = NULL;    /* right hand side kept to check the solution */
    int newpiv;             /* the pivots were chosen in this iteration */
#endif

    if ((ckt->CKTmode & MODETRANOP) && (ckt->CKTmode & MODEUIC)) {
        SWAP(double *, ckt->CKTrhs, ckt->CKTrhsOld);
        error = CKTload(ckt);
        if (error)
            return(error);
        return(OK);
    }

#ifdef WANT_SENSE2
    if (ckt->CKTsenInfo) {
        error = NIsenReinit(ckt);
        if (error)
            return(error);
    }
#endif

    if (ckt->CKTniState & NIUNINITIALIZED) {
        error = NIreinit(ckt); /* always returns 0 */
        if (error) {
#ifdef STEPDEBUG
            printf("re-init returned error \n");
#endif
            return(error);
        }
    }

    /* OldCKTstate0 = TMALLOC(double, ckt->CKTnumStates + 1); */

    for (;;) {

        /* fork-lite: num_threads=auto measures every Newton iteration
           and may change the thread count here, between two iterations */
        ngtune_iter(ckt);

        ckt->CKTnoncon = 0;

#ifdef NEWPRED
        if (!(ckt->CKTmode & MODEINITPRED))
#endif
        {

            ckt->CKTlatFull = ckt->CKTlatSkip = 0;
            error = CKTload(ckt);
            /* printf("loaded, noncon is %d\n", ckt->CKTnoncon); */
            /* fflush(stdout); */
            iterno++;
            if (error) {
                ckt->CKTstat->STATnumIter += iterno;
#ifdef STEPDEBUG
                printf("load returned error \n");
#endif
                FREE(OldCKTstate0);
                return (error);
            }

            /* printf("after loading, before solving\n"); */
            /* CKTdump(ckt); */

            if (ckt->CKTlatSkip > 0 && ckt->CKTlatFull == 0 && iterno > 1 &&
                ckt->CKTnoncon == 0 &&
                (ckt->CKTmode & MODETRAN) && (ckt->CKTmode & MODEINITFLOAT) &&
                !(ckt->CKTniState & NISHOULDREORDER) && ni_unchanged(ckt))
            {
                ckt->CKTcurConvFails = 0;
                ckt->CKTstat->STATnumIter += iterno;
                FREE(OldCKTstate0);
                return(OK);
            }

            if (!(ckt->CKTniState & NIDIDPREORDER)) {
                error = SMPpreOrder(ckt->CKTmatrix);
                if (error) {
                    ckt->CKTstat->STATnumIter += iterno;
#ifdef STEPDEBUG
                    printf("pre-order returned error \n");
#endif
                    FREE(OldCKTstate0);
                    return(error); /* badly formed matrix */
                }
                ckt->CKTniState |= NIDIDPREORDER;
            }

            if ((ckt->CKTmode & MODEINITJCT) ||
                ((ckt->CKTmode & MODEINITTRAN) && (iterno == 1)))
            {
                ckt->CKTniState |= NISHOULDREORDER;
            }

#ifdef KLU
            newpiv = (ckt->CKTniState & NISHOULDREORDER) != 0;
#endif
            if (ckt->CKTniState & NISHOULDREORDER) {
                startTime = SPfrontEnd->IFseconds();

#ifdef KLU
                if (ckt->CKTkluMODE) {
                    ckt->CKTmatrix->SMPkluMatrix->KLUloadDiagGmin = 1 ;
                }
#endif

                error = SMPreorder(ckt->CKTmatrix, ckt->CKTpivotAbsTol,
                                   ckt->CKTpivotRelTol, ckt->CKTdiagGmin);
                ckt->CKTstat->STATreorderTime +=
                    SPfrontEnd->IFseconds() - startTime;
                if (error) {
                    /* new feature - we can now find out something about what is
                     * wrong - so we ask for the troublesome entry
                     * Limit the number of messages to 6, if not 'set ngdebug'.
                     */
                    if (ft_ngdebug || msgcount < 6) {
                        SMPgetError(ckt->CKTmatrix, &i, &j);
                        if(eq(NODENAME(ckt, i), NODENAME(ckt, j)))
                            SPfrontEnd->IFerrorf(ERR_WARNING, "singular matrix:  check node %s\n", NODENAME(ckt, i));
                        else
                            SPfrontEnd->IFerrorf(ERR_WARNING, "singular matrix:  check nodes %s and %s\n", NODENAME(ckt, i), NODENAME(ckt, j));
                        msgcount += 1;
                    }
                    ckt->CKTstat->STATnumIter += iterno;
#ifdef STEPDEBUG
                    printf("reorder returned error \n");
#endif
                    FREE(OldCKTstate0);
                    return(error); /* can't handle these errors - pass up! */
                }
                ckt->CKTniState &= ~NISHOULDREORDER;
            } else {
                startTime = SPfrontEnd->IFseconds();

#ifdef KLU
                if (ckt->CKTkluMODE) {
                    ckt->CKTmatrix->SMPkluMatrix->KLUloadDiagGmin = 1 ;
                    /* latent devices leave most of the matrix as it was */
                    ckt->CKTmatrix->SMPkluMatrix->KLUmatrixCommon->partial =
                        ckt->CKTlatSkip > 0 && (ckt->CKTmode & MODETRAN) ;
                }
#endif

                error = SMPluFac(ckt->CKTmatrix, ckt->CKTpivotAbsTol,
                                 ckt->CKTdiagGmin);
                ckt->CKTstat->STATdecompTime +=
                    SPfrontEnd->IFseconds() - startTime;

#ifdef KLU
                if ((ckt->CKTkluMODE) && (error == E_SINGULAR)) {

                    /* Francesco Lannutti - 25 Aug 2020
                     * If the matrix is numerically singular during ReFactorization, take the same matrix and factor it from scratch in the same iteration.
                     * This is my mod with KLU. It saves run-time, but also the system at the next iteration may be different.
                     * How do we guarantee that the system is the same at the next iteration? So, the original SPARSE version below sounds like a bug.
                     */
                    if (ft_ngdebug)
                        fprintf (stderr, "Warning: KLU ReFactor failed. Factoring again...\n") ;
                    ckt->CKTniState |= NISHOULDREORDER;
                    ckt->CKTmatrix->SMPkluMatrix->KLUloadDiagGmin = 0 ;
                    error = SMPreorder(ckt->CKTmatrix, ckt->CKTpivotAbsTol, ckt->CKTpivotRelTol, ckt->CKTdiagGmin);
                    ckt->CKTstat->STATreorderTime += SPfrontEnd->IFseconds() - startTime;
                    if (error) {
                        SMPgetError(ckt->CKTmatrix, &i, &j);
                        if (ft_ngdebug || msgcount < 6) {
                            SMPgetError(ckt->CKTmatrix, &i, &j);
                            if (eq(NODENAME(ckt, i), NODENAME(ckt, j)))
                                SPfrontEnd->IFerrorf(ERR_WARNING, "singular matrix:  check node %s\n", NODENAME(ckt, i));
                            else
                                SPfrontEnd->IFerrorf(ERR_WARNING, "singular matrix:  check nodes %s and %s\n", NODENAME(ckt, i), NODENAME(ckt, j));
                            msgcount += 1;
                        }

                        /* CKTload(ckt); */
                        /* SMPprint(ckt->CKTmatrix, stdout); */
                        /* seems to be singular - pass the bad news up */
                        ckt->CKTstat->STATnumIter += iterno;
#ifdef STEPDEBUG
                        printf("lufac returned error \n");
#endif
                        FREE(OldCKTstate0);
                        return(error);
                    }
                } else if (error) {
                    if (!(ckt->CKTkluMODE) && (error == E_SINGULAR)) {

                        /* Francesco Lannutti - 25 Aug 2020
                         * If the matrix is numerically singular during ReFactorization, factor it from scratch at the next iteration.
                         * This is the original SPICE3F5 code and uses SPARSE.
                         */

                        ckt->CKTniState |= NISHOULDREORDER;
                        DEBUGMSG(" forced reordering....\n");
                        continue;
                    }
                    /* CKTload(ckt); */
                    /* SMPprint(ckt->CKTmatrix, stdout); */
                    /* seems to be singular - pass the bad news up */
                    ckt->CKTstat->STATnumIter += iterno;
#ifdef STEPDEBUG
                    printf("lufac returned error \n");
#endif
                    FREE(OldCKTstate0);
                    return(error);
                }
#else
                if (error) {
                    if (error == E_SINGULAR) {

                        /* Francesco Lannutti - 25 Aug 2020
                         * If the matrix is numerically singular during ReFactorization, factor it from scratch at the next iteration.
                         * This is the original SPICE3F5 code and uses SPARSE.
                         */

                        ckt->CKTniState |= NISHOULDREORDER;
                        DEBUGMSG(" forced reordering....\n");
                        continue;
                    }
                    /* CKTload(ckt); */
                    /* SMPprint(ckt->CKTmatrix, stdout); */
                    /* seems to be singular - pass the bad news up */
                    ckt->CKTstat->STATnumIter += iterno;
#ifdef STEPDEBUG
                    printf("lufac returned error \n");
#endif
                    FREE(OldCKTstate0);
                    return(error);
                }
#endif

            }

            /* moved it to here as if xspice is included then CKTload changes
               CKTnumStates the first time it is run */
            /* fork-lite: OldCKTstate0 is only used by the node damping
               block below, which runs in the operating point only */
            if (ckt->CKTnodeDamping &&
                (ckt->CKTmode & (MODETRANOP | MODEDCOP | MODEDCTRANCURVE))) {
                if (!OldCKTstate0)
                    OldCKTstate0 = TMALLOC(double, ckt->CKTnumStates + 1);
                if (ckt->CKTstate0)
                    memcpy(OldCKTstate0, ckt->CKTstate0,
                           (size_t) ckt->CKTnumStates * sizeof(double));
            }

            startTime = SPfrontEnd->IFseconds();
#ifdef KLU
            latb = NULL;
            if (!newpiv && lat_check_due(ckt, iterno)) {
                int size = SMPmatSize(ckt->CKTmatrix);
                latb = lat_work(ckt, size) + 2 * (size + 1);
                memcpy(latb, ckt->CKTrhs, (size_t) (size + 1) * sizeof(double));
            }
#endif
            SMPsolve(ckt->CKTmatrix, ckt->CKTrhs, ckt->CKTrhsSpare);
#ifdef KLU
            /* the matrix already includes the diagonal gmin */
            if (latb && !SMPunchanged(ckt->CKTmatrix, ckt->CKTrhs, latb, 0.0,
                                      LAT_PIVTOL, LAT_RESABS, ckt->CKTlatWork)) {
                ckt->CKTniState |= NISHOULDREORDER;
                ckt->CKTnoncon = 1;     /* solve again with new pivots */
            }
#endif
            ckt->CKTstat->STATsolveTime +=
                SPfrontEnd->IFseconds() - startTime;
#ifdef STEPDEBUG
            /*XXXX*/
            if (ckt->CKTrhs[0] != 0.0)
                printf("NIiter: CKTrhs[0] = %g\n", ckt->CKTrhs[0]);
            if (ckt->CKTrhsSpare[0] != 0.0)
                printf("NIiter: CKTrhsSpare[0] = %g\n", ckt->CKTrhsSpare[0]);
            if (ckt->CKTrhsOld[0] != 0.0)
                printf("NIiter: CKTrhsOld[0] = %g\n", ckt->CKTrhsOld[0]);
            /*XXXX*/
#endif
            ckt->CKTrhs[0] = 0;
            ckt->CKTrhsSpare[0] = 0;
            ckt->CKTrhsOld[0] = 0;

            if (iterno > maxIter) {
                ckt->CKTstat->STATnumIter += iterno;
                /* we don't use this info during transient analysis */
                if (ckt->CKTcurrentAnalysis != DOING_TRAN) {
                    FREE(errMsg);
                    errMsg = copy("Too many iterations without convergence");
#ifdef STEPDEBUG
                    fprintf(stderr, "too many iterations without convergence: %d iter's (max iter == %d)\n",
                    iterno, maxIter);
#endif
                    FREE(errMsg);
                }
                FREE(OldCKTstate0);
                return(E_ITERLIM);
            }

            if ((ckt->CKTnoncon == 0) && (iterno != 1))
                ckt->CKTnoncon = NIconvTest(ckt);
            else
                ckt->CKTnoncon = 1;

#ifdef STEPDEBUG
            printf("noncon is %d\n", ckt->CKTnoncon);
#endif
        }

        /* Node damping (.option nodedamping): in the DC operating point and
         * the DC sweep, limit the Newton update so that no node voltage moves
         * more than max(absdv, reldv * |v|) in one iteration.  The whole
         * update (node voltages, branch currents and device states) is scaled
         * by the same factor, so the Newton direction is kept; near the
         * solution the updates are far below the limit and the iteration is
         * unchanged.  Without it, Newton can take steps of many kV from a poor
         * starting point and settle on a non-physical root of a model outside
         * its range of validity.  absdv (0.5 V) and reldv (2.0) are the
         * defaults of the existing options.
         */
        if ((ckt->CKTnodeDamping != 0) &&
            (ckt->CKTnoncon != 0) &&
            (ckt->CKTmode & (MODETRANOP | MODEDCOP | MODEDCTRANCURVE)) &&
            (iterno > 1))
        {
            CKTnode *node;
            double diff, lim, damp_factor = 1.0;
            for (node = ckt->CKTnodes->next; node; node = node->next)
                if (node->type == SP_VOLTAGE) {
                    diff = fabs(ckt->CKTrhs[node->number] - ckt->CKTrhsOld[node->number]);
                    lim = MAX(ckt->CKTabsDv,
                              ckt->CKTrelDv * fabs(ckt->CKTrhsOld[node->number]));
                    if (diff > lim && lim / diff < damp_factor)
                        damp_factor = lim / diff;
                }

            if (damp_factor < 1.0) {
                for (node = ckt->CKTnodes->next; node; node = node->next) {
                    diff = ckt->CKTrhs[node->number] - ckt->CKTrhsOld[node->number];
                    ckt->CKTrhs[node->number] =
                        ckt->CKTrhsOld[node->number] + (damp_factor * diff);
                }
                for (i = 0; i < ckt->CKTnumStates; i++) {
                    diff = ckt->CKTstate0[i] - OldCKTstate0[i];
                    ckt->CKTstate0[i] = OldCKTstate0[i] + (damp_factor * diff);
                }
            }
        }

        if (ckt->CKTmode & MODEINITFLOAT) {
            if ((ckt->CKTmode & MODEDC) && ckt->CKThadNodeset) {
                if (ipass)
                    ckt->CKTnoncon = ipass;
                ipass = 0;
            }
            if (ckt->CKTnoncon == 0) {
                ckt->CKTstat->STATnumIter += iterno;
                FREE(OldCKTstate0);
                return(OK);
            }
        } else if (ckt->CKTmode & MODEINITJCT) {
            ckt->CKTmode = (ckt->CKTmode & ~INITF) | MODEINITFIX;
            ckt->CKTniState |= NISHOULDREORDER;
        } else if (ckt->CKTmode & MODEINITFIX) {
            if (ckt->CKTnoncon == 0)
                ckt->CKTmode = (ckt->CKTmode & ~INITF) | MODEINITFLOAT;
            ipass = 1;
        } else if (ckt->CKTmode & MODEINITSMSIG) {
            ckt->CKTmode = (ckt->CKTmode & ~INITF) | MODEINITFLOAT;
        } else if (ckt->CKTmode & MODEINITTRAN) {
            if (iterno <= 1)
                ckt->CKTniState |= NISHOULDREORDER;
            ckt->CKTmode = (ckt->CKTmode & ~INITF) | MODEINITFLOAT;
        } else if (ckt->CKTmode & MODEINITPRED) {
            ckt->CKTmode = (ckt->CKTmode & ~INITF) | MODEINITFLOAT;
        } else {
            ckt->CKTstat->STATnumIter += iterno;
#ifdef STEPDEBUG
            printf("bad initf state \n");
#endif
            FREE(OldCKTstate0);
            return(E_INTERN);
            /* impossible - no such INITF flag! */
        }

        /* build up the lvnim1 array from the lvn array */
        SWAP(double *, ckt->CKTrhs, ckt->CKTrhsOld);
        /* printf("after loading, after solving\n"); */
        /* CKTdump(ckt); */
    }
    /*NOTREACHED*/
}


/* NIiter() - return value is non-zero for convergence failure.
 * The limit is raised to at least 100 iterations: some operating point
 * and sweep problems only converge with more iterations than requested. */

int
NIiter(CKTcircuit *ckt, int maxIter)
{
    if (maxIter < 100)
        maxIter = 100;
    return ni_iterate(ckt, maxIter);
}


/* NItranIter() - Newton solve of one transient time step that honours the
 * caller's limit (itl4).  A step that needs more iterations is rejected and
 * retried with a smaller time step instead of being accepted after a long
 * search: across a regenerative transition the discretized system can have
 * more than one solution, and a long search may end on either of them. */

int
NItranIter(CKTcircuit *ckt, int maxIter)
{
    return ni_iterate(ckt, maxIter);
}

void NIresetwarnmsg(void) {
    msgcount = 0;
}
