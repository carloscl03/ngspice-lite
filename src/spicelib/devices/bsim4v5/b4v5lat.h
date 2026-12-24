/* fork-lite: latency of quiet devices, see b4v5lat.c */
#ifndef B4V5LAT_H
#define B4V5LAT_H

void BSIM4v5LatInvalidate(void);
void BSIM4v5LatReset(void);

#ifdef USE_OMP
/* run only the stamp section of BSIM4v5LoadOMP, for the last evaluation of
   the instance, made at v0, with this ag0 and without charge currents */
struct BSIM4v5Split {
    double ag0;
    const double *v0;   /* vds vgs vbs vges vgms vdbs vsbs vses vdes */
    double *cq;         /* capacitance rows times ag0:
                           qg (vgb vbd vbs), qd (vgb vbd vbs vbd_jct),
                           qb (vgb vbd vbs), qbs (vbs_jct) */
};

int BSIM4v5LoadOMP(BSIM4v5instance *here, CKTcircuit *ckt, struct BSIM4v5StampVals *sv,
                   const struct BSIM4v5Split *split);
void BSIM4v5StampRange(BSIM4v5instance **InstArray, int lo, int hi, double *rhs,
                       const struct BSIM4v5StampVals *svbase);
void BSIM4v5LatPrepare(BSIM4v5instance **inst, int n);
void BSIM4v5LatQuery(BSIM4v5instance *here, const CKTcircuit *ckt);
void BSIM4v5LatForget(BSIM4v5instance **inst, int n);
int BSIM4v5LatRange(BSIM4v5instance **inst, int lo, int hi, CKTcircuit *ckt,
                    double *rhs, long *full);
#endif
#endif
