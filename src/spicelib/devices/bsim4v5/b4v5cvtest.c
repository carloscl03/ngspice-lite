/**** BSIM4.5.0 Released by Xuemei (Jane) Xi 07/29/2005 ****/

/**********
 * Copyright 2005 Regents of the University of California. All rights reserved.
 * File: b4cvtest.c of BSIM4.5.0.
 * Author: 2000 Weidong Liu
 * Authors: 2001- Xuemei Xi, Mohan Dunga, Ali Niknejad, Chenming Hu.
 * Project Director: Prof. Chenming Hu.
 * Modified by Xuemei Xi, 04/06/2001.
 * Modified by Xuemei Xi, 10/05/2001.
 * Modified by Xuemei Xi, 05/09/2003.
 **********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "bsim4v5def.h"
#include "ngspice/trandefs.h"
#include "ngspice/const.h"
#include "ngspice/devdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


#include "ngspice/ngpool.h"

/* fork-lite: the test for one instance; 1 = not converged. The former loop
   body, unchanged except that the non-convergence exits return 1. */
static int
BSIM4v5convTestOne(BSIM4v5instance *here, CKTcircuit *ckt)
{
BSIM4v5model *model = BSIM4v5modPtr(here);
double delvbd, delvbs, delvds, delvgd, delvgs;
double delvdbd, delvsbs; 
double delvbd_jct, delvbs_jct;
double vds, vgs, vgd, vgdo, vbs, vbd;
double vdbd, vdbs, vsbs;
double cbhat, cdhat, Idtot, Ibtot;
double vses, vdes, vdedo, delvses, delvded, delvdes;
double Isestot, cseshat, Idedtot, cdedhat;
double Igstot, cgshat, Igdtot, cgdhat, Igbtot, cgbhat;
double tol0, tol1, tol2, tol3, tol4, tol5, tol6;

	      vds = model->BSIM4v5type
                  * (*(ckt->CKTrhsOld + here->BSIM4v5dNodePrime)
                  - *(ckt->CKTrhsOld + here->BSIM4v5sNodePrime));
              vgs = model->BSIM4v5type
                  * (*(ckt->CKTrhsOld + here->BSIM4v5gNodePrime)
                  - *(ckt->CKTrhsOld + here->BSIM4v5sNodePrime));
              vbs = model->BSIM4v5type
                  * (*(ckt->CKTrhsOld + here->BSIM4v5bNodePrime)
                  - *(ckt->CKTrhsOld + here->BSIM4v5sNodePrime));
              vdbs = model->BSIM4v5type
                   * (*(ckt->CKTrhsOld + here->BSIM4v5dbNode)
                   - *(ckt->CKTrhsOld + here->BSIM4v5sNodePrime));
              vsbs = model->BSIM4v5type
                   * (*(ckt->CKTrhsOld + here->BSIM4v5sbNode)
                   - *(ckt->CKTrhsOld + here->BSIM4v5sNodePrime));              
              vses = model->BSIM4v5type
                   * (*(ckt->CKTrhsOld + here->BSIM4v5sNode)
                   - *(ckt->CKTrhsOld + here->BSIM4v5sNodePrime));
              vdes = model->BSIM4v5type
                   * (*(ckt->CKTrhsOld + here->BSIM4v5dNode)
                   - *(ckt->CKTrhsOld + here->BSIM4v5sNodePrime));
              
              vgdo = *(ckt->CKTstate0 + here->BSIM4v5vgs)
                    - *(ckt->CKTstate0 + here->BSIM4v5vds);
              vbd = vbs - vds;
              vdbd = vdbs - vds;
              vgd = vgs - vds;

              delvbd = vbd - *(ckt->CKTstate0 + here->BSIM4v5vbd);
              delvdbd = vdbd - *(ckt->CKTstate0 + here->BSIM4v5vdbd);
              delvgd = vgd - vgdo;

              delvds = vds - *(ckt->CKTstate0 + here->BSIM4v5vds);
              delvgs = vgs - *(ckt->CKTstate0 + here->BSIM4v5vgs);
              delvbs = vbs - *(ckt->CKTstate0 + here->BSIM4v5vbs);
              delvsbs = vsbs - *(ckt->CKTstate0 + here->BSIM4v5vsbs);

              delvses = vses - (*(ckt->CKTstate0 + here->BSIM4v5vses));
              vdedo = *(ckt->CKTstate0 + here->BSIM4v5vdes)
                    - *(ckt->CKTstate0 + here->BSIM4v5vds);
              delvdes = vdes - *(ckt->CKTstate0 + here->BSIM4v5vdes);
              delvded = vdes - vds - vdedo;

              delvbd_jct = (!here->BSIM4v5rbodyMod) ? delvbd : delvdbd;
              delvbs_jct = (!here->BSIM4v5rbodyMod) ? delvbs : delvsbs;

              /* fork-lite: when every voltage is the one the last load used
                 (always the case unless that load limited a voltage, and then
                 NIconvTest does not get here), each predicted current below
                 is its total plus terms g * 0, and with abstol > 0 every
                 tolerance is positive, so no test can fail: skip reading
                 the conductances and currents of the instance. */
              if (delvbd == 0.0 && delvdbd == 0.0 && delvgd == 0.0 &&
                  delvds == 0.0 && delvgs == 0.0 && delvbs == 0.0 &&
                  delvsbs == 0.0 && delvses == 0.0 && delvded == 0.0 &&
                  ckt->CKTabstol > 0.0)
                  return 0;

              if (here->BSIM4v5mode >= 0)
              {   Idtot = here->BSIM4v5cd + here->BSIM4v5csub - here->BSIM4v5cbd
			+ here->BSIM4v5Igidl;
                  cdhat = Idtot - here->BSIM4v5gbd * delvbd_jct
                        + (here->BSIM4v5gmbs + here->BSIM4v5gbbs + here->BSIM4v5ggidlb) * delvbs
                        + (here->BSIM4v5gm + here->BSIM4v5gbgs + here->BSIM4v5ggidlg) * delvgs
                        + (here->BSIM4v5gds + here->BSIM4v5gbds + here->BSIM4v5ggidld) * delvds;

                  Igstot = here->BSIM4v5Igs + here->BSIM4v5Igcs;
                  cgshat = Igstot + (here->BSIM4v5gIgsg + here->BSIM4v5gIgcsg) * delvgs
                         + here->BSIM4v5gIgcsd * delvds + here->BSIM4v5gIgcsb * delvbs;

                  Igdtot = here->BSIM4v5Igd + here->BSIM4v5Igcd;
                  cgdhat = Igdtot + here->BSIM4v5gIgdg * delvgd + here->BSIM4v5gIgcdg * delvgs
                         + here->BSIM4v5gIgcdd * delvds + here->BSIM4v5gIgcdb * delvbs;

                  Igbtot = here->BSIM4v5Igb;
                  cgbhat = here->BSIM4v5Igb + here->BSIM4v5gIgbg * delvgs + here->BSIM4v5gIgbd
                         * delvds + here->BSIM4v5gIgbb * delvbs;
              }
              else
               {   Idtot = here->BSIM4v5cd + here->BSIM4v5cbd - here->BSIM4v5Igidl; /* bugfix */
                   cdhat = Idtot + here->BSIM4v5gbd * delvbd_jct + here->BSIM4v5gmbs 
                         * delvbd + here->BSIM4v5gm * delvgd 
                         - (here->BSIM4v5gds + here->BSIM4v5ggidls) * delvds 
                         - here->BSIM4v5ggidlg * delvgs - here->BSIM4v5ggidlb * delvbs;

                  Igstot = here->BSIM4v5Igs + here->BSIM4v5Igcd;
                  cgshat = Igstot + here->BSIM4v5gIgsg * delvgs + here->BSIM4v5gIgcdg * delvgd
                         - here->BSIM4v5gIgcdd * delvds + here->BSIM4v5gIgcdb * delvbd;

                  Igdtot = here->BSIM4v5Igd + here->BSIM4v5Igcs;
                  cgdhat = Igdtot + (here->BSIM4v5gIgdg + here->BSIM4v5gIgcsg) * delvgd
                         - here->BSIM4v5gIgcsd * delvds + here->BSIM4v5gIgcsb * delvbd;

                  Igbtot = here->BSIM4v5Igb;
                  cgbhat = here->BSIM4v5Igb + here->BSIM4v5gIgbg * delvgd - here->BSIM4v5gIgbd
                         * delvds + here->BSIM4v5gIgbb * delvbd;
              }

              Isestot = here->BSIM4v5gstot * (*(ckt->CKTstate0 + here->BSIM4v5vses));
              cseshat = Isestot + here->BSIM4v5gstot * delvses
                      + here->BSIM4v5gstotd * delvds + here->BSIM4v5gstotg * delvgs
                      + here->BSIM4v5gstotb * delvbs;

              Idedtot = here->BSIM4v5gdtot * vdedo;
              cdedhat = Idedtot + here->BSIM4v5gdtot * delvded
                      + here->BSIM4v5gdtotd * delvds + here->BSIM4v5gdtotg * delvgs
                      + here->BSIM4v5gdtotb * delvbs;

              /*
               *  Check convergence
               */

              if ((here->BSIM4v5off == 0)  || (!(ckt->CKTmode & MODEINITFIX)))
	      {   tol0 = ckt->CKTreltol * MAX(fabs(cdhat), fabs(Idtot))
		       + ckt->CKTabstol;
                  tol1 = ckt->CKTreltol * MAX(fabs(cseshat), fabs(Isestot))
                       + ckt->CKTabstol;
                  tol2 = ckt->CKTreltol * MAX(fabs(cdedhat), fabs(Idedtot))
                       + ckt->CKTabstol;
                  tol3 = ckt->CKTreltol * MAX(fabs(cgshat), fabs(Igstot))
                       + ckt->CKTabstol;
                  tol4 = ckt->CKTreltol * MAX(fabs(cgdhat), fabs(Igdtot))
                       + ckt->CKTabstol;
                  tol5 = ckt->CKTreltol * MAX(fabs(cgbhat), fabs(Igbtot))
                       + ckt->CKTabstol;

                  if ((fabs(cdhat - Idtot) >= tol0) || (fabs(cseshat - Isestot) >= tol1)
                      || (fabs(cdedhat - Idedtot) >= tol2))
		  {   return 1;
                  } 

                  if ((fabs(cgshat - Igstot) >= tol3) || (fabs(cgdhat - Igdtot) >= tol4)
                      || (fabs(cgbhat - Igbtot) >= tol5))
                  {   return 1;
                  }

                  Ibtot = here->BSIM4v5cbs + here->BSIM4v5cbd
			- here->BSIM4v5Igidl - here->BSIM4v5Igisl - here->BSIM4v5csub;
                  if (here->BSIM4v5mode >= 0)
                  {   cbhat = Ibtot + here->BSIM4v5gbd * delvbd_jct
                            + here->BSIM4v5gbs * delvbs_jct - (here->BSIM4v5gbbs + here->BSIM4v5ggidlb)
                            * delvbs - (here->BSIM4v5gbgs + here->BSIM4v5ggidlg) * delvgs
                            - (here->BSIM4v5gbds + here->BSIM4v5ggidld) * delvds
			    - here->BSIM4v5ggislg * delvgd - here->BSIM4v5ggislb* delvbd + here->BSIM4v5ggisls * delvds ;
		  }
		  else
		  {   cbhat = Ibtot + here->BSIM4v5gbs * delvbs_jct + here->BSIM4v5gbd 
                         * delvbd_jct - (here->BSIM4v5gbbs + here->BSIM4v5ggislb) * delvbd
                         - (here->BSIM4v5gbgs + here->BSIM4v5ggislg) * delvgd
			 + (here->BSIM4v5gbds + here->BSIM4v5ggisld - here->BSIM4v5ggidls) * delvds
			 - here->BSIM4v5ggidlg * delvgs - here->BSIM4v5ggidlb * delvbs; 
		  }
                  tol6 = ckt->CKTreltol * MAX(fabs(cbhat), 
			fabs(Ibtot)) + ckt->CKTabstol;
                  if (fabs(cbhat - Ibtot) > tol6) 
		  {   return 1;
                  }
              }
    return 0;
}

struct BSIM4v5ConvJob { BSIM4v5instance **inst; CKTcircuit *ckt; int n, T; int bad[64]; };

static int
BSIM4v5ConvItem(int t, void *arg)
{
    struct BSIM4v5ConvJob *j = (struct BSIM4v5ConvJob *) arg;
    int lo = (int)((long) j->n * t / j->T), hi = (int)((long) j->n * (t + 1) / j->T), i;
    for (i = lo; i < hi; i++)
        if (BSIM4v5convTestOne(j->inst[i], j->ckt)) { j->bad[t] = 1; return 0; }
    j->bad[t] = 0;
    return 0;
}

int
BSIM4v5convTest(
GENmodel *inModel,
CKTcircuit *ckt)
{
BSIM4v5model *model = (BSIM4v5model*)inModel;
BSIM4v5instance *here;
#ifdef USE_OMP
    {
        /* fork-lite: one range per pool thread, each stops at its first
           non-converged instance; the circuit flag is raised once, as before */
        int T = ngpool_threads();
        if (T > 1 && T <= 64 && model->BSIM4v5InstanceArray && model->BSIM4v5InstCount >= ckt->CKTompMinInst) {
            struct BSIM4v5ConvJob j;
            int t;
            j.inst = model->BSIM4v5InstanceArray; j.ckt = ckt; j.n = model->BSIM4v5InstCount; j.T = T;
            ngpool_run_chunk(T, BSIM4v5ConvItem, &j, 1);
            for (t = 0; t < T; t++)
                if (j.bad[t]) { ckt->CKTnoncon++; return(OK); }
            return(OK);
        }
    }
#endif
    for (; model != NULL; model = BSIM4v5nextModel(model))
    {    for (here = BSIM4v5instances(model); here != NULL ;
              here=BSIM4v5nextInstance(here))
         {
              if (BSIM4v5convTestOne(here, ckt))
              {   ckt->CKTnoncon++;
                  return(OK);
              }
         }
    }
    return(OK);
}
