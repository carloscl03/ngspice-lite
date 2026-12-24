/**********
 * fork-lite: latency of quiet BSIM4.5 devices (.options bypass=2).
 *
 * In mixed signal circuits most transistors sit in gates that do not
 * switch: their terminal voltages move by microvolts or less from one time
 * point to the next, and evaluating the model again returns the same
 * currents, charges and derivatives.
 *
 * Every full evaluation at voltages v0 defines a linear model of the device
 *
 *     i(v) = i(v0) + G (v - v0),      q(v) = q(v0) + C (v - v0)
 *
 * As long as no controlling voltage is further than bypvtol from v0, that
 * model replaces the evaluation.  The device equations are exponentials with
 * the thermal voltage as their steepest scale, so the relative error of a
 * current is about (dv / vt)^2 / 2: below 1e-5 for the 0.1 mV of
 * the default reltol.  bypvtol goes with the square root of reltol, so that
 * a tighter tolerance reduces this error too.
 *
 * Differences with the classic bypass (bypass=1), which keeps the values of
 * the last evaluation while the voltages move less than reltol * v + vntol:
 *  - the charge follows the voltage, q(v0) + C (v - v0), so what a slow ramp
 *    puts on the device is not lost from one time point to the next;
 *  - v0 is the point of the last evaluation, not the last iterate: a slow
 *    ramp cannot drift away from it in small steps;
 *  - it also applies to the first iteration of a time point and across
 *    changes of the time step.
 *
 * The matrix entries are kept as G + ag0 C, merged by matrix position, so a
 * latent device costs one multiply-add per entry whatever the step size.
 * A device that was evaluated is stamped from its new linear model by the
 * same code: until its next evaluation it adds the same bits, in the same
 * place of the sums, and KLU only recomputes the columns of the devices that
 * were evaluated (Common->partial in klu_refactor.c).
 **********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "bsim4v5def.h"
#include "ngspice/trandefs.h"
#include "ngspice/sperror.h"
#include "ngspice/devdefs.h"
#include "ngspice/suffix.h"

#ifdef USE_OMP
#include <stddef.h>
#include "b4v5lat.h"

#define LAT_NENT 48             /* distinct matrix entries of one device */
#define LAT_NMAP 79
#define LAT_NV 9                /* controlling voltages */
#define LAT_NQ 5                /* integrated charges */
#define LAT_NR 9                /* right hand side rows */

enum { V_DS, V_GS, V_BS, V_GES, V_GMS, V_DBS, V_SBS, V_SES, V_DES };
enum { Q_B, Q_G, Q_D, Q_BS, Q_BD };
enum { R_DP, R_GP, R_BP, R_SP, R_DB, R_SB, R_GE, R_D, R_S };

enum { LC_ALL, LC_RG0, LC_RG1, LC_RG2, LC_RDS, LC_BODY };

/* the matrix entries of BSIM4v5StampRange: condition, pointer, value, sign */
#define LM(c, p, v, s) { c, s, offsetof(BSIM4v5instance, p), offsetof(struct BSIM4v5StampVals, v) }
static const struct { int cond, sign; size_t ptr, val; } lat_map[LAT_NMAP] = {
    LM(LC_RG1, BSIM4v5GEgePtrRed, BSIM4v5_1, +1),
    LM(LC_RG1, BSIM4v5GPgePtrRed, BSIM4v5_2, -1),
    LM(LC_RG1, BSIM4v5GEgpPtrRed, BSIM4v5_3, -1),
    LM(LC_RG1, BSIM4v5GPgpPtrRed, BSIM4v5_4, +1),
    LM(LC_RG1, BSIM4v5GPdpPtrRed, BSIM4v5_5, +1),
    LM(LC_RG1, BSIM4v5GPspPtrRed, BSIM4v5_6, +1),
    LM(LC_RG1, BSIM4v5GPbpPtrRed, BSIM4v5_7, +1),
    LM(LC_RG2, BSIM4v5GEgePtrRed, BSIM4v5_8, +1),
    LM(LC_RG2, BSIM4v5GEgpPtrRed, BSIM4v5_9, +1),
    LM(LC_RG2, BSIM4v5GEdpPtrRed, BSIM4v5_10, +1),
    LM(LC_RG2, BSIM4v5GEspPtrRed, BSIM4v5_11, +1),
    LM(LC_RG2, BSIM4v5GEbpPtrRed, BSIM4v5_12, +1),
    LM(LC_RG2, BSIM4v5GPgePtrRed, BSIM4v5_13, -1),
    LM(LC_RG2, BSIM4v5GPgpPtrRed, BSIM4v5_14, +1),
    LM(LC_RG2, BSIM4v5GPdpPtrRed, BSIM4v5_15, +1),
    LM(LC_RG2, BSIM4v5GPspPtrRed, BSIM4v5_16, +1),
    LM(LC_RG2, BSIM4v5GPbpPtrRed, BSIM4v5_17, +1),
    LM(LC_RG0, BSIM4v5GPgpPtrRed, BSIM4v5_34, +1),
    LM(LC_RG0, BSIM4v5GPdpPtrRed, BSIM4v5_35, +1),
    LM(LC_RG0, BSIM4v5GPspPtrRed, BSIM4v5_36, +1),
    LM(LC_RG0, BSIM4v5GPbpPtrRed, BSIM4v5_37, +1),
    LM(LC_RDS, BSIM4v5DgpPtrRed, BSIM4v5_38, +1),
    LM(LC_RDS, BSIM4v5DspPtrRed, BSIM4v5_39, +1),
    LM(LC_RDS, BSIM4v5DbpPtrRed, BSIM4v5_40, +1),
    LM(LC_RDS, BSIM4v5SdpPtrRed, BSIM4v5_41, +1),
    LM(LC_RDS, BSIM4v5SgpPtrRed, BSIM4v5_42, +1),
    LM(LC_RDS, BSIM4v5SbpPtrRed, BSIM4v5_43, +1),
    LM(LC_ALL, BSIM4v5DPdpPtrRed, BSIM4v5_44, +1),
    LM(LC_ALL, BSIM4v5DPdPtrRed, BSIM4v5_45, -1),
    LM(LC_ALL, BSIM4v5DPgpPtrRed, BSIM4v5_46, +1),
    LM(LC_ALL, BSIM4v5DPspPtrRed, BSIM4v5_47, -1),
    LM(LC_ALL, BSIM4v5DPbpPtrRed, BSIM4v5_48, -1),
    LM(LC_ALL, BSIM4v5DdpPtrRed, BSIM4v5_49, -1),
    LM(LC_ALL, BSIM4v5DdPtrRed, BSIM4v5_50, +1),
    LM(LC_ALL, BSIM4v5SPdpPtrRed, BSIM4v5_51, -1),
    LM(LC_ALL, BSIM4v5SPgpPtrRed, BSIM4v5_52, +1),
    LM(LC_ALL, BSIM4v5SPspPtrRed, BSIM4v5_53, +1),
    LM(LC_ALL, BSIM4v5SPsPtrRed, BSIM4v5_54, -1),
    LM(LC_ALL, BSIM4v5SPbpPtrRed, BSIM4v5_55, -1),
    LM(LC_ALL, BSIM4v5SspPtrRed, BSIM4v5_56, -1),
    LM(LC_ALL, BSIM4v5SsPtrRed, BSIM4v5_57, +1),
    LM(LC_ALL, BSIM4v5BPdpPtrRed, BSIM4v5_58, +1),
    LM(LC_ALL, BSIM4v5BPgpPtrRed, BSIM4v5_59, +1),
    LM(LC_ALL, BSIM4v5BPspPtrRed, BSIM4v5_60, +1),
    LM(LC_ALL, BSIM4v5BPbpPtrRed, BSIM4v5_61, +1),
    LM(LC_ALL, BSIM4v5DPdpPtrRed, BSIM4v5_62, +1),
    LM(LC_ALL, BSIM4v5DPgpPtrRed, BSIM4v5_63, +1),
    LM(LC_ALL, BSIM4v5DPspPtrRed, BSIM4v5_64, -1),
    LM(LC_ALL, BSIM4v5DPbpPtrRed, BSIM4v5_65, +1),
    LM(LC_ALL, BSIM4v5BPdpPtrRed, BSIM4v5_66, -1),
    LM(LC_ALL, BSIM4v5BPgpPtrRed, BSIM4v5_67, -1),
    LM(LC_ALL, BSIM4v5BPspPtrRed, BSIM4v5_68, +1),
    LM(LC_ALL, BSIM4v5BPbpPtrRed, BSIM4v5_69, -1),
    LM(LC_ALL, BSIM4v5SPdpPtrRed, BSIM4v5_70, -1),
    LM(LC_ALL, BSIM4v5SPgpPtrRed, BSIM4v5_71, +1),
    LM(LC_ALL, BSIM4v5SPspPtrRed, BSIM4v5_72, +1),
    LM(LC_ALL, BSIM4v5SPbpPtrRed, BSIM4v5_73, +1),
    LM(LC_ALL, BSIM4v5BPdpPtrRed, BSIM4v5_74, +1),
    LM(LC_ALL, BSIM4v5BPgpPtrRed, BSIM4v5_75, -1),
    LM(LC_ALL, BSIM4v5BPspPtrRed, BSIM4v5_76, -1),
    LM(LC_ALL, BSIM4v5BPbpPtrRed, BSIM4v5_77, -1),
    LM(LC_BODY, BSIM4v5DPdbPtrRed, BSIM4v5_78, +1),
    LM(LC_BODY, BSIM4v5SPsbPtrRed, BSIM4v5_79, -1),
    LM(LC_BODY, BSIM4v5DBdpPtrRed, BSIM4v5_80, +1),
    LM(LC_BODY, BSIM4v5DBdbPtrRed, BSIM4v5_81, +1),
    LM(LC_BODY, BSIM4v5DBbpPtrRed, BSIM4v5_82, -1),
    LM(LC_BODY, BSIM4v5DBbPtrRed, BSIM4v5_83, -1),
    LM(LC_BODY, BSIM4v5BPdbPtrRed, BSIM4v5_84, -1),
    LM(LC_BODY, BSIM4v5BPbPtrRed, BSIM4v5_85, -1),
    LM(LC_BODY, BSIM4v5BPsbPtrRed, BSIM4v5_86, -1),
    LM(LC_BODY, BSIM4v5BPbpPtrRed, BSIM4v5_87, +1),
    LM(LC_BODY, BSIM4v5SBspPtrRed, BSIM4v5_88, +1),
    LM(LC_BODY, BSIM4v5SBbpPtrRed, BSIM4v5_89, -1),
    LM(LC_BODY, BSIM4v5SBbPtrRed, BSIM4v5_90, -1),
    LM(LC_BODY, BSIM4v5SBsbPtrRed, BSIM4v5_91, +1),
    LM(LC_BODY, BSIM4v5BdbPtrRed, BSIM4v5_92, -1),
    LM(LC_BODY, BSIM4v5BbpPtrRed, BSIM4v5_93, -1),
    LM(LC_BODY, BSIM4v5BsbPtrRed, BSIM4v5_94, -1),
    LM(LC_BODY, BSIM4v5BbPtrRed, BSIM4v5_95, +1),
};
#undef LM

enum { N_D, N_G, N_S, N_B, N_DB, N_SB, N_GE, N_GM, N_DX, N_SX };

/* everything a latent device needs, in the order it is read: the instance
   (over 4 KB) is not touched */
struct BSIM4v5Lat {
    signed char ok;             /* v0 and q0 hold a full evaluation */
    signed char split;          /* G, C, R0, R1, cq are built for it */
    signed char state;          /* 0: not classified, 1: eligible, -1: not */
    signed char nq;             /* 5 with the body network, 3 without */
    signed char cbody, cgate2, crds;    /* which voltages control the device */
    int n;                      /* entries used in e */
    int states;                 /* first state of the device */
    int node[10];
    double type;
    double mt;                  /* multiplier times type */
    double v0[LAT_NV];
    double q0[LAT_NQ];
    double cq[11];              /* capacitance rows of the charges */
    double R0[LAT_NR], R1[LAT_NR];
    struct { double G, C, *p; } e[LAT_NENT];
    unsigned char pos[LAT_NMAP];        /* map entry -> merged entry */
};

static struct {
    struct BSIM4v5Lat *a;
    int n;
    BSIM4v5instance **key;
    int query;                  /* devices marked since the last load */
    int marked;                 /* some device is marked */
} lat;

/* the matrix pointers changed: forget everything */
void
BSIM4v5LatInvalidate(void)
{
    int i;
    for (i = 0; i < lat.n; i++) {
        lat.a[i].ok = 0;
        lat.a[i].state = 0;
    }
    lat.key = NULL;
}

/* the parameters changed: the linear models are stale, the pointers are not */
void
BSIM4v5LatReset(void)
{
    int i;
    for (i = 0; i < lat.n; i++)
        lat.a[i].ok = 0;
}

void
BSIM4v5LatPrepare(BSIM4v5instance **inst, int n)
{
    int i;

    if (lat.key == inst && lat.n == n) {
        if (lat.query)
            for (i = 0; i < n; i++)
                if (inst[i]->BSIM4v5latQuery) {
                    lat.a[i].state = -1;
                    lat.a[i].ok = 0;
                }
        lat.query = 0;
        return;
    }
    lat.query = 0;
    if (lat.n != n) {
        FREE(lat.a);
        lat.a = TMALLOC(struct BSIM4v5Lat, n);
        lat.n = n;
    } else
        memset(lat.a, 0, (size_t) n * sizeof(struct BSIM4v5Lat));
    lat.key = inst;
}

/* Called when an operating value of the device is read, by a saved @m1[id]
   for example.  Those values are the ones of the last evaluation: a latent
   device would show them frozen between evaluations.  From here on the device
   is evaluated in every iteration of the transient. */
void
BSIM4v5LatQuery(BSIM4v5instance *here, const CKTcircuit *ckt)
{
    if (here->BSIM4v5latQuery || !(ckt->CKTmode & MODETRAN))
        return;
    here->BSIM4v5latQuery = 1;
    lat.query = lat.marked = 1;
}

/* a new analysis: forget which devices were read in the last one */
void
BSIM4v5LatForget(BSIM4v5instance **inst, int n)
{
    int i;
    if (!lat.marked)
        return;
    for (i = 0; i < n; i++)
        inst[i]->BSIM4v5latQuery = 0;
    lat.query = lat.marked = 0;
    lat.key = NULL;
}

static int
lat_cond(const BSIM4v5instance *here, int cond)
{
    switch (cond) {
    case LC_ALL:  return 1;
    case LC_RG0:  return here->BSIM4v5rgateMod == 0;
    case LC_RG1:  return here->BSIM4v5rgateMod == 1;
    case LC_RG2:  return here->BSIM4v5rgateMod == 2;
    case LC_RDS:  return BSIM4v5modPtr(here)->BSIM4v5rdsMod != 0;
    case LC_BODY: return here->BSIM4v5rbodyMod != 0;
    }
    return 0;
}

/* once per device: eligibility and the merged list of matrix entries */
static void
lat_classify(BSIM4v5instance *here, struct BSIM4v5Lat *L)
{
    int k, j;

    L->state = -1;
    if (here->BSIM4v5latQuery || here->BSIM4v5trnqsMod ||
        here->BSIM4v5rgateMod < 0 || here->BSIM4v5rgateMod > 2)
        return;
    L->n = 0;
    for (k = 0; k < LAT_NMAP; k++) {
        double *p;
        if (!lat_cond(here, lat_map[k].cond)) {
            L->pos[k] = 255;
            continue;
        }
        p = *(double **)((char *) here + lat_map[k].ptr);
        for (j = 0; j < L->n; j++)
            if (L->e[j].p == p)
                break;
        if (j == L->n) {
            if (j == LAT_NENT)
                return;
            L->e[L->n++].p = p;
        }
        L->pos[k] = (unsigned char) j;
    }
    L->type = BSIM4v5modPtr(here)->BSIM4v5type;
    L->mt = here->BSIM4v5m * L->type;
    L->cbody = here->BSIM4v5rbodyMod != 0;
    L->cgate2 = here->BSIM4v5rgateMod == 2;
    L->crds = BSIM4v5modPtr(here)->BSIM4v5rdsMod != 0;
    L->nq = L->cbody ? 5 : 3;
    L->states = here->BSIM4v5states;
    L->node[N_D] = here->BSIM4v5dNodePrime;
    L->node[N_G] = here->BSIM4v5gNodePrime;
    L->node[N_S] = here->BSIM4v5sNodePrime;
    L->node[N_B] = here->BSIM4v5bNodePrime;
    L->node[N_DB] = here->BSIM4v5dbNode;
    L->node[N_SB] = here->BSIM4v5sbNode;
    L->node[N_GE] = here->BSIM4v5gNodeExt;
    L->node[N_GM] = here->BSIM4v5gNodeMid;
    L->node[N_DX] = here->BSIM4v5dNode;
    L->node[N_SX] = here->BSIM4v5sNode;
    L->state = 1;
}

/* Split the stamps of the last evaluation in G + ag0 C and the right hand
   side in R0 + ag0 R1.  The stamp section of the load is linear in ag0; it
   is run for ag0 = 0 and for a value that makes ag0 C comparable to G. */
#define LAT_AG 1e12
static void
lat_split(BSIM4v5instance *here, CKTcircuit *ckt, struct BSIM4v5Lat *L)
{
    struct BSIM4v5StampVals a, b;
    struct BSIM4v5Split s;
    int k;

    s.v0 = L->v0;
    s.cq = L->cq;
    s.ag0 = 0;
    BSIM4v5LoadOMP(here, ckt, &a, &s);
    s.ag0 = LAT_AG;
    BSIM4v5LoadOMP(here, ckt, &b, &s);
    for (k = 0; k < 11; k++)
        L->cq[k] /= LAT_AG;
    for (k = 0; k < L->n; k++)
        L->e[k].G = L->e[k].C = 0;
    for (k = 0; k < LAT_NMAP; k++)
        if (L->pos[k] != 255) {
            double va = *(double *)((char *) &a + lat_map[k].val);
            double vb = *(double *)((char *) &b + lat_map[k].val);
            L->e[L->pos[k]].G += lat_map[k].sign * va;
            L->e[L->pos[k]].C += lat_map[k].sign * ((vb - va) / LAT_AG);
        }
#define LR(r, s, f) do { L->R0[r] = s a.f; L->R1[r] = s ((b.f - a.f) / LAT_AG); } while (0)
    LR(R_DP, +, BSIM4v5rhsdPrime);
    LR(R_GP, -, BSIM4v5rhsgPrime);
    LR(R_BP, +, BSIM4v5rhsbPrime);
    LR(R_SP, +, BSIM4v5rhssPrime);
    if (L->cbody) {
        LR(R_DB, -, BSIM4v5rhsdb);
        LR(R_SB, -, BSIM4v5rhssb);
    }
    if (L->cgate2)
        LR(R_GE, -, BSIM4v5rhsgExt);
    if (L->crds) {
        LR(R_D, -, BSIM4v5rhsd);
        LR(R_S, +, BSIM4v5rhss);
    }
#undef LR
    L->split = 1;
}

/* the part of NIintegrate that does not depend on the new charge */
struct lat_hist {
    int n;
    double a[8];
    const double *s[8];
    double ag0, xf;
    int pred;
};

static int
lat_hist_prep(struct lat_hist *h, const CKTcircuit *ckt)
{
    int k;
    h->ag0 = ckt->CKTag[0];
    h->n = 0;
    if (ckt->CKTintegrateMethod == TRAPEZOIDAL && ckt->CKTorder == 2) {
        h->n = -2;
        h->a[0] = -ckt->CKTag[0];
        h->a[1] = -ckt->CKTag[1];
        h->s[0] = ckt->CKTstate1;
    } else if (ckt->CKTorder >= 1 && ckt->CKTorder <= 6) {
        for (k = 1; k <= ckt->CKTorder; k++) {
            h->a[h->n] = ckt->CKTag[k];
            h->s[h->n++] = ckt->CKTstates[k];
        }
    } else
        return 0;
    h->pred = (ckt->CKTmode & MODEINITPRED) != 0;
    h->xf = h->pred ? ckt->CKTdelta / ckt->CKTdeltaOld[1] : 0;
    return 1;
}

static inline double
lat_hist_one(const struct lat_hist *h, int q)
{
    double r;
    int k;
    if (h->n == -2)
        return h->a[0] * h->s[0][q] + h->a[1] * h->s[0][q + 1];
    r = h->a[0] * h->s[0][q];
    for (k = 1; k < h->n; k++)
        r += h->a[k] * h->s[k][q];
    return r;
}

/* 1: the device was stamped with its linear model, 0: evaluate it.
   fresh: it was evaluated just now, at the voltages in the state vector */
static inline int
lat_try(BSIM4v5instance *here, struct BSIM4v5Lat *L, CKTcircuit *ckt,
        const struct lat_hist *h, double *rhs, int fresh)
{
    static const int voff[LAT_NV] = { 3, 2, 1, 7, 8, 4, 6, 9, 10 };
    double *s0 = ckt->CKTstate0 + L->states;
    const double tol = ckt->CKTlatVtol, ag0 = h->ag0;
    const int *nd = L->node;
    double v[LAT_NV], cq[LAT_NQ], q[LAT_NQ], d[LAT_NV];
    double dvgb, dvbd, dvbs, djs, djd;
    int k, n;

    if (fresh) {
        for (k = 0; k < LAT_NV; k++)
            v[k] = L->v0[k];
    } else
#ifndef PREDICTOR
    if (h->pred) {
        const double *s1 = ckt->CKTstate1 + L->states;
        const double *s2 = ckt->CKTstate2 + L->states;
        for (k = 0; k < LAT_NV; k++)
            v[k] = (1.0 + h->xf) * s1[voff[k]] - h->xf * s2[voff[k]];
    } else
#endif
    {
        const double *x = ckt->CKTrhsOld;
        double vs = x[nd[N_S]], t = L->type;
        v[V_DS] = t * (x[nd[N_D]] - vs);
        v[V_GS] = t * (x[nd[N_G]] - vs);
        v[V_BS] = t * (x[nd[N_B]] - vs);
        v[V_GES] = t * (x[nd[N_GE]] - vs);
        v[V_GMS] = t * (x[nd[N_GM]] - vs);
        v[V_DBS] = t * (x[nd[N_DB]] - vs);
        v[V_SBS] = t * (x[nd[N_SB]] - vs);
        v[V_SES] = t * (x[nd[N_SX]] - vs);
        v[V_DES] = t * (x[nd[N_DX]] - vs);
    }
    for (k = 0; k < LAT_NV; k++)
        d[k] = v[k] - L->v0[k];
    /* written so that a NaN fails */
    if (!(fabs(d[V_DS]) <= tol && fabs(d[V_GS]) <= tol && fabs(d[V_BS]) <= tol))
        return 0;
    if (L->cbody && !(fabs(d[V_DBS]) <= tol && fabs(d[V_SBS]) <= tol))
        return 0;
    if (L->cgate2 && !(fabs(d[V_GES]) <= tol))
        return 0;
    if (L->crds && !(fabs(d[V_SES]) <= tol && fabs(d[V_DES]) <= tol))
        return 0;

    if (!L->split)
        lat_split(here, ckt, L);

    /* matrix */
    n = L->n;
    for (k = 0; k < n; k++)
        *L->e[k].p += L->e[k].G + ag0 * L->e[k].C;

    /* charges at v and their currents, linear part included */
    dvgb = d[V_GS] - d[V_BS];
    dvbd = d[V_BS] - d[V_DS];
    dvbs = d[V_BS];
    djs = L->cbody ? d[V_SBS] : dvbs;
    djd = L->cbody ? d[V_DBS] - d[V_DS] : dvbd;
    q[Q_G] = L->q0[Q_G] + L->cq[0] * dvgb + L->cq[1] * dvbd + L->cq[2] * dvbs;
    q[Q_D] = L->q0[Q_D] + L->cq[3] * dvgb + L->cq[4] * dvbd + L->cq[5] * dvbs + L->cq[6] * djd;
    q[Q_B] = L->q0[Q_B] + L->cq[7] * dvgb + L->cq[8] * dvbd + L->cq[9] * dvbs;
    {
        static const int qoff[LAT_NQ] = { 11, 13, 15, 19, 21 };
        int s = L->states;
        q[Q_BS] = L->q0[Q_BS];
        q[Q_BD] = L->q0[Q_BD];
        if (L->cbody) {
            q[Q_BS] += L->cq[10] * djs;
            q[Q_BD] -= L->cq[6] * djd;
        }
        for (k = 0; k < L->nq; k++) {
            double hq = lat_hist_one(h, s + qoff[k]);
            /* the stamp is linear around v0, the state is at v */
            cq[k] = hq + ag0 * L->q0[k];
            s0[qoff[k]] = q[k];
            s0[qoff[k] + 1] = hq + ag0 * q[k];
        }
        for (; k < LAT_NQ; k++) {
            s0[qoff[k]] = q[k];
            cq[k] = 0;
        }
    }

    /* right hand side */
#define LRHS(node, r, i) rhs[node] += L->R0[r] + ag0 * L->R1[r] + L->mt * (i)
    LRHS(nd[N_D], R_DP, -cq[Q_D]);
    LRHS(nd[N_G], R_GP, -cq[Q_G]);
    LRHS(nd[N_B], R_BP, -cq[Q_B]);
    LRHS(nd[N_S], R_SP, cq[Q_G] + cq[Q_B] + cq[Q_D] + cq[Q_BS] + cq[Q_BD]);
    if (L->cbody) {
        LRHS(nd[N_DB], R_DB, -cq[Q_BD]);
        LRHS(nd[N_SB], R_SB, -cq[Q_BS]);
    }
#undef LRHS
    if (L->cgate2)
        rhs[nd[N_GE]] += L->R0[R_GE] + ag0 * L->R1[R_GE];
    if (L->crds) {
        rhs[nd[N_DX]] += L->R0[R_D] + ag0 * L->R1[R_D];
        rhs[nd[N_SX]] += L->R0[R_S] + ag0 * L->R1[R_S];
    }

    if (fresh)
        return 1;
    /* the rest of the state vector */
    for (k = 0; k < LAT_NV; k++)
        s0[voff[k]] = v[k];
    s0[0] = v[V_BS] - v[V_DS];                  /* vbd */
    s0[5] = v[V_DBS] - v[V_DS];                 /* vdbd */
    s0[17] = s0[18] = 0;                        /* qgmid */
    s0[23] = s0[24] = s0[25] = s0[26] = 0;      /* charge deficit (nqs) */
    s0[27] = 0;
    s0[28] = -(q[Q_G] + q[Q_B] + q[Q_D] + (L->cbody ? q[Q_BS] + q[Q_BD] : 0));  /* qs */
    return 1;
}

/* the point of the evaluation just done becomes the linearisation point */
static void
lat_record(const BSIM4v5instance *here, struct BSIM4v5Lat *L, const CKTcircuit *ckt)
{
    static const int voff[LAT_NV] = { 3, 2, 1, 7, 8, 4, 6, 9, 10 };
    static const int qoff[LAT_NQ] = { 11, 13, 15, 19, 21 };
    const double *s0 = ckt->CKTstate0 + here->BSIM4v5states;
    int k;
    for (k = 0; k < LAT_NV; k++)
        L->v0[k] = s0[voff[k]];
    for (k = 0; k < LAT_NQ; k++)
        L->q0[k] = s0[qoff[k]];
    L->split = 0;
    L->ok = 1;
}

/* load the instances [lo, hi): the latent ones with their linear model, the
   others with a full evaluation; *full counts the latter */
int
BSIM4v5LatRange(BSIM4v5instance **inst, int lo, int hi, CKTcircuit *ckt,
                double *rhs, long *full)
{
    static __thread struct BSIM4v5StampVals sv[1];
    struct lat_hist h;
    int hok = !(ckt->CKTmode & MODEINITTRAN) &&
        (ckt->CKTmode & (MODEINITPRED | MODEINITFLOAT)) && lat_hist_prep(&h, ckt);
    BSIM4v5instance *sv_one[1];
    int i, err = 0;
    long nf = 0;

    for (i = lo; i < hi; i++) {
        BSIM4v5instance *here = inst[i];
        struct BSIM4v5Lat *L = &lat.a[i];
        int le;
        if (!L->state)
            lat_classify(here, L);
        if (hok && L->ok && lat_try(here, L, ckt, &h, rhs, 0))
            continue;
        L->ok = 0;
        nf++;
        le = BSIM4v5LoadOMP(here, ckt, sv, NULL);
        if (le) {
            err = le;
            continue;
        }
        if (L->state > 0) {
            lat_record(here, L, ckt);
            if (hok) {
                lat_try(here, L, ckt, &h, rhs, 1);
                continue;
            }
        }
        sv_one[0] = here;
        BSIM4v5StampRange(sv_one, 0, 1, rhs, sv);
    }
    *full = nf;
    return err;
}
#else
void BSIM4v5LatInvalidate(void) { }
void BSIM4v5LatReset(void) { }
#endif
