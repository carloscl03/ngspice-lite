/* ========================================================================== */
/* === KLU_refactor ========================================================= */
/* ========================================================================== */

/* Factor the matrix, after ordering and analyzing it with KLU_analyze, and
 * factoring it once with KLU_factor.  This routine cannot do any numerical
 * pivoting.  The pattern of the input matrix (Ap, Ai) must be identical to
 * the pattern given to KLU_factor.
 */

#include "klu_internal.h"
#include <stdlib.h>
#include <string.h>
#include "ngspice/ngpool.h"

#ifndef COMPLEX
/* fork-lite: parallel refactorisation of the largest BTF block.

   klu_refactor on a circuit matrix is memory-latency bound. Column k of the
   block depends only on the columns j < k with U(j,k) != 0. Cutting the
   dependency DAG at a level leaves a bottom part made of many independent
   components (subtrees of leaves and their first ancestors) and a top part,
   the long chain of heavy columns near the end of the block. The components
   are taken in the order of their first column and cut into consecutive
   slices of similar work; the pool threads take the slices in order and run
   the columns of a slice in ascending order, and the master then runs the
   top columns in ascending order. A slice walks the factors forward in
   memory and keeps each column next to the columns it reads, which a
   level-by-level schedule loses (it was 50% slower than the serial loop
   on one thread). The operations done
   for a column, and their order, are exactly those of the serial loop, so the
   factors are bit identical. The cut is chosen at build time by minimising
   (top work + makespan of the slices on T threads) / total work, counting the entries touched;
   the block runs in parallel when it has at least KLU_PAR_MINCOLS columns and
   that estimate is below KLU_PAR_MAXEST percent. At most KLU_PAR_MAXTHREADS
   pool threads take part, because the work is latency bound and SMT siblings
   slow it down. */

#define KLU_PAR_MINCOLS    4000
#define KLU_PAR_MAXEST     75
#define KLU_PAR_BINS       16         /* slices per thread */
#define KLU_PAR_MAXTHREADS 4

extern int klu_rf_factor_gen;

static struct {
    int valid, gen, T, enabled;
    void *numeric;
    Int block, k1, nk, offtotal, cut, nbins ;
    Int *order ;              /* bottom columns bin by bin, then the top columns */
    Int *bstart ;             /* nbins + 1: start of each slice in order; bstart [nbins] = first top column */
    Int *offrel ;
    Entry *X;                 /* T x nk */
    double est;
} ps;

struct rf_ctx {
    Int k1, nzoff, poff0;
    Int *Ap, *Ai, *Q, *Pinv, *Lip, *Llen, *Uip, *Ulen;
    Entry *Az, *Offx, *Udiag;
    double *Rs;
    Unit *LU;
    const unsigned char *dirty;     /* per column of the matrix, NULL = all */
};

static void ps_free(void)
{
    free(ps.order); free(ps.bstart); free(ps.offrel); free(ps.X);
    ps.order = NULL; ps.bstart = NULL; ps.offrel = NULL; ps.X = NULL;
    ps.valid = 0;
}

/* components of the columns with lev <= cut, taken in the order of their
   first column and cut into consecutive slices of about 1/nbins of the
   bottom work (a component is never split), so that a slice walks the
   factors forward in memory. cbin [root] = slice when cbin != NULL and
   *nslices = number of slices (at most 2 nbins + 1). The slices are handed
   out in order to the first free of T threads; returns the estimated time
   of that schedule plus the top columns, as a fraction of the serial work. */
static double
ps_cut(Int cut, Int nk, const Int *lev, const double *wk, double wtot,
       Unit *LU, Int *Uip, Int *Ulen, Int *uf, double *cw,
       int T, int nbins, Int *cbin, int *nslices)
{
    Int k, up, ulen, *Ui ;
    Entry *Ux ;
    double wb = 0, mk = 0, cur = 0, target, load [64] ;
    int ns = 0, t, m ;

    for (k = 0 ; k < nk ; k++) { uf [k] = k ; cw [k] = 0 ; }
    for (k = 0 ; k < nk ; k++)
    {
        if (lev [k] > cut) continue ;
        GET_POINTER (LU, Uip, Ulen, Ui, Ux, k, ulen) ;
        for (up = 0 ; up < ulen ; up++)
        {
            Int a = Ui [up], r = k ;
            while (uf [a] != a) { uf [a] = uf [uf [a]] ; a = uf [a] ; }
            while (uf [r] != r) { uf [r] = uf [uf [r]] ; r = uf [r] ; }
            if (a != r) uf [a] = r ;
        }
    }
    for (k = 0 ; k < nk ; k++)
    {
        Int r = k ;
        if (lev [k] > cut) continue ;
        while (uf [r] != r) r = uf [r] ;
        uf [k] = r ;
        cw [r] += wk [k] ;
        wb += wk [k] ;
    }
    target = wb / nbins ;
    for (t = 0 ; t < T ; t++) load [t] = 0 ;
    for (k = 0 ; k < nk ; k++)
    {
        Int r ;
        double w ;
        if (lev [k] > cut) continue ;
        r = uf [k] ;
        if (cw [r] < 0) continue ;          /* component already placed */
        w = cw [r] ;
        if (cur > 0 && cur + w > target)
        {
            for (m = 0, t = 1 ; t < T ; t++) if (load [t] < load [m]) m = t ;
            load [m] += cur ;
            ns++ ;
            cur = 0 ;
        }
        cur += w ;
        cw [r] = -1.0 ;
        if (cbin) cbin [r] = ns ;
    }
    if (cur > 0)
    {
        for (m = 0, t = 1 ; t < T ; t++) if (load [t] < load [m]) m = t ;
        load [m] += cur ;
        ns++ ;
    }
    for (t = 0 ; t < T ; t++) if (load [t] > mk) mk = load [t] ;
    if (nslices) *nslices = ns ;
    return wtot > 0 ? ((wtot - wb) + mk) / wtot : 1.0 ;
}

/* cut, bins, column order, off-diagonal offsets and workspaces for one block */
static int
ps_build(KLU_numeric *Numeric, Int block, Int k1, Int nk, Int *Ap, Int *Ai, Int *Q, Int *Pinv,
         Int nzoff, Int poff0, int T)
{
    static const Int cuts [] = { 1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 24, 32, 48, 64, 128, 256, 512 } ;
    Unit *LU = (Unit *) Numeric->LUbx [block] ;
    Int *Uip = Numeric->Uip + k1, *Ulen = Numeric->Ulen + k1 ;
    Int *Lip = Numeric->Lip + k1, *Llen = Numeric->Llen + k1 ;
    Int *lev = NULL, *uf = NULL, *cbin = NULL, *Ui, *Li, ulen, llen, up, k, p, nlev = 0, cum, ci, b, nbot ;
    Entry *Ux, *Lx ;
    double *wk = NULL, *cw = NULL, wtot = 0, best = 2.0 ;
    Int *fill = NULL ;
    int ns = 0 ;
    int nbins = T * KLU_PAR_BINS ;
    Int best_cut = 0 ;

    ps_free();
    ps.valid = 1 ; ps.gen = klu_rf_factor_gen ; ps.numeric = Numeric ; ps.T = T ;
    ps.block = block ; ps.k1 = k1 ; ps.nk = nk ; ps.enabled = 0 ;

    lev = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    uf = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    cbin = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    wk = (double *) malloc (sizeof (double) * (size_t) nk) ;
    cw = (double *) malloc (sizeof (double) * (size_t) nk) ;
    fill = (Int *) malloc (sizeof (Int) * ((size_t) 2 * (size_t) nbins + 2)) ;
    if (!lev || !uf || !cbin || !wk || !cw || !fill)
        goto done ;

    /* level of each column in the DAG, and the entries its update touches */
    for (k = 0 ; k < nk ; k++)
    {
        Int m = 0 ;
        double w ;
        GET_POINTER (LU, Uip, Ulen, Ui, Ux, k, ulen) ;
        w = (double) ulen ;
        for (up = 0 ; up < ulen ; up++)
        {
            if (lev [Ui [up]] > m) m = lev [Ui [up]] ;
            GET_POINTER (LU, Lip, Llen, Li, Lx, Ui [up], llen) ;
            w += (double) llen ;
        }
        lev [k] = m + 1 ;
        if (lev [k] > nlev) nlev = lev [k] ;
        GET_POINTER (LU, Lip, Llen, Li, Lx, k, llen) ;
        wk [k] = w + (double) llen + (double)(Ap [Q [k + k1] + 1] - Ap [Q [k + k1]]) ;
        wtot += wk [k] ;
    }

    for (ci = 0 ; ci < (Int) (sizeof cuts / sizeof cuts [0]) && cuts [ci] < nlev ; ci++)
    {
        double e = ps_cut (cuts [ci], nk, lev, wk, wtot, LU, Uip, Ulen, uf, cw, T, T * KLU_PAR_BINS, NULL, NULL) ;
        if (e < best) { best = e ; best_cut = cuts [ci] ; }
    }
    ps.est = best ;
    ps.cut = best_cut ;
    if (best_cut == 0 || 100.0 * best >= KLU_PAR_MAXEST)
        goto done ;

    /* final slices, taken in order by the first free thread */
    ps_cut (best_cut, nk, lev, wk, wtot, LU, Uip, Ulen, uf, cw, T, nbins, cbin, &ns) ;
    ps.bstart = (Int *) calloc ((size_t) ns + 2, sizeof (Int)) ;
    ps.order = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    ps.offrel = (Int *) malloc (sizeof (Int) * ((size_t) nk + 1)) ;
    ps.X = (Entry *) calloc ((size_t) T * (size_t) nk, sizeof (Entry)) ;
    if (!ps.bstart || !ps.order || !ps.offrel || !ps.X)
    {
        ps_free () ;
        ps.valid = 1 ;
        goto done ;
    }
    nbot = 0 ;
    for (k = 0 ; k < nk ; k++)
        if (lev [k] <= best_cut)
        {
            ps.bstart [cbin [uf [k]] + 1]++ ;
            nbot++ ;
        }
    for (b = 0 ; b < ns ; b++)
        ps.bstart [b + 1] += ps.bstart [b] ;
    /* ascending k inside a slice */
    for (b = 0 ; b < ns ; b++) fill [b] = ps.bstart [b] ;
    for (k = 0 ; k < nk ; k++)
        if (lev [k] <= best_cut)
        {
            b = cbin [uf [k]] ;
            ps.order [fill [b]++] = k ;
        }
    cum = nbot ;
    for (k = 0 ; k < nk ; k++)
        if (lev [k] > best_cut)
            ps.order [cum++] = k ;
    ps.nbins = ns ;

    /* off-diagonal entries of each column, counted as the serial loop does */
    cum = 0 ;
    for (k = 0 ; k < nk ; k++)
    {
        Int oldcol = Q [k + k1], pend = Ap [oldcol + 1] ;
        ps.offrel [k] = cum ;
        for (p = Ap [oldcol] ; p < pend ; p++)
            if (Pinv [Ai [p]] - k1 < 0 && poff0 + cum < nzoff)
                cum++ ;
    }
    ps.offrel [nk] = cum ;
    ps.offtotal = cum ;
    ps.enabled = 1 ;

done:
    free (lev) ; free (uf) ; free (cbin) ; free (wk) ; free (cw) ; free (fill) ;
    return ps.enabled ;
}

/* one column of the block, exactly as the serial loop; poff is the position
   of its first off-diagonal entry; returns k when the pivot is zero, -1
   otherwise */
static inline Int
rf_col(Int k, const struct rf_ctx *c, Entry *X, Int poff)
{
    Int k1 = c->k1, oldcol = c->Q [k + k1], pend = c->Ap [oldcol + 1] ;
    Int p, newrow, up, ulen, llen, j, i, *Ui, *Li ;
    Entry *Ux, *Lx, ujk, ukk ;
    Int sing = -1 ;

    if (c->Rs == NULL)
    {
        for (p = c->Ap [oldcol] ; p < pend ; p++)
        {
            newrow = c->Pinv [c->Ai [p]] - k1 ;
            if (newrow < 0 && poff < c->nzoff)
            {
                c->Offx [poff] = c->Az [p] ;
                poff++ ;
            }
            else
            {
                X [newrow] = c->Az [p] ;
            }
        }
    }
    else
    {
        for (p = c->Ap [oldcol] ; p < pend ; p++)
        {
            Int oldrow = c->Ai [p] ;
            newrow = c->Pinv [oldrow] - k1 ;
            if (newrow < 0 && poff < c->nzoff)
            {
                SCALE_DIV_ASSIGN (c->Offx [poff], c->Az [p], c->Rs [oldrow]) ;
                poff++ ;
            }
            else
            {
                SCALE_DIV_ASSIGN (X [newrow], c->Az [p], c->Rs [oldrow]) ;
            }
        }
    }
    GET_POINTER (c->LU, c->Uip, c->Ulen, Ui, Ux, k, ulen) ;
    for (up = 0 ; up < ulen ; up++)
    {
        j = Ui [up] ;
        ujk = X [j] ;
        CLEAR (X [j]) ;
        Ux [up] = ujk ;
        GET_POINTER (c->LU, c->Lip, c->Llen, Li, Lx, j, llen) ;
        for (p = 0 ; p < llen ; p++)
        {
            MULT_SUB (X [Li [p]], Lx [p], ujk) ;
        }
    }
    ukk = X [k] ;
    CLEAR (X [k]) ;
    if (IS_ZERO (ukk))
        sing = k ;
    c->Udiag [k + k1] = ukk ;
    GET_POINTER (c->LU, c->Lip, c->Llen, Li, Lx, k, llen) ;
    for (p = 0 ; p < llen ; p++)
    {
        i = Li [p] ;
        DIV (Lx [p], X [i], ukk) ;
        CLEAR (X [i]) ;
    }
    return sing ;
}

struct rf_job { const struct rf_ctx *c ; Int sing [64] ; } ;

/* one bin: its columns in ascending order, with the workspace of the thread */
static int
rf_item(int b, void *arg)
{
    struct rf_job *j = (struct rf_job *) arg ;
    int t = ngpool_tid () ;
    Entry *X = ps.X + (size_t) t * (size_t) ps.nk ;
    Int i, end = ps.bstart [b + 1] ;
    for (i = ps.bstart [b] ; i < end ; i++)
    {
        Int k = ps.order [i], r ;
        if (j->c->dirty && !j->c->dirty [k + j->c->k1])
            continue ;
        r = rf_col (k, j->c, X, j->c->poff0 + ps.offrel [k]) ;
        if (r >= 0 && (j->sing [t] < 0 || r < j->sing [t])) j->sing [t] = r ;
    }
    return 0 ;
}

/* returns 1 when done, 0 when the caller must fall back to the serial loop,
   -1 when singular and halt_if_singular */
static int
ps_run(const struct rf_ctx *c, KLU_common *Common, int T)
{
    Int first_sing = -1, i ;
    int t ;
    struct rf_job job ;
    job.c = c ;
    for (t = 0 ; t < T ; t++) job.sing [t] = -1 ;
    ngpool_run_n ((int) ps.nbins, rf_item, &job, 1, T) ;
    for (t = 0 ; t < T ; t++)
        if (job.sing [t] >= 0 && (first_sing < 0 || job.sing [t] < first_sing)) first_sing = job.sing [t] ;
    /* top columns on the master, ascending; with halt_if_singular stop where
       the serial loop would have stopped (the smallest singular column) */
    for (i = ps.bstart [ps.nbins] ; i < ps.nk ; i++)
    {
        Int k = ps.order [i], r ;
        if (first_sing >= 0 && Common->halt_if_singular && k > first_sing)
            break ;
        if (c->dirty && !c->dirty [k + c->k1])
            continue ;
        r = rf_col (k, c, ps.X, c->poff0 + ps.offrel [k]) ;
        if (r >= 0 && (first_sing < 0 || r < first_sing)) first_sing = r ;
    }
    if (first_sing >= 0)
    {
        Common->status = KLU_SINGULAR ;
        if (Common->numerical_rank == EMPTY)
        {
            Common->numerical_rank = first_sing + c->k1 ;
            Common->singular_col = c->Q [first_sing + c->k1] ;
        }
        if (Common->halt_if_singular)
            return -1 ;
    }
    return 1 ;
}

/* fork-lite: parallel triangular solves of the largest block.

   KLU_lsolve and KLU_usolve push each solved entry into the rows below
   (L) or above (U) it, so a row receives its updates in ascending (L) or
   descending (U) column order. Here every row pulls them instead, from a
   list of (column, position in LU) in that same order: s = X [i];
   s -= L(i,k) * X [k] ... X [i] = s, and for U the same followed by
   X [i] = s / Udiag [i]. The operations on each row, and their order, are
   those of the serial loops, so the solution is bit identical whatever the
   schedule. The schedule is the one of the refactorisation (ps): the bottom
   slices are independent for L when every bottom row only depends on
   columns of its own slice, and for U when it only depends on its own
   slice or on top columns, while top rows of U only depend on top columns;
   this is checked when the lists are built (per factorisation), and the
   serial solve is used otherwise. L: slices in parallel, then the top rows
   ascending on the master. U: the top rows descending on the master, then
   the slices in parallel. The lists hold the positions of the entries, so
   they stay valid across refactorisations. */

static struct {
    int valid, ok, gen ;
    void *numeric ;
    Int block, nk ;
    Int *lp, *lk, *lo ;       /* L rows: lp [nk+1], (column, offset) ascending column */
    Int *up, *uk, *uo ;       /* U rows: up [nk+1], (column, offset) descending column */
    unsigned char *top ;      /* nk: column (row) is in the top part */
    int upush ;               /* U can be pushed column by column (see sv_build) */
} sv ;

static void sv_free (void)
{
    free (sv.lp) ; free (sv.lk) ; free (sv.lo) ; free (sv.up) ; free (sv.uk) ; free (sv.uo) ; free (sv.top) ;
    memset (&sv, 0, sizeof sv) ;
}

static int
sv_build (KLU_numeric *Numeric, Int block, Int k1, Int nk)
{
    Unit *LU = (Unit *) Numeric->LUbx [block] ;
    Int *Lip = Numeric->Lip + k1, *Llen = Numeric->Llen + k1 ;
    Int *Uip = Numeric->Uip + k1, *Ulen = Numeric->Ulen + k1 ;
    Entry *base = (Entry *) LU, *Xx ;
    Int *Xi, *slice = NULL, *pos = NULL, *mb = NULL, *mt = NULL, k, p, len, b, i, bad = 0, mixed = 0 ;
    size_t nl = 0, nu = 0 ;

    sv_free () ;
    sv.valid = 1 ; sv.gen = klu_rf_factor_gen ; sv.numeric = Numeric ; sv.block = block ; sv.nk = nk ;
    if (!ps.enabled || ps.numeric != (void *) Numeric || ps.block != block || ps.nk != nk)
        return 0 ;

    slice = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    pos = (Int *) malloc (sizeof (Int) * ((size_t) nk + 1)) ;
    sv.lp = (Int *) calloc ((size_t) nk + 1, sizeof (Int)) ;
    sv.up = (Int *) calloc ((size_t) nk + 1, sizeof (Int)) ;
    sv.top = (unsigned char *) malloc ((size_t) nk) ;
    mb = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    mt = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    if (!slice || !pos || !sv.lp || !sv.up || !sv.top || !mb || !mt)
        goto fail ;
    for (k = 0 ; k < nk ; k++) slice [k] = -1 ;
    for (b = 0 ; b < ps.nbins ; b++)
        for (i = ps.bstart [b] ; i < ps.bstart [b + 1] ; i++)
            slice [ps.order [i]] = b ;
    for (k = 0 ; k < nk ; k++) { sv.top [k] = slice [k] < 0 ; mb [k] = -1 ; mt [k] = nk ; }

    /* row counts */
    for (k = 0 ; k < nk ; k++)
    {
        GET_POINTER (LU, Lip, Llen, Xi, Xx, k, len) ;
        for (p = 0 ; p < len ; p++) sv.lp [Xi [p] + 1]++ ;
        nl += (size_t) len ;
        GET_POINTER (LU, Uip, Ulen, Xi, Xx, k, len) ;
        for (p = 0 ; p < len ; p++) sv.up [Xi [p] + 1]++ ;
        nu += (size_t) len ;
        if ((size_t) (Xx + len - base) > (size_t) 0x7fffffff) goto fail ;
    }
    for (k = 0 ; k < nk ; k++) { sv.lp [k + 1] += sv.lp [k] ; sv.up [k + 1] += sv.up [k] ; }
    sv.lk = (Int *) malloc (sizeof (Int) * (nl ? nl : 1)) ;
    sv.lo = (Int *) malloc (sizeof (Int) * (nl ? nl : 1)) ;
    sv.uk = (Int *) malloc (sizeof (Int) * (nu ? nu : 1)) ;
    sv.uo = (Int *) malloc (sizeof (Int) * (nu ? nu : 1)) ;
    if (!sv.lk || !sv.lo || !sv.uk || !sv.uo)
        goto fail ;

    /* L rows, columns ascending; check that a bottom row only depends on its slice */
    for (k = 0 ; k <= nk ; k++) pos [k] = sv.lp [k] ;
    for (k = 0 ; k < nk ; k++)
    {
        GET_POINTER (LU, Lip, Llen, Xi, Xx, k, len) ;
        for (p = 0 ; p < len ; p++)
        {
            i = Xi [p] ;
            if (slice [i] >= 0 && slice [k] != slice [i]) bad++ ;
            sv.lk [pos [i]] = k ;
            sv.lo [pos [i]++] = (Int) (Xx + p - base) ;
        }
    }
    /* U rows, columns descending; a bottom row may depend on its slice or on
       the top, a top row only on the top */
    for (k = 0 ; k <= nk ; k++) pos [k] = sv.up [k] ;
    for (k = nk - 1 ; k >= 0 ; k--)
    {
        GET_POINTER (LU, Uip, Ulen, Xi, Xx, k, len) ;
        for (p = 0 ; p < len ; p++)
        {
            i = Xi [p] ;
            if (slice [k] >= 0 && slice [k] != slice [i]) bad++ ;
            if (slice [k] >= 0) { if (k > mb [i]) mb [i] = k ; } else if (k < mt [i]) mt [i] = k ;
            sv.uk [pos [i]] = k ;
            sv.uo [pos [i]++] = (Int) (Xx + p - base) ;
        }
    }
    for (i = 0 ; i < nk ; i++)
        if (!sv.top [i] && mb [i] > mt [i]) mixed++ ;
    sv.upush = (mixed == 0) ;
    free (slice) ; free (pos) ; free (mb) ; free (mt) ;
    sv.ok = (bad == 0) ;
    return sv.ok ;

fail:
    free (slice) ; free (pos) ; free (mb) ; free (mt) ;
    sv_free () ;
    sv.valid = 1 ; sv.gen = klu_rf_factor_gen ; sv.numeric = Numeric ; sv.block = block ; sv.nk = nk ;
    return 0 ;
}

struct sv_job { Entry *X ; const Entry *V ; Unit *LU ; Int *Lip, *Llen, *Uip, *Ulen ; } ;

static inline void
sv_lrow (Int i, Entry *X, const Entry *V)
{
    Entry s = X [i] ;
    Int e, end = sv.lp [i + 1] ;
    for (e = sv.lp [i] ; e < end ; e++)
        MULT_SUB (s, V [sv.lo [e]], X [sv.lk [e]]) ;
    X [i] = s ;
}

static inline void
sv_urow (Int i, Entry *X, const Entry *V, const Entry *Udiag)
{
    Entry s = X [i] ;
    Int e, end = sv.up [i + 1] ;
    for (e = sv.up [i] ; e < end ; e++)
        MULT_SUB (s, V [sv.uo [e]], X [sv.uk [e]]) ;
    DIV (X [i], s, Udiag [i]) ;
}

static const Entry *sv_udiag ;

/* column k of U pushed as in KLU_usolve: X [k] /= Udiag [k], then the
   rows above it */
static inline void
sv_ucol (Int k, const struct sv_job *j)
{
    Entry x, *X = j->X, *Ux ;
    Int *Ui, p, len ;
    GET_POINTER (j->LU, j->Uip, j->Ulen, Ui, Ux, k, len) ;
    DIV (x, X [k], sv_udiag [k]) ;
    X [k] = x ;
    for (p = 0 ; p < len ; p++)
        MULT_SUB (X [Ui [p]], Ux [p], x) ;
}

/* a slice of L, pushed as in KLU_lsolve but without the top rows, which
   are pulled afterwards */
static int
sv_litem (int b, void *arg)
{
    struct sv_job *j = (struct sv_job *) arg ;
    Entry x, *X = j->X, *Lx ;
    const unsigned char *top = sv.top ;
    Int idx, end = ps.bstart [b + 1], *Li, p, len, k, i ;
    for (idx = ps.bstart [b] ; idx < end ; idx++)
    {
        k = ps.order [idx] ;
        x = X [k] ;
        GET_POINTER (j->LU, j->Lip, j->Llen, Li, Lx, k, len) ;
        for (p = 0 ; p < len ; p++)
        {
            i = Li [p] ;
            if (!top [i])
                MULT_SUB (X [i], Lx [p], x) ;
        }
    }
    return 0 ;
}

static int
sv_uitem (int b, void *arg)
{
    struct sv_job *j = (struct sv_job *) arg ;
    Int i ;
    if (sv.upush)
        for (i = ps.bstart [b + 1] - 1 ; i >= ps.bstart [b] ; i--)
            sv_ucol (ps.order [i], j) ;
    else
        for (i = ps.bstart [b + 1] - 1 ; i >= ps.bstart [b] ; i--)
            sv_urow (ps.order [i], j->X, j->V, sv_udiag) ;
    return 0 ;
}

int klu_ps_solve (KLU_numeric *Numeric, Int block, Int k1, Int nk, Entry *X) ;

/* solve L U x = X for block `block' (X local to the block, one right-hand
   side); returns 1 when done, 0 when the caller must use the serial solve */
int
klu_ps_solve (KLU_numeric *Numeric, Int block, Int k1, Int nk, Entry *X)
{
    struct sv_job job ;
    Int i ;
    int T = ps.T ;

    if (nk < KLU_PAR_MINCOLS || T < 2 || !ps.valid || !ps.enabled || ps.numeric != (void *) Numeric ||
        ps.block != block || ps.nk != nk || ps.gen != klu_rf_factor_gen || ngpool_threads () < T)
        return 0 ;
    if (!sv.valid || sv.gen != klu_rf_factor_gen || sv.numeric != (void *) Numeric ||
        sv.block != block || sv.nk != nk)
        sv_build (Numeric, block, k1, nk) ;
    if (!sv.ok)
        return 0 ;

    job.X = X ;
    job.V = (const Entry *) Numeric->LUbx [block] ;
    job.LU = (Unit *) Numeric->LUbx [block] ;
    job.Lip = Numeric->Lip + k1 ; job.Llen = Numeric->Llen + k1 ;
    job.Uip = Numeric->Uip + k1 ; job.Ulen = Numeric->Ulen + k1 ;
    sv_udiag = ((const Entry *) Numeric->Udiag) + k1 ;

    /* L: slices, then the top rows ascending */
    ngpool_run_n ((int) ps.nbins, sv_litem, &job, 1, T) ;
    for (i = ps.bstart [ps.nbins] ; i < nk ; i++)
        sv_lrow (ps.order [i], X, job.V) ;
    /* U: the top columns (or rows) descending, then the slices */
    if (sv.upush)
        for (i = nk - 1 ; i >= ps.bstart [ps.nbins] ; i--)
            sv_ucol (ps.order [i], &job) ;
    else
        for (i = nk - 1 ; i >= ps.bstart [ps.nbins] ; i--)
            sv_urow (ps.order [i], X, job.V, sv_udiag) ;
    ngpool_run_n ((int) ps.nbins, sv_uitem, &job, 1, T) ;
    return 1 ;
}
#endif /* !COMPLEX */


/* ========================================================================== */
/* === KLU_refactor ========================================================= */
/* ========================================================================== */

#ifndef COMPLEX
/* dispatcher: 1 = block done in parallel (poff advanced), 0 = use the serial loop */
static int
klu_rf_par(KLU_numeric *Numeric, KLU_common *Common, Int block, Int k1, Int nk,
           Int *Ap, Int *Ai, Entry *Az, Int *Q, Int *Pinv, Int nzoff, Int *poff, Entry *Offx,
           double *Rs, Entry *Udiag, Int *Lip, Int *Llen, Int *Uip, Int *Ulen, Unit *LU,
           const unsigned char *dirty)
{
    int T = ngpool_threads () ;
    struct rf_ctx c ;
    int r ;

    if (T < 2 || T > 64 || nk < KLU_PAR_MINCOLS)
        return 0 ;
    if (T > KLU_PAR_MAXTHREADS)
        T = KLU_PAR_MAXTHREADS ;
    if (!ps.valid || ps.gen != klu_rf_factor_gen || ps.numeric != Numeric || ps.block != block ||
        ps.nk != nk || ps.T != T)
    {
        if (!ps_build (Numeric, block, k1, nk, Ap, Ai, Q, Pinv, nzoff, *poff, T))
            return 0 ;
    }
    if (!ps.enabled)
        return 0 ;
    c.k1 = k1 ; c.nzoff = nzoff ; c.poff0 = *poff ;
    c.Ap = Ap ; c.Ai = Ai ; c.Q = Q ; c.Pinv = Pinv ;
    c.Lip = Lip ; c.Llen = Llen ; c.Uip = Uip ; c.Ulen = Ulen ;
    c.Az = Az ; c.Offx = Offx ; c.Udiag = Udiag ; c.Rs = Rs ; c.LU = LU ;
    c.dirty = dirty ;
    r = ps_run (&c, Common, T) ;
    if (r == 0) return 0 ;
    *poff += ps.offtotal ;
    return 1 ;
}

/* fork-lite: row scale factors on the thread pool.

   KLU_scale walks A by columns and scatters a read-modify-write into Rs,
   which is a quarter of a refactorisation on a large circuit matrix. Here a
   row index of A (for each row, the positions of its entries in Ax, in
   ascending column order) is built once per pattern, and each thread then
   computes Rs for a range of rows. Every row sees its entries in the same
   order as in KLU_scale, so Rs is bit identical, including the NaN and
   empty-row cases. The pattern is checked when the index is built; it is
   rebuilt after every KLU_factor and when Ap, Ai or n change, and it is
   only built once the same matrix has been refactored twice in a row. */

#define KLU_SCALE_MINN     4000
#define KLU_SCALE_CHUNKS   8          /* row ranges per thread */

static struct {
    int valid, gen, seen_gen ;
    Int n, nz, *Ap, *Ai ;             /* key of the built index */
    Int seen_n, *seen_Ap, *seen_Ai ;  /* key of the last call */
    Int *Rp, *Rx ;                    /* row pointers (n+1), positions in Ax (nz) */
} sc ;

struct sc_job { const double *Ax ; double *Rs ; Int n, per ; Int scale ; } ;

static int
sc_item (int i, void *arg)
{
    const struct sc_job *j = (const struct sc_job *) arg ;
    const Int *Rp = sc.Rp, *Rx = sc.Rx ;
    const double *Ax = j->Ax ;
    Int row = (Int) i * j->per, hi = row + j->per, q ;
    if (hi > j->n) hi = j->n ;
    for ( ; row < hi ; row++)
    {
        double r = 0, a ;
        Int qend = Rp [row + 1] ;
        if (j->scale == 1)
            for (q = Rp [row] ; q < qend ; q++) { ABS (a, Ax [Rx [q]]) ; r += a ; }
        else
            for (q = Rp [row] ; q < qend ; q++) { ABS (a, Ax [Rx [q]]) ; r = MAX (r, a) ; }
        if (r == 0.0) r = 1.0 ;
        j->Rs [row] = r ;
    }
    return 0 ;
}

/* 1 = valid pattern, 0 = invalid (Common->status set), -1 = out of memory */
static int
sc_build (Int n, Int *Ap, Int *Ai, KLU_common *Common)
{
    Int col, p, row, nz, *Rp, *Rx ;
    sc.valid = 0 ;
    if (Ap [0] != 0 || Ap [n] < 0) { Common->status = KLU_INVALID ; return 0 ; }
    nz = Ap [n] ;
    Rp = (Int *) realloc (sc.Rp, (size_t) (n + 1) * sizeof (Int)) ;
    if (!Rp) return -1 ;
    sc.Rp = Rp ;
    Rx = (Int *) realloc (sc.Rx, (size_t) (nz > 0 ? nz : 1) * sizeof (Int)) ;
    if (!Rx) return -1 ;
    sc.Rx = Rx ;
    for (row = 0 ; row <= n ; row++) Rp [row] = 0 ;
    for (col = 0 ; col < n ; col++)
    {
        if (Ap [col] > Ap [col + 1]) { Common->status = KLU_INVALID ; return 0 ; }
        for (p = Ap [col] ; p < Ap [col + 1] ; p++)
        {
            row = Ai [p] ;
            if (row < 0 || row >= n) { Common->status = KLU_INVALID ; return 0 ; }
            Rp [row + 1]++ ;
        }
    }
    for (row = 0 ; row < n ; row++) Rp [row + 1] += Rp [row] ;
    /* fill in ascending column order; Rp [row] is used as the cursor and
       shifted back afterwards */
    for (col = 0 ; col < n ; col++)
        for (p = Ap [col] ; p < Ap [col + 1] ; p++)
            Rx [Rp [Ai [p]]++] = p ;
    for (row = n ; row > 0 ; row--) Rp [row] = Rp [row - 1] ;
    Rp [0] = 0 ;
    sc.valid = 1 ; sc.gen = klu_rf_factor_gen ;
    sc.n = n ; sc.nz = nz ; sc.Ap = Ap ; sc.Ai = Ai ;
    return 1 ;
}

/* 1 = Rs computed, 0 = invalid matrix, -1 = not handled (use KLU_scale) */
static int
klu_scale_par (Int scale, Int n, Int *Ap, Int *Ai, double *Ax, double *Rs, KLU_common *Common)
{
    int T = ngpool_threads (), r, items ;
    struct sc_job job ;
    int repeat ;

    if (scale < 1 || n < KLU_SCALE_MINN || T < 2 || Ap == NULL || Ai == NULL || Ax == NULL || Rs == NULL)
        return -1 ;
    if (T > KLU_PAR_MAXTHREADS)
        T = KLU_PAR_MAXTHREADS ;
    if (!sc.valid || sc.gen != klu_rf_factor_gen || sc.n != n || sc.Ap != Ap || sc.Ai != Ai ||
        sc.nz != Ap [n])
    {
        repeat = sc.seen_gen == klu_rf_factor_gen && sc.seen_n == n && sc.seen_Ap == Ap &&
                 sc.seen_Ai == Ai ;
        sc.seen_gen = klu_rf_factor_gen ; sc.seen_n = n ; sc.seen_Ap = Ap ; sc.seen_Ai = Ai ;
        if (!repeat)
            return -1 ;
        r = sc_build (n, Ap, Ai, Common) ;
        if (r <= 0)
            return r < 0 ? -1 : 0 ;
    }
    Common->status = KLU_OK ;
    job.Ax = Ax ; job.Rs = Rs ; job.n = n ; job.scale = scale ;
    items = T * KLU_SCALE_CHUNKS ;
    job.per = (n + items - 1) / items ;
    items = (int) ((n + job.per - 1) / job.per) ;
    ngpool_run_n (items, sc_item, &job, 1, T) ;
    return 1 ;
}

/* fork-lite: partial refactorisation (Common->partial).

   Column k of the factors is a function of column k of A, of the scale
   factors of its rows and of the columns j of L with U(j,k) != 0.  When none
   of them changed since the last refactorisation, the column that would be
   computed is the one already stored, bit for bit.  The values of the last
   call are kept; the columns with a different entry are recomputed, and then
   those that read a recomputed column.  In a circuit with latent devices and
   a constant time step those are few: the rest costs one comparison of the
   matrix with its copy.

   The scale factors stay those of the last complete refactorisation.  They
   only take part in the choice of pivots, which a refactorisation does not
   make: scaling a row here changes nothing but the rounding, and one new
   entry in the row of a supply would otherwise renew every column that
   touches the supply. */

static struct {
    int valid, gen ;
    void *numeric ;
    Int n, nz, *Ap, *Ai ;
    Int *Dp, *Di ;            /* pivotal column j: the columns that read it */
    Int *kcol ;               /* column of A -> pivotal column */
    double *Ax, *Rs ;         /* values of the last call, Rs in the order of A */
    unsigned char *dirty ;
} pr ;

static void
pr_free (void)
{
    free (pr.Dp) ; free (pr.Di) ; free (pr.kcol) ; free (pr.Ax) ; free (pr.Rs) ; free (pr.dirty) ;
    memset (&pr, 0, sizeof pr) ;
}

/* the index lists, once per numeric factorisation (it sets the pattern) */
static int
pr_build (Int n, Int *Ap, Int *Ai, KLU_symbolic *Symbolic, KLU_numeric *Numeric)
{
    Int nz = Ap [n], *Q = Symbolic->Q, *R = Symbolic->R, k, p, i, j, b, k1, nk, len, *Ui ;
    Entry *Ux ;
    size_t nu = 0, m = (size_t) n + 1 ;

    pr_free () ;
    /* Ulen is not set for the blocks of one column */
    for (b = 0 ; b < Symbolic->nblocks ; b++)
        if (R [b + 1] - R [b] > 1)
            for (k = R [b] ; k < R [b + 1] ; k++)
                nu += (size_t) Numeric->Ulen [k] ;
    pr.Dp = (Int *) calloc (m, sizeof (Int)) ;
    pr.Di = (Int *) malloc ((nu + 1) * sizeof (Int)) ;
    pr.kcol = (Int *) malloc (m * sizeof (Int)) ;
    pr.Ax = (double *) malloc (((size_t) nz + 1) * sizeof (double)) ;
    pr.Rs = (double *) malloc (m * sizeof (double)) ;
    pr.dirty = (unsigned char *) calloc (m, 1) ;
    if (!pr.Dp || !pr.Di || !pr.kcol || !pr.Ax || !pr.Rs || !pr.dirty)
    {
        pr_free () ;
        return 0 ;
    }
    for (k = 0 ; k < n ; k++) pr.kcol [Q [k]] = k ;

    /* U by rows: who reads each column */
    for (j = 0 ; j < 2 ; j++)
    {
        for (b = 0 ; b < Symbolic->nblocks ; b++)
        {
            k1 = R [b] ;
            nk = R [b + 1] - k1 ;
            if (nk == 1) continue ;
            for (k = 0 ; k < nk ; k++)
            {
                Int *Uip = Numeric->Uip + k1, *Ulen = Numeric->Ulen + k1 ;
                Unit *LU = (Unit *) Numeric->LUbx [b] ;
                GET_POINTER (LU, Uip, Ulen, Ui, Ux, k, len) ;
                for (p = 0 ; p < len ; p++)
                    if (j == 0) pr.Dp [Ui [p] + k1 + 1]++ ;
                    else pr.Di [pr.Dp [Ui [p] + k1]++] = k + k1 ;
            }
        }
        if (j == 0)
            for (i = 0 ; i < n ; i++) pr.Dp [i + 1] += pr.Dp [i] ;
        else
        {
            for (i = n ; i > 0 ; i--) pr.Dp [i] = pr.Dp [i - 1] ;
            pr.Dp [0] = 0 ;
        }
    }
    (void) Ux ;
    pr.gen = klu_rf_factor_gen ; pr.numeric = Numeric ;
    pr.n = n ; pr.nz = nz ; pr.Ap = Ap ; pr.Ai = Ai ;
    return 1 ;
}

static int
pr_match (Int n, const Int *Ap, const Int *Ai, const KLU_numeric *Numeric)
{
    return pr.numeric == (const void *) Numeric && pr.gen == klu_rf_factor_gen &&
        pr.n == n && pr.nz == Ap [n] && pr.Ap == Ap && pr.Ai == Ai ;
}

/* keep the values of a complete refactorisation; Rs in the order of A */
static void
pr_store (Int n, Int *Ap, Int *Ai, const double *Ax, const double *Rs,
          KLU_symbolic *Symbolic, KLU_numeric *Numeric)
{
    if (!pr_match (n, Ap, Ai, Numeric) && !pr_build (n, Ap, Ai, Symbolic, Numeric))
        return ;
    memcpy (pr.Ax, Ax, (size_t) pr.nz * sizeof (double)) ;
    memcpy (pr.Rs, Rs, (size_t) n * sizeof (double)) ;
    pr.valid = 1 ;
}

static inline int
differ (double a, double b)
{
    return memcmp (&a, &b, sizeof (double)) != 0 ;
}

/* 1 = factors updated, 0 = do a complete refactorisation */
static int
pr_run (Int n, Int *Ap, Int *Ai, const double *Ax, KLU_symbolic *Symbolic,
        KLU_numeric *Numeric, KLU_common *Common)
{
    Int *Q = Symbolic->Q, *R = Symbolic->R, *Pinv = Numeric->Pinv, *Offp = Numeric->Offp ;
    Int nzoff = Symbolic->nzoff, b, col, k, k1, nk, p, i ;
    Entry *Offx = (Entry *) Numeric->Offx, *Udiag = (Entry *) Numeric->Udiag ;
    Entry *X = (Entry *) Numeric->Xwork ;
    unsigned char *dirty = pr.dirty ;
    int T = ngpool_threads () ;

    pr.valid = 0 ;

    /* what changed in A */
    for (col = 0 ; col < n ; col++)
    {
        Int pend = Ap [col + 1] ;
        int d = 0 ;
        for (p = Ap [col] ; p < pend ; p++)
            if (differ (Ax [p], pr.Ax [p]))
            {
                pr.Ax [p] = Ax [p] ;
                d = 1 ;
            }
        if (d)
            dirty [pr.kcol [col]] = 1 ;
    }

    for (k = 0 ; k < Symbolic->maxblock ; k++)
        CLEAR (X [k]) ;

    for (b = 0 ; b < Symbolic->nblocks ; b++)
    {
        k1 = R [b] ;
        nk = R [b + 1] - k1 ;
        if (nk == 1)
        {
            Int poff = Offp [k1], pend ;
            Entry s ;
            if (!dirty [k1]) continue ;
            dirty [k1] = 0 ;
            col = Q [k1] ;
            pend = Ap [col + 1] ;
            CLEAR (s) ;
            for (p = Ap [col] ; p < pend ; p++)
            {
                i = Ai [p] ;
                if (Pinv [i] - k1 < 0 && poff < nzoff)
                {
                    SCALE_DIV_ASSIGN (Offx [poff], Ax [p], pr.Rs [i]) ;
                    poff++ ;
                }
                else
                    SCALE_DIV_ASSIGN (s, Ax [p], pr.Rs [i]) ;
            }
            Udiag [k1] = s ;
        }
        else
        {
            struct rf_ctx c ;
            c.k1 = k1 ; c.nzoff = nzoff ; c.poff0 = Offp [k1] ;
            c.Ap = Ap ; c.Ai = Ai ; c.Q = Q ; c.Pinv = Pinv ;
            c.Lip = Numeric->Lip + k1 ; c.Llen = Numeric->Llen + k1 ;
            c.Uip = Numeric->Uip + k1 ; c.Ulen = Numeric->Ulen + k1 ;
            c.Az = (Entry *) Ax ; c.Offx = Offx ; c.Udiag = Udiag ; c.Rs = pr.Rs ;
            c.LU = (Unit *) Numeric->LUbx [b] ; c.dirty = dirty ;

            if (T >= 2 && nk >= KLU_PAR_MINCOLS)
            {
                /* mark first: the threads pay off when much is to be done */
                Int count = 0, poff = Offp [k1] ;
                for (k = k1 ; k < k1 + nk ; k++)
                    if (dirty [k])
                    {
                        count++ ;
                        for (p = pr.Dp [k] ; p < pr.Dp [k + 1] ; p++)
                            dirty [pr.Di [p]] = 1 ;
                    }
                if (count > nk / 4 &&
                    klu_rf_par (Numeric, Common, b, k1, nk, Ap, Ai, c.Az, Q, Pinv, nzoff, &poff, Offx,
                                pr.Rs, Udiag, c.Lip, c.Llen, c.Uip, c.Ulen, c.LU, dirty))
                {
                    memset (dirty + k1, 0, (size_t) nk) ;
                    if (Common->status == KLU_SINGULAR)
                        goto redo ;
                    continue ;
                }
            }
            for (k = 0 ; k < nk ; k++)
            {
                if (!dirty [k + k1]) continue ;
                dirty [k + k1] = 0 ;
                if (rf_col (k, &c, X, Offp [k + k1]) >= 0)
                    goto redo ;
                for (p = pr.Dp [k + k1] ; p < pr.Dp [k + k1 + 1] ; p++)
                    dirty [pr.Di [p]] = 1 ;
            }
        }
    }
    pr.valid = 1 ;
    return 1 ;

redo:       /* a zero pivot: let the complete loop report it */
    memset (dirty, 0, (size_t) n) ;
    Common->status = KLU_OK ;
    Common->numerical_rank = EMPTY ;
    Common->singular_col = EMPTY ;
    return 0 ;
}
#endif

Int KLU_refactor        /* returns TRUE if successful, FALSE otherwise */
(
    /* inputs, not modified */
    Int Ap [ ],         /* size n+1, column pointers */
    Int Ai [ ],         /* size nz, row indices */
    double Ax [ ],
    KLU_symbolic *Symbolic,

    /* input/output */
    KLU_numeric *Numeric,
    KLU_common  *Common
)
{
    Entry ukk, ujk, s ;
    Entry *Offx, *Lx, *Ux, *X, *Az, *Udiag ;
    double *Rs ;
    Int *P, *Q, *R, *Pnum, *Offp, *Offi, *Ui, *Li, *Pinv, *Lip, *Uip, *Llen,
        *Ulen ;
    Unit **LUbx ;
    Unit *LU ;
    Int k1, k2, nk, k, block, oldcol, pend, oldrow, n, p, newrow, scale,
        nblocks, poff, i, j, up, ulen, llen, maxblock, nzoff ;

    /* ---------------------------------------------------------------------- */
    /* check inputs */
    /* ---------------------------------------------------------------------- */

    if (Common == NULL)
    {
        return (FALSE) ;
    }
    if (Common->status == KLU_EMPTY_MATRIX)
    {
        return (FALSE) ;
    }
    Common->status = KLU_OK ;

    if (Numeric == NULL)
    {
        /* invalid Numeric object */
        Common->status = KLU_INVALID ;
        return (FALSE) ;
    }

    Common->numerical_rank = EMPTY ;
    Common->singular_col = EMPTY ;

    Az = (Entry *) Ax ;

    /* ---------------------------------------------------------------------- */
    /* get the contents of the Symbolic object */
    /* ---------------------------------------------------------------------- */

    n = Symbolic->n ;
    P = Symbolic->P ;
    Q = Symbolic->Q ;
    R = Symbolic->R ;
    nblocks = Symbolic->nblocks ;
    maxblock = Symbolic->maxblock ;

    /* ---------------------------------------------------------------------- */
    /* get the contents of the Numeric object */
    /* ---------------------------------------------------------------------- */

    Pnum = Numeric->Pnum ;
    Offp = Numeric->Offp ;
    Offi = Numeric->Offi ;
    Offx = (Entry *) Numeric->Offx ;

    LUbx = (Unit **) Numeric->LUbx ;

    scale = Common->scale ;
    if (scale > 0)
    {
        /* factorization was not scaled, but refactorization is scaled */
        if (Numeric->Rs == NULL)
        {
            Numeric->Rs = KLU_malloc (n, sizeof (double), Common) ;
            if (Common->status < KLU_OK)
            {
                Common->status = KLU_OUT_OF_MEMORY ;
                return (FALSE) ;
            }
        }
    }
    else
    {
        /* no scaling for refactorization; ensure Numeric->Rs is freed.  This
         * does nothing if Numeric->Rs is already NULL. */
        Numeric->Rs = KLU_free (Numeric->Rs, n, sizeof (double), Common) ;
    }
    Rs = Numeric->Rs ;

    Pinv = Numeric->Pinv ;
    X = (Entry *) Numeric->Xwork ;
    Common->nrealloc = 0 ;
    Udiag = Numeric->Udiag ;
    nzoff = Symbolic->nzoff ;

#ifndef COMPLEX
    if (Common->partial && scale > 0 && pr.valid && pr_match (n, Ap, Ai, Numeric) &&
        pr_run (n, Ap, Ai, Ax, Symbolic, Numeric, Common))
    {
        return (TRUE) ;
    }
    pr.valid = 0 ;
#endif

    /* ---------------------------------------------------------------------- */
    /* check the input matrix compute the row scale factors, Rs */
    /* ---------------------------------------------------------------------- */

    /* do no scale, or check the input matrix, if scale < 0 */
    if (scale >= 0)
    {
#ifndef COMPLEX
        int sr = klu_scale_par (scale, n, Ap, Ai, Ax, Rs, Common) ;
        if (sr == 0)
        {
            return (FALSE) ;
        }
        if (sr < 0)
#endif
        /* check for out-of-range indices, but do not check for duplicates */
        if (!KLU_scale (scale, n, Ap, Ai, Ax, Rs, NULL, Common))
        {
            return (FALSE) ;
        }
    }

    /* ---------------------------------------------------------------------- */
    /* clear workspace X */
    /* ---------------------------------------------------------------------- */

    for (k = 0 ; k < maxblock ; k++)
    {
        /* X [k] = 0 */
        CLEAR (X [k]) ;
    }

    poff = 0 ;

    /* ---------------------------------------------------------------------- */
    /* factor each block */
    /* ---------------------------------------------------------------------- */

    if (scale <= 0)
    {

        /* ------------------------------------------------------------------ */
        /* no scaling */
        /* ------------------------------------------------------------------ */

        for (block = 0 ; block < nblocks ; block++)
        {

            /* -------------------------------------------------------------- */
            /* the block is from rows/columns k1 to k2-1 */
            /* -------------------------------------------------------------- */

            k1 = R [block] ;
            k2 = R [block+1] ;
            nk = k2 - k1 ;

            if (nk == 1)
            {

                /* ---------------------------------------------------------- */
                /* singleton case */
                /* ---------------------------------------------------------- */

                oldcol = Q [k1] ;
                pend = Ap [oldcol+1] ;
                CLEAR (s) ;
                for (p = Ap [oldcol] ; p < pend ; p++)
                {
                    newrow = Pinv [Ai [p]] - k1 ;
                    if (newrow < 0 && poff < nzoff)
                    {
                        /* entry in off-diagonal block */
                        Offx [poff] = Az [p] ;
                        poff++ ;
                    }
                    else
                    {
                        /* singleton */
                        s = Az [p] ;
                    }
                }
                Udiag [k1] = s ;

            }
            else
            {

                /* ---------------------------------------------------------- */
                /* construct and factor the kth block */
                /* ---------------------------------------------------------- */

                Lip  = Numeric->Lip  + k1 ;
                Llen = Numeric->Llen + k1 ;
                Uip  = Numeric->Uip  + k1 ;
                Ulen = Numeric->Ulen + k1 ;
                LU = LUbx [block] ;
#ifndef COMPLEX
                if (klu_rf_par (Numeric, Common, block, k1, nk, Ap, Ai, Az, Q, Pinv, nzoff, &poff, Offx,
                                scale > 0 ? Rs : NULL, Udiag, Lip, Llen, Uip, Ulen, LU, NULL))
                {
                    if (Common->status == KLU_SINGULAR && Common->halt_if_singular)
                        return (FALSE) ;
                    continue ;
                }
#endif

                for (k = 0 ; k < nk ; k++)
                {

                    /* ------------------------------------------------------ */
                    /* scatter kth column of the block into workspace X */
                    /* ------------------------------------------------------ */

                    oldcol = Q [k+k1] ;
                    pend = Ap [oldcol+1] ;
                    for (p = Ap [oldcol] ; p < pend ; p++)
                    {
                        newrow = Pinv [Ai [p]] - k1 ;
                        if (newrow < 0 && poff < nzoff)
                        {
                            /* entry in off-diagonal block */
                            Offx [poff] = Az [p] ;
                            poff++ ;
                        }
                        else
                        {
                            /* (newrow,k) is an entry in the block */
                            X [newrow] = Az [p] ;
                        }
                    }

                    /* ------------------------------------------------------ */
                    /* compute kth column of U, and update kth column of A */
                    /* ------------------------------------------------------ */

                    GET_POINTER (LU, Uip, Ulen, Ui, Ux, k, ulen) ;
                    for (up = 0 ; up < ulen ; up++)
                    {
                        j = Ui [up] ;
                        ujk = X [j] ;
                        /* X [j] = 0 */
                        CLEAR (X [j]) ;
                        Ux [up] = ujk ;
                        GET_POINTER (LU, Lip, Llen, Li, Lx, j, llen) ;
                        for (p = 0 ; p < llen ; p++)
                        {
                            /* X [Li [p]] -= Lx [p] * ujk */
                            MULT_SUB (X [Li [p]], Lx [p], ujk) ;
                        }
                    }
                    /* get the diagonal entry of U */
                    ukk = X [k] ;
                    /* X [k] = 0 */
                    CLEAR (X [k]) ;
                    /* singular case */
                    if (IS_ZERO (ukk))
                    {
                        /* matrix is numerically singular */
                        Common->status = KLU_SINGULAR ;
                        if (Common->numerical_rank == EMPTY)
                        {
                            Common->numerical_rank = k+k1 ;
                            Common->singular_col = Q [k+k1] ;
                        }
                        if (Common->halt_if_singular)
                        {
                            /* do not continue the factorization */
                            return (FALSE) ;
                        }
                    }
                    Udiag [k+k1] = ukk ;
                    /* gather and divide by pivot to get kth column of L */
                    GET_POINTER (LU, Lip, Llen, Li, Lx, k, llen) ;
                    for (p = 0 ; p < llen ; p++)
                    {
                        i = Li [p] ;
                        DIV (Lx [p], X [i], ukk) ;
                        CLEAR (X [i]) ;
                    }

                }
            }
        }

    }
    else
    {

        /* ------------------------------------------------------------------ */
        /* scaling */
        /* ------------------------------------------------------------------ */

        for (block = 0 ; block < nblocks ; block++)
        {

            /* -------------------------------------------------------------- */
            /* the block is from rows/columns k1 to k2-1 */
            /* -------------------------------------------------------------- */

            k1 = R [block] ;
            k2 = R [block+1] ;
            nk = k2 - k1 ;

            if (nk == 1)
            {

                /* ---------------------------------------------------------- */
                /* singleton case */
                /* ---------------------------------------------------------- */

                oldcol = Q [k1] ;
                pend = Ap [oldcol+1] ;
                CLEAR (s) ;
                for (p = Ap [oldcol] ; p < pend ; p++)
                {
                    oldrow = Ai [p] ;
                    newrow = Pinv [oldrow] - k1 ;
                    if (newrow < 0 && poff < nzoff)
                    {
                        /* entry in off-diagonal block */
                        /* Offx [poff] = Az [p] / Rs [oldrow] */
                        SCALE_DIV_ASSIGN (Offx [poff], Az [p], Rs [oldrow]) ;
                        poff++ ;
                    }
                    else
                    {
                        /* singleton */
                        /* s = Az [p] / Rs [oldrow] */
                        SCALE_DIV_ASSIGN (s, Az [p], Rs [oldrow]) ;
                    }
                }
                Udiag [k1] = s ;

            }
            else
            {

                /* ---------------------------------------------------------- */
                /* construct and factor the kth block */
                /* ---------------------------------------------------------- */

                Lip  = Numeric->Lip  + k1 ;
                Llen = Numeric->Llen + k1 ;
                Uip  = Numeric->Uip  + k1 ;
                Ulen = Numeric->Ulen + k1 ;
                LU = LUbx [block] ;
#ifndef COMPLEX
                if (klu_rf_par (Numeric, Common, block, k1, nk, Ap, Ai, Az, Q, Pinv, nzoff, &poff, Offx,
                                scale > 0 ? Rs : NULL, Udiag, Lip, Llen, Uip, Ulen, LU, NULL))
                {
                    if (Common->status == KLU_SINGULAR && Common->halt_if_singular)
                        return (FALSE) ;
                    continue ;
                }
#endif

                for (k = 0 ; k < nk ; k++)
                {

                    /* ------------------------------------------------------ */
                    /* scatter kth column of the block into workspace X */
                    /* ------------------------------------------------------ */

                    oldcol = Q [k+k1] ;
                    pend = Ap [oldcol+1] ;
                    for (p = Ap [oldcol] ; p < pend ; p++)
                    {
                        oldrow = Ai [p] ;
                        newrow = Pinv [oldrow] - k1 ;
                        if (newrow < 0 && poff < nzoff)
                        {
                            /* entry in off-diagonal part */
                            /* Offx [poff] = Az [p] / Rs [oldrow] */
                            SCALE_DIV_ASSIGN (Offx [poff], Az [p], Rs [oldrow]);
                            poff++ ;
                        }
                        else
                        {
                            /* (newrow,k) is an entry in the block */
                            /* X [newrow] = Az [p] / Rs [oldrow] */
                            SCALE_DIV_ASSIGN (X [newrow], Az [p], Rs [oldrow]) ;
                        }
                    }

                    /* ------------------------------------------------------ */
                    /* compute kth column of U, and update kth column of A */
                    /* ------------------------------------------------------ */

                    GET_POINTER (LU, Uip, Ulen, Ui, Ux, k, ulen) ;
                    for (up = 0 ; up < ulen ; up++)
                    {
                        j = Ui [up] ;
                        ujk = X [j] ;
                        /* X [j] = 0 */
                        CLEAR (X [j]) ;
                        Ux [up] = ujk ;
                        GET_POINTER (LU, Lip, Llen, Li, Lx, j, llen) ;
                        for (p = 0 ; p < llen ; p++)
                        {
                            /* X [Li [p]] -= Lx [p] * ujk */
                            MULT_SUB (X [Li [p]], Lx [p], ujk) ;
                        }
                    }
                    /* get the diagonal entry of U */
                    ukk = X [k] ;
                    /* X [k] = 0 */
                    CLEAR (X [k]) ;
                    /* singular case */
                    if (IS_ZERO (ukk))
                    {
                        /* matrix is numerically singular */
                        Common->status = KLU_SINGULAR ;
                        if (Common->numerical_rank == EMPTY)
                        {
                            Common->numerical_rank = k+k1 ;
                            Common->singular_col = Q [k+k1] ;
                        }
                        if (Common->halt_if_singular)
                        {
                            /* do not continue the factorization */
                            return (FALSE) ;
                        }
                    }
                    Udiag [k+k1] = ukk ;
                    /* gather and divide by pivot to get kth column of L */
                    GET_POINTER (LU, Lip, Llen, Li, Lx, k, llen) ;
                    for (p = 0 ; p < llen ; p++)
                    {
                        i = Li [p] ;
                        DIV (Lx [p], X [i], ukk) ;
                        CLEAR (X [i]) ;
                    }
                }
            }
        }
    }

    /* ---------------------------------------------------------------------- */
    /* permute scale factors Rs according to pivotal row order */
    /* ---------------------------------------------------------------------- */

    if (scale > 0)
    {
#ifndef COMPLEX
        if (Common->partial && Common->status == KLU_OK)
            pr_store (n, Ap, Ai, Ax, Rs, Symbolic, Numeric) ;
#endif
        for (k = 0 ; k < n ; k++)
        {
            REAL (X [k]) = Rs [Pnum [k]] ;
        }
        for (k = 0 ; k < n ; k++)
        {
            Rs [k] = REAL (X [k]) ;
        }
    }

#ifndef NDEBUG
    ASSERT (Offp [n] == poff) ;
    ASSERT (Symbolic->nzoff == poff) ;
    PRINTF (("\n------------------- Off diagonal entries, new:\n")) ;
    ASSERT (KLU_valid (n, Offp, Offi, Offx)) ;
    if (Common->status == KLU_OK)
    {
        PRINTF (("\n ########### KLU_BTF_REFACTOR done, nblocks %d\n",nblocks));
        for (block = 0 ; block < nblocks ; block++)
        {
            k1 = R [block] ;
            k2 = R [block+1] ;
            nk = k2 - k1 ;
            PRINTF ((
                "\n================KLU_refactor output: k1 %d k2 %d nk %d\n",
                k1, k2, nk)) ;
            if (nk == 1)
            {
                PRINTF (("singleton  ")) ;
                PRINT_ENTRY (Udiag [k1]) ;
            }
            else
            {
                Lip = Numeric->Lip + k1 ;
                Llen = Numeric->Llen + k1 ;
                LU = (Unit *) Numeric->LUbx [block] ;
                PRINTF (("\n---- L block %d\n", block)) ;
                ASSERT (KLU_valid_LU (nk, TRUE, Lip, Llen, LU)) ;
                Uip = Numeric->Uip + k1 ;
                Ulen = Numeric->Ulen + k1 ;
                PRINTF (("\n---- U block %d\n", block)) ;
                ASSERT (KLU_valid_LU (nk, FALSE, Uip, Ulen, LU)) ;
            }
        }
    }
#endif

    return (TRUE) ;
}
