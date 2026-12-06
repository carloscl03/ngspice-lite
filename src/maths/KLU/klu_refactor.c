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
#include "ngspice/ngpool.h"

#ifndef COMPLEX
/* fork-lite: parallel refactorisation of the largest BTF block.

   klu_refactor on a circuit matrix is memory-latency bound (a large
   post-layout netlist: 2.6 Mflop in 13 ms). Column k of the block depends only on the
   columns j with U(j,k) != 0, so the columns are grouped into levels of the
   elimination DAG and each level is processed on the thread pool, each thread
   with its own workspace X. The operations done for a column, and their order,
   are exactly those of the serial loop, so the factors are bit identical.
   Used when the block has at least KLU_PAR_MINCOLS columns and the
   critical-path bound of the DAG is below KLU_PAR_MAXCP percent; levels
   with fewer than KLU_PAR_MINLEVEL columns run on the master, and at most
   KLU_PAR_MAXTHREADS pool threads take part, because the work is latency
   bound and SMT siblings slow it down. */

#define KLU_PAR_MINCOLS    4000
#define KLU_PAR_MAXCP      60
#define KLU_PAR_MINLEVEL   16
#define KLU_PAR_MAXTHREADS 4

extern int klu_rf_factor_gen;

static struct {
    int valid, gen, T, enabled;
    void *numeric;
    Int block, k1, nk, nlev, offtotal, parmin;
    Int *order, *lstart, *offrel;
    Entry *X;                 /* T x nk */
    double cpbound;
} ps;

struct rf_ctx {
    Int k1, nzoff, poff0;
    Int *Ap, *Ai, *Q, *Pinv, *Lip, *Llen, *Uip, *Ulen;
    Entry *Az, *Offx, *Udiag;
    double *Rs;
    Unit *LU;
};

static void ps_free(void)
{
    free(ps.order); free(ps.lstart); free(ps.offrel); free(ps.X);
    ps.order = NULL; ps.lstart = NULL; ps.offrel = NULL; ps.X = NULL;
    ps.valid = 0;
}

/* levels, column order, off-diagonal offsets and workspaces for one block */
static int
ps_build(KLU_numeric *Numeric, Int block, Int k1, Int nk, Int *Ap, Int *Ai, Int *Q, Int *Pinv,
         Int nzoff, Int poff0, int T)
{
    Unit *LU = (Unit *) Numeric->LUbx [block] ;
    Int *Uip = Numeric->Uip + k1, *Ulen = Numeric->Ulen + k1 ;
    Int *Lip = Numeric->Lip + k1, *Llen = Numeric->Llen + k1 ;
    Int *lev, *cnt, *Ui, *Li, ulen, llen, up, k, p, nlev = 0, cum, l ;
    Entry *Ux, *Lx ;
    double *wl, wtot = 0, cp = 0 ;

    ps_free();
    lev = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    for (k = 0 ; k < nk ; k++)
    {
        Int m = 0 ;
        GET_POINTER (LU, Uip, Ulen, Ui, Ux, k, ulen) ;
        for (up = 0 ; up < ulen ; up++)
            if (lev [Ui [up]] > m) m = lev [Ui [up]] ;
        lev [k] = m + 1 ;
        if (lev [k] > nlev) nlev = lev [k] ;
    }
    cnt = (Int *) calloc ((size_t) nlev + 2, sizeof (Int)) ;
    wl = (double *) calloc ((size_t) nlev + 2, sizeof (double)) ;
    for (k = 0 ; k < nk ; k++)
    {
        double w ;
        GET_POINTER (LU, Uip, Ulen, Ui, Ux, k, ulen) ;
        w = (double) ulen ;
        for (up = 0 ; up < ulen ; up++)
        {
            GET_POINTER (LU, Lip, Llen, Li, Lx, Ui [up], llen) ;
            w += (double) llen ;
        }
        GET_POINTER (LU, Lip, Llen, Li, Lx, k, llen) ;
        w += (double) llen + (double)(Ap [Q [k + k1] + 1] - Ap [Q [k + k1]]) ;
        cnt [lev [k]]++ ;
        wl [lev [k]] += w ;
        wtot += w ;
    }
    for (l = 1 ; l <= nlev ; l++)
        if (cnt [l]) cp += wl [l] / cnt [l] ;
    ps.cpbound = wtot > 0 ? cp / wtot : 1.0 ;

    /* counting sort by level, stable in k: deterministic order */
    ps.lstart = (Int *) malloc (sizeof (Int) * ((size_t) nlev + 2)) ;
    ps.lstart [1] = 0 ;
    for (l = 1 ; l <= nlev ; l++)
        ps.lstart [l + 1] = ps.lstart [l] + cnt [l] ;
    ps.order = (Int *) malloc (sizeof (Int) * (size_t) nk) ;
    for (l = 1 ; l <= nlev ; l++) cnt [l] = ps.lstart [l] ;
    for (k = 0 ; k < nk ; k++)
        ps.order [cnt [lev [k]]++] = k ;

    /* off-diagonal entries of each column, counted as the serial loop does */
    ps.offrel = (Int *) malloc (sizeof (Int) * ((size_t) nk + 1)) ;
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

    ps.X = (Entry *) calloc ((size_t) T * (size_t) nk, sizeof (Entry)) ;
    ps.valid = 1 ; ps.gen = klu_rf_factor_gen ; ps.numeric = Numeric ; ps.T = T ;
    ps.block = block ; ps.k1 = k1 ; ps.nk = nk ; ps.nlev = nlev ;
    ps.parmin = KLU_PAR_MINLEVEL ;
    ps.enabled = 100.0 * ps.cpbound < KLU_PAR_MAXCP ;
    free (lev) ; free (cnt) ; free (wl) ;
    return ps.enabled ;
}

/* one column of the block, exactly as the serial loop; returns k when the
   pivot is zero, -1 otherwise */
static inline Int
rf_col(Int k, const struct rf_ctx *c, Entry *X)
{
    Int k1 = c->k1, oldcol = c->Q [k + k1], pend = c->Ap [oldcol + 1] ;
    Int poff = c->poff0 + ps.offrel [k], p, newrow, up, ulen, llen, j, i, *Ui, *Li ;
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

struct rf_job { const struct rf_ctx *c ; Int base ; Int sing [64] ; } ;

static int
rf_item(int i, void *arg)
{
    struct rf_job *j = (struct rf_job *) arg ;
    int t = ngpool_tid () ;
    Int r = rf_col (ps.order [j->base + i], j->c, ps.X + (size_t) t * (size_t) ps.nk) ;
    if (r >= 0 && (j->sing [t] < 0 || r < j->sing [t])) j->sing [t] = r ;
    return 0 ;
}

/* returns 1 when done, 0 when the caller must fall back to the serial loop,
   -1 when singular and halt_if_singular */
static int
ps_run(const struct rf_ctx *c, KLU_common *Common, int T)
{
    Int l, first_sing = -1 ;
    struct rf_job job ;
    job.c = c ;
    for (l = 1 ; l <= ps.nlev ; l++)
    {
        Int n_l = ps.lstart [l + 1] - ps.lstart [l], i, t ;
        if (n_l < ps.parmin || T < 2)
        {
            for (i = 0 ; i < n_l ; i++)
            {
                Int r = rf_col (ps.order [ps.lstart [l] + i], c, ps.X) ;
                if (r >= 0 && (first_sing < 0 || r < first_sing)) first_sing = r ;
            }
        }
        else
        {
            int chunk = (int) (n_l / (8 * T)) ;
            if (chunk < 1) chunk = 1 ;
            job.base = ps.lstart [l] ;
            for (t = 0 ; t < T ; t++) job.sing [t] = -1 ;
            ngpool_run_n ((int) n_l, rf_item, &job, chunk, T) ;
            for (t = 0 ; t < T ; t++)
                if (job.sing [t] >= 0 && (first_sing < 0 || job.sing [t] < first_sing)) first_sing = job.sing [t] ;
        }
        if (first_sing >= 0 && Common->halt_if_singular)
            break ;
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
#endif /* !COMPLEX */


/* ========================================================================== */
/* === KLU_refactor ========================================================= */
/* ========================================================================== */

#ifndef COMPLEX
/* dispatcher: 1 = block done in parallel (poff advanced), 0 = use the serial loop */
static int
klu_rf_par(KLU_numeric *Numeric, KLU_common *Common, Int block, Int k1, Int nk,
           Int *Ap, Int *Ai, Entry *Az, Int *Q, Int *Pinv, Int nzoff, Int *poff, Entry *Offx,
           double *Rs, Entry *Udiag, Int *Lip, Int *Llen, Int *Uip, Int *Ulen, Unit *LU)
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
                                scale > 0 ? Rs : NULL, Udiag, Lip, Llen, Uip, Ulen, LU))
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
                                scale > 0 ? Rs : NULL, Udiag, Lip, Llen, Uip, Ulen, LU))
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
