/* dflimit_r_det.c: the R gateway to the general engine (dfl_det_*.c: any piecewise smooth deterministic design) and to
 * the router over the two engines (dfl_engine_*, dfl_det_route.c).  Hand-written, as dflimit_r.c, whose R_init_dflimit
 * registers these entry points too.
 *
 * A design crosses the gateway as a list of numeric arrays, the fields of dfl_design (br: the np + 1 break points;
 * C: the (deg + 1) x (K np) matrix of the coefficient matrices of the pieces side by side; K; and the flags loc,
 * first (detrending first) and weighted (GLS detrending with the first observation weighted; without it, as in the designs of
 * versions up to 0.6.0, FALSE), the last two for the engine's first = 0, 1, 2), which R owns:
 * the engine only reads a design given to it (it copies what it caches).  A design made by a constructor of the engine
 * is copied into such a list and freed at once; until then it is held by an external pointer whose finalizer frees it,
 * so that an R error raised in between (an allocation that fails) does not leak it.
 *
 * As in dflimit_r.c, no R API is called while the engine computes on its workers; the one exception is the function
 * of a design given by an R function (dfl_design_fdesign), which the engine calls on the calling thread only: it is
 * evaluated by R_tryEval, so that an R error in it does not jump over the engine's own frames (the R side catches
 * errors in the function and passes back NULL, and the design is then freed and the error raised).
 *
 * Warnings: the general engine's warning of a call (dfl_det_warning) and, for the router, the classical engine's
 * warning of the points that the line integral refused (dfl_warning) are thread-local; they are cleared here before
 * each call (dfl_det_warning_clear, dfl_warning_clear), and the R functions give them as R warnings. */
#include "dflimit_r.h"
#include <stdlib.h>
#include <math.h>

/* both warnings of the calling thread cleared before a call whose warnings are read (dfl_det_warning_clear also drops a
 * hold that an earlier call may have left) */
static void clear_warnings(void)
{
    dfl_det_warning_clear();
    dfl_warning_clear();
}
static SEXP mkstr(const char *s) { return Rf_mkString(s ? s : ""); }

/* ---- a design from R (read only) ---- */
static SEXP getel(SEXP list, const char *name)
{
    SEXP nm = Rf_getAttrib(list, R_NamesSymbol);
    if (!Rf_isString(nm)) return R_NilValue;
    for (R_xlen_t i = 0; i < XLENGTH(list); i++) if (!strcmp(CHAR(STRING_ELT(nm, i)), name)) return VECTOR_ELT(list, i);
    return R_NilValue;
}
static int flag1(SEXP a, const char *name)
{
    if (!Rf_isLogical(a) || XLENGTH(a) != 1 || LOGICAL(a)[0] == NA_LOGICAL) Rf_error("the design's %s must be TRUE or FALSE", name);
    return LOGICAL(a)[0] != 0;
}
/* the design's statistic, dfl_design.first, from the two flags of the list: 1 with first, 2 with weighted (NULL, FALSE: a
 * design of a version up to 0.6.0 has no such element), 0 with neither */
static int stat1(SEXP L)
{
    SEXP w = getel(L, "weighted");
    int first = flag1(getel(L, "first"), "first"), weighted = Rf_isNull(w) ? 0 : flag1(w, "weighted");
    if (first && weighted) Rf_error("the design's first and weighted cannot both be TRUE");
    return first ? 1 : weighted ? 2 : 0;
}
static double ZERO1[1] = {0};
static void design_in(SEXP L, dfl_design *D)
{
    if (!Rf_isNewList(L)) Rf_error("not a design of the general engine");
    SEXP br = getel(L, "br"), C = getel(L, "C"), K = getel(L, "K");
    if (!Rf_isReal(br) || XLENGTH(br) < 2 || XLENGTH(br) > INT_MAX / 2) Rf_error("the design's break points br must be a double vector of length at least 2");
    int np = (int) XLENGTH(br) - 1;
    const double *b = REAL(br);
    if (b[0] != 0 || b[np] != 1) Rf_error("the design's break points must run from 0 to 1");
    for (int j = 0; j < np; j++) if (!(b[j + 1] > b[j])) Rf_error("the design's break points must increase");
    SEXP dm = Rf_getAttrib(C, R_DimSymbol);
    if (!Rf_isReal(C) || !Rf_isInteger(dm) || XLENGTH(dm) != 2) Rf_error("the design's coefficients C must be a double matrix");
    int rows = INTEGER(dm)[0], cols = INTEGER(dm)[1], k = int1(K, "the design's K");
    if (rows < 1 || k < 0 || cols != k * np) Rf_error("the design's coefficient matrix must have deg + 1 rows and K np columns");
    for (R_xlen_t i = 0; i < XLENGTH(C); i++) if (!R_FINITE(REAL(C)[i])) Rf_error("the design's coefficients must be finite");
    D->K = k; D->np = np; D->deg = rows - 1; D->br = REAL(br);
    D->C = XLENGTH(C) > 0 ? REAL(C) : ZERO1;
    D->loc = flag1(getel(L, "loc"), "loc"); D->first = stat1(L);
}
/* ---- a design made by the engine ---- */
static void design_fin(SEXP p)
{
    dfl_design *D = (dfl_design *) R_ExternalPtrAddr(p);
    if (D) { dfl_design_free(D); free(D); R_ClearExternalPtr(p); }
}
/* an empty design held by the external pointer *h (protected by the caller) */
static dfl_design *design_new(SEXP *h)
{
    *h = PROTECT(R_MakeExternalPtr(NULL, R_NilValue, R_NilValue));
    R_RegisterCFinalizerEx(*h, design_fin, TRUE);
    dfl_design *D = calloc(1, sizeof(dfl_design));
    if (!D) Rf_error("out of memory");
    R_SetExternalPtrAddr(*h, D);
    UNPROTECT(1);
    return D;
}
/* the list of a design and the warning of its constructor ("" if none; the caller frees the design afterwards) */
static SEXP design_out(const dfl_design *D, const char *warning)
{
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 7)), nm = PROTECT(Rf_allocVector(STRSXP, 7));
    SEXP br = Rf_allocVector(REALSXP, D->np + 1);
    SET_VECTOR_ELT(res, 0, br);
    memcpy(REAL(br), D->br, (size_t) (D->np + 1) * sizeof(double));
    SEXP C = Rf_allocMatrix(REALSXP, D->deg + 1, D->K * D->np);
    SET_VECTOR_ELT(res, 1, C);
    if (D->K > 0) memcpy(REAL(C), D->C, (size_t) (D->deg + 1) * D->K * D->np * sizeof(double));
    SET_VECTOR_ELT(res, 2, Rf_ScalarInteger(D->K));
    SET_VECTOR_ELT(res, 3, Rf_ScalarLogical(D->loc != 0));
    SET_VECTOR_ELT(res, 4, Rf_ScalarLogical(D->first == 1));
    SET_VECTOR_ELT(res, 5, Rf_ScalarLogical(D->first == 2));
    SET_VECTOR_ELT(res, 6, mkstr(warning));
    const char *names[7] = {"br", "C", "K", "loc", "first", "weighted", "warning"};
    for (int i = 0; i < 7; i++) SET_STRING_ELT(nm, i, Rf_mkChar(names[i]));
    Rf_setAttrib(res, R_NamesSymbol, nm);
    UNPROTECT(2);
    return res;
}

/* the regressors of a design given by an R function: g(r) returns the K values, or NULL where the function failed (the
 * R side records the message) */
typedef struct { SEXP fun, rho; int K, bad; } rfun_ctx;
static void rfun(double r, double *out, void *v)
{
    rfun_ctx *m = (rfun_ctx *) v;
    for (int i = 0; i < m->K; i++) out[i] = 0;
    if (m->bad) return;
    SEXP a = PROTECT(Rf_ScalarReal(r)), call = PROTECT(Rf_lang2(m->fun, a));
    int er = 0;
    SEXP res = R_tryEval(call, m->rho, &er);
    if (er || !Rf_isReal(res) || XLENGTH(res) != m->K) m->bad = 1;
    else memcpy(out, REAL(res), (size_t) m->K * sizeof(double));
    UNPROTECT(2);
}

/* .Call("dfl_r_design", kind, a1, ..., a5): a design of the general engine as a list (see the top of this file) with a
 * seventh element, the constructor's warning ("" if none: dependent columns dropped by design_from_matrix):
 *   "trend" p | "ltrend" p | "perron" model ("A", "B", "C") lambda | "first" D | "weight" D |
 *   "fdesign" g rho K breaks c(tol, maxdeg, sub) (NULL where g failed) |
 *   "matrix" X TB (integer, or NULL: the breaks detected) c(tol, maxdeg, minlen) */
SEXP dfl_r_design(SEXP kind, SEXP a1, SEXP a2, SEXP a3, SEXP a4, SEXP a5)
{
    if (!Rf_isString(kind) || XLENGTH(kind) != 1) Rf_error("kind must be a string");
    const char *k = CHAR(STRING_ELT(kind, 0));
    char err[ERRLEN] = "";
    SEXP h;
    dfl_design *D = design_new(&h);
    PROTECT(h);
    int rc = 1;
    clear_warnings();
    if (!strcmp(k, "trend")) rc = dfl_design_trend(int1(a1, "p"), D, err, sizeof err);
    else if (!strcmp(k, "ltrend")) rc = dfl_design_ltrend(int1(a1, "p"), D, err, sizeof err);
    else if (!strcmp(k, "perron")) {
        if (!Rf_isString(a1) || XLENGTH(a1) != 1) Rf_error("model must be a string");
        int q = len(a2, "lambda");
        rc = dfl_design_perron(CHAR(STRING_ELT(a1, 0))[0], q, REAL(a2), D, err, sizeof err);
    } else if (!strcmp(k, "first")) {
        dfl_design B; design_in(a1, &B);
        rc = dfl_design_detrend_first(&B, D, err, sizeof err);
    } else if (!strcmp(k, "weight")) {
        dfl_design B; design_in(a1, &B);
        rc = dfl_design_weight_first(&B, D, err, sizeof err);
    } else if (!strcmp(k, "fdesign")) {
        rfun_ctx m = {a1, a2, int1(a3, "K"), 0};
        int nb = len(a4, "breaks");
        if (len(a5, "the options") != 3) Rf_error("the options of fdesign are tol, maxdeg and sub");
        const double *o = REAL(a5);
        rc = dfl_design_fdesign(rfun, &m, m.K, nb, REAL(a4), o[0], (int) o[1], (int) o[2], D, err, sizeof err);
        if (m.bad) { design_fin(h); UNPROTECT(1); return R_NilValue; }
    } else if (!strcmp(k, "matrix")) {
        SEXP dm = Rf_getAttrib(a1, R_DimSymbol);
        if (!Rf_isReal(a1) || !Rf_isInteger(dm) || XLENGTH(dm) != 2) Rf_error("X must be a double matrix");
        int n = INTEGER(dm)[0], K = INTEGER(dm)[1], nb = -1;
        const int *TB = NULL;
        if (!Rf_isNull(a2)) {
            if (!Rf_isInteger(a2)) Rf_error("the breaks must be an integer vector");
            nb = (int) XLENGTH(a2); TB = INTEGER(a2);
        }
        if (len(a3, "the options") != 3) Rf_error("the options of design_from_matrix are tol, maxdeg and minlen");
        const double *o = REAL(a3);
        rc = dfl_design_from_matrix(n, K, REAL(a1), nb, TB, o[0], (int) o[1], (int) o[2], D, err, sizeof err);
    } else Rf_error("unknown kind of design %s", k);
    if (rc) { design_fin(h); engine_error(rc, err); }
    SEXP res = PROTECT(design_out(D, dfl_det_warning()));
    design_fin(h);
    UNPROTECT(2);
    return res;
}

/* .Call("dfl_r_regmat", D, n): the n x K matrix of the regressors d(t/n), t = 1..n */
SEXP dfl_r_regmat(SEXP Ds, SEXP n)
{
    dfl_design D; design_in(Ds, &D);
    int nn = int1(n, "n");
    if (nn < 1) Rf_error("n must be a positive integer");
    SEXP X = PROTECT(Rf_allocMatrix(REALSXP, nn, D.K));
    if (D.K > 0) dfl_design_regmat(&D, nn, REAL(X));
    UNPROTECT(1);
    return X;
}

/* .Call("dfl_r_jumps", D): the break fractions at which the design jumps (dfl_design_jumps, the engine's rule) */
SEXP dfl_r_jumps(SEXP Ds)
{
    dfl_design D; design_in(Ds, &D);
    int nj = dfl_design_jumps(&D, NULL);
    SEXP lam = PROTECT(Rf_allocVector(REALSXP, nj));
    if (nj > 0) dfl_design_jumps(&D, REAL(lam));
    UNPROTECT(1);
    return lam;
}

/* the extensions of the limit from v[0..m-1] = c(rho, nreg, breaks (nreg - 1), omega (nreg), c (nreg, or left out)): rho
 * (NaN: 1) and a volatility path (nreg 0: none) of any number of regimes (a variance profile, dfl_variance_profile, has
 * one per observation), whose arrays point into v, the options of the call, which R holds until the call returns (the
 * engine copies what it caches); the path itself in a static until the next call */
static dfl_vol RVP;
static void ext_in(const double *v, int m, double *rho, const dfl_vol **vol)
{
    *rho = 1; *vol = NULL;
    if (m > 0 && !ISNAN(v[0])) *rho = v[0];
    if (m > 1 && v[1] > 0) {
        if (!(v[1] <= INT_MAX / 4)) Rf_error("the volatility path: too many regimes");
        int nreg = (int) v[1], rest = m - 2 - (2 * nreg - 1);
        if (nreg != v[1] || !(rest == 0 || rest == nreg)) Rf_error("the volatility path: nreg, the break dates, the standard deviations and the c of the regimes");
        const double *q = v + 2;
        RVP.nreg = nreg; RVP.breaks = q; RVP.omega = q + (nreg - 1); RVP.c = rest ? q + (2 * nreg - 1) : NULL;
        *vol = &RVP;
    }
}
/* the options of the general engine from c(c0, start, gamma0, gls, verified), c(c0, start, gamma0, gls, verified, method)
 * or c(c0, start, gamma0, gls, verified, method, rule) (gls NaN: least squares; method 0 auto, 1 the line integral with
 * the explicit kernel, 2 the inversion on paths, 3 the inversion on two lines, 4 the normal average and 5 the shift of the
 * argument with rho; rule the
 * rule of one evaluation of the paths, DFL_RULE_*), followed by the extensions of the limit (ext_in) */
static dfl_det_opts opts_in(SEXP o)
{
    int no = len(o, "the options");
    if (no < 5) Rf_error("the options are c0, start, gamma0, gls, verified and (optionally) method, rule and the extensions");
    const double *v = REAL(o);
    dfl_det_opts d; dfl_det_defaults(&d);
    d.c0 = v[0]; d.start = (int) v[1]; d.gamma0 = v[2]; d.gls = v[3]; d.verified = v[4] != 0;
    if (no >= 6) d.method = (int) v[5];
    if (no >= 7) d.rule = (int) v[6];
    if (no >= 8) ext_in(v + 7, no - 7, &d.rho, &d.vol);
    return d;
}

/* .Call("dfl_r_det", what, D, x, args, opts, shortcuts): a function of the general engine; list(value, extra, warning):
 *   "cdf" "pdf" x | args c                       "quantile" p | c x0 tol      (the formula along parabolas, dfl_det_dist,
 *   dfl_det_quantile: x0 NaN -1.5, tol NaN 1e-11; "cdf_old" "pdf_old" "quantile_old" the old functions dfl_det_dist_old,
 *   dfl_det_quantile_old, for the tests of the old engines and the normal component)
 *   "coefcdf" "coefpdf" y | c                    "coefquantile" p | c y0 tol         "coefgp" y | c N umax method tol
 *   (extra: the error estimates of the single inversion of Bao and Kan, NaN on the fixed grid)
 *   "moments" (x unused) | c pmax (extra: the error estimates)
 *   "power" cs | level statistic (0 the t-ratio, 1 the coefficient statistic)
 *   "lincdf" "linpdf" b | a c (a NaN: the law of V)   "linquantile" p | a c b0 tol
 *   "adfcdf" "adfpdf" x | c                      "adfquantile" p | c x0 tol
 *   "region" (x unused) | type par1 par2 c
 *   "ptcdf" "ptpdf" q | cbar c N umax method tol (extra: the error estimates)   "ptquantile" p | cbar N umax method tol
 *   "ptpower" cs | cbar level N umax method tol (extra: the critical values)   "ptenvelope" cs | level N umax method tol
 * (method of the point-optimal functions and coef_cdf_gp: 0 automatic, the single inversion of Bao and Kan up to c = 4, 5
 * for coef_cdf_gp, and the fixed grid beyond or where N or umax is given (> 0); 5 the single inversion; 7 the fixed grid;
 * tol NaN for 1e-12)
 *   "lmcdf" x | c      "lmquantile" p | c      "lmpower" cs | level (extra: the critical value)
 *   "mzacdf" y | c gls      "mzaquantile" p | c gls y0 tol      "msbcdf" x | c gls      "msbquantile" p | c gls
 *   "t3cdf" "t3pdf" x | c      "t3quantile" p | c x0 tol (the first seasonal t-ratio: c0, verified and the volatility path
 *   from opts)
 * (the start and gamma0 of the point-optimal functions, MZ_alpha and MSB from opts as well)
 * shortcuts: the field of dfl_det_opts (1 on, 0 off, -1 as dfl_set_shortcuts says), for "cdf", "pdf" and "quantile".
 * opts = c(c0, start, gamma0, gls, verified) where the function takes the options; the probabilities are checked by the
 * R functions. */
SEXP dfl_r_det(SEXP what, SEXP Ds, SEXP x, SEXP args, SEXP opts, SEXP shortcuts)
{
    if (!Rf_isString(what) || XLENGTH(what) != 1) Rf_error("what must be a string");
    const char *w = CHAR(STRING_ELT(what, 0));
    dfl_design D; design_in(Ds, &D);
    int n = len(x, "x"), na = len(args, "args");
    const double *a = REAL(args), *xv = REAL(x);
    dfl_det_opts o = opts_in(opts); o.shortcuts = int1(shortcuts, "shortcuts");
#define NEED(k) do { if (na < (k)) Rf_error("%s needs %d arguments", w, (k)); } while (0)
    char err[ERRLEN] = "";
    int rc = 1, nout = n, nextra = 0;
    if (!strcmp(w, "moments")) { NEED(2); nout = (int) a[1]; nextra = nout; if (nout < 1) Rf_error("p must be a positive integer"); }
    if (!strcmp(w, "ptpower") || !strcmp(w, "ptcdf") || !strcmp(w, "ptpdf") || !strcmp(w, "ptquantile") || !strcmp(w, "coefgp")) nextra = n;
    if (!strcmp(w, "lmpower")) nextra = 1;
    SEXP out = PROTECT(Rf_allocVector(REALSXP, nout)), ex = PROTECT(Rf_allocVector(REALSXP, nextra));
    double *v = REAL(out), *e = REAL(ex);
    clear_warnings();
    if (!strcmp(w, "cdf") || !strcmp(w, "pdf")) { NEED(1); rc = dfl_det_dist(w[0] == 'c' ? 2 : 1, &D, n, xv, a[0], &o, v, err, sizeof err); }
    else if (!strcmp(w, "quantile")) { NEED(3); rc = dfl_det_quantile(&D, n, xv, a[0], a[1], a[2], &o, v, err, sizeof err); }
    else if (!strcmp(w, "cdf_old") || !strcmp(w, "pdf_old")) { NEED(1); rc = dfl_det_dist_old(w[0] == 'c' ? 2 : 1, &D, n, xv, a[0], &o, v, err, sizeof err); }
    else if (!strcmp(w, "quantile_old")) { NEED(3); rc = dfl_det_quantile_old(&D, n, xv, a[0], a[1], a[2], &o, v, err, sizeof err); }
    else if (!strcmp(w, "coefcdf") || !strcmp(w, "coefpdf")) { NEED(1); rc = dfl_det_coef(w[4] == 'c' ? 2 : 1, &D, n, xv, a[0], &o, v, err, sizeof err); }
    else if (!strcmp(w, "coefquantile")) { NEED(3); rc = dfl_det_coef_quantile(&D, n, xv, a[0], a[1], a[2], &o, v, err, sizeof err); }
    else if (!strcmp(w, "coefgp")) { NEED(5); rc = dfl_det_coef_cdf_gp_x(&D, n, xv, a[0], &o, (int) a[3], (int) a[1], a[2], a[4], v, e, err, sizeof err); }
    else if (!strcmp(w, "moments")) rc = dfl_det_moments(&D, a[0], nout, &o, v, e, err, sizeof err);
    else if (!strcmp(w, "power")) { NEED(2); rc = dfl_det_local_power(&D, n, xv, a[0], (int) a[1], &o, v, err, sizeof err); }
    else if (!strcmp(w, "lincdf") || !strcmp(w, "linpdf")) { NEED(2); rc = dfl_det_lin(w[3] == 'c' ? 2 : 1, &D, n, xv, a[0], a[1], &o, v, err, sizeof err); }
    else if (!strcmp(w, "linquantile")) {
        NEED(4); rc = 0;
        for (int k = 0; k < n && !rc; k++) rc = dfl_det_lin_quantile(&D, xv[k], a[0], a[1], a[2], a[3], &o, &v[k], err, sizeof err);
    } else if (!strcmp(w, "adfcdf") || !strcmp(w, "adfpdf")) { NEED(1); rc = dfl_det_adfmax(w[3] == 'c' ? 2 : 1, &D, n, xv, a[0], &o, v, err, sizeof err); }
    else if (!strcmp(w, "adfquantile")) {
        NEED(3); rc = 0;
        for (int k = 0; k < n && !rc; k++) rc = dfl_det_adfmax_quantile(&D, xv[k], a[0], a[1], a[2], &o, &v[k], err, sizeof err);
    } else if (!strcmp(w, "region")) {
        NEED(4); double par[2] = {a[1], a[2]};
        if (nout != 1) Rf_error("region: one value");
        rc = dfl_det_region(&D, (int) a[0], par, a[3], &o, v, err, sizeof err);
    } else if (!strcmp(w, "ptcdf") || !strcmp(w, "ptpdf")) { NEED(6); rc = dfl_det_pt_start(w[2] == 'c' ? 2 : 1, &D, n, xv, a[0], a[1], o.start, o.gamma0, (int) a[4], (int) a[2], a[3], a[5], v, e, err, sizeof err); }
    else if (!strcmp(w, "ptquantile")) {
        NEED(5); rc = 0;
        for (int k = 0; k < n && !rc; k++) rc = dfl_det_pt_quantile_start(&D, xv[k], a[0], o.start, o.gamma0, (int) a[3], (int) a[1], a[2], a[4], &v[k], &e[k], err, sizeof err);
    } else if (!strcmp(w, "ptpower")) {
        NEED(6); rc = 0;
        for (int k = 0; k < n && !rc; k++) rc = dfl_det_pt_power_start(&D, a[0], xv[k], a[1], o.start, o.gamma0, (int) a[4], (int) a[2], a[3], a[5], &e[k], &v[k], err, sizeof err);
    } else if (!strcmp(w, "ptenvelope")) { NEED(5); rc = dfl_det_pt_envelope_start(&D, n, xv, a[0], o.start, o.gamma0, (int) a[3], (int) a[1], a[2], a[4], v, err, sizeof err); }
    else if (!strcmp(w, "t3cdf") || !strcmp(w, "t3pdf")) { NEED(1); rc = dfl_hegy_t3(w[2] == 'c' ? 2 : 1, &D, n, xv, a[0], &o, v, err, sizeof err); }
    else if (!strcmp(w, "t3quantile")) { NEED(3); rc = dfl_hegy_t3_quantile(&D, n, xv, a[0], a[1], a[2], &o, v, err, sizeof err); }
    else if (!strcmp(w, "lmcdf")) { NEED(1); rc = dfl_det_lm_cdf(&D, n, xv, a[0], v, err, sizeof err); }
    else if (!strcmp(w, "lmquantile")) {
        NEED(1); rc = 0;
        for (int k = 0; k < n && !rc; k++) rc = dfl_det_lm_quantile(&D, xv[k], a[0], &v[k], err, sizeof err);
    } else if (!strcmp(w, "lmpower")) { NEED(1); rc = dfl_det_lm_power(&D, n, xv, a[0], e, v, err, sizeof err); }
    else if (!strcmp(w, "mzacdf")) { NEED(2); rc = dfl_det_mza_cdf(&D, n, xv, a[0], a[1], &o, v, err, sizeof err); }
    else if (!strcmp(w, "mzaquantile")) {
        NEED(4); rc = 0;
        for (int k = 0; k < n && !rc; k++) rc = dfl_det_mza_quantile(&D, xv[k], a[0], a[1], a[2], a[3], &o, &v[k], err, sizeof err);
    } else if (!strcmp(w, "msbcdf")) { NEED(2); rc = dfl_det_msb_cdf_start(&D, n, xv, a[0], a[1], o.start, o.gamma0, v, err, sizeof err); }
    else if (!strcmp(w, "msbquantile")) {
        NEED(2); rc = 0;
        for (int k = 0; k < n && !rc; k++) rc = dfl_det_msb_quantile_start(&D, xv[k], a[0], a[1], o.start, o.gamma0, &v[k], err, sizeof err);
    } else Rf_error("unknown function %s of the general engine", w);
#undef NEED
    engine_error(rc, err);
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 3));
    SET_VECTOR_ELT(res, 0, out); SET_VECTOR_ELT(res, 1, ex); SET_VECTOR_ELT(res, 2, mkstr(dfl_det_warning()));
    UNPROTECT(3);
    return res;
}

/* .Call("dfl_r_each", what, x, law, D, c, vol, opts, shortcuts): many laws in one call, one thread a law (dfl_det_dist_each,
 * dfl_det_quantile_each): the distribution function ("cdf") or the quantile ("quantile") at x[i] of the law number law[i]
 * (an integer, from 1) of the m laws; D, c and vol are lists of length 1 (the same for all laws) or m: the designs, the c
 * (a double vector, one value or one per regime) and the volatility paths (NULL, or a list with the elements breaks and
 * omega); opts the 4 x m matrix of c0, the start, gamma0 and gls (NaN: least squares); shortcuts as
 * in dfl_r_det, one for all laws.  list(value, warning) */
SEXP dfl_r_each(SEXP what, SEXP x, SEXP law, SEXP Ds, SEXP cs, SEXP vols, SEXP opts, SEXP shortcuts)
{
    if (!Rf_isString(what) || XLENGTH(what) != 1) Rf_error("what must be a string");
    const char *w = CHAR(STRING_ELT(what, 0));
    int quantile = !strcmp(w, "quantile");
    if (!quantile && strcmp(w, "cdf")) Rf_error("unknown function %s of many laws", w);
    int n = len(x, "x"), sh = int1(shortcuts, "shortcuts");
    SEXP dm = Rf_getAttrib(opts, R_DimSymbol);
    if (!Rf_isReal(opts) || !Rf_isInteger(dm) || XLENGTH(dm) != 2 || INTEGER(dm)[0] != 4) Rf_error("the options must be a double matrix of four rows");
    int m = INTEGER(dm)[1];
    if (!Rf_isInteger(law) || XLENGTH(law) != n) Rf_error("law must be an integer vector of the length of x");
    for (int i = 0; i < n; i++) if (INTEGER(law)[i] < 1 || INTEGER(law)[i] > m) Rf_error("law must number the laws");
    SEXP lists[3] = {Ds, cs, vols};
    for (int j = 0; j < 3; j++) if (!Rf_isNewList(lists[j]) || !(XLENGTH(lists[j]) == 1 || XLENGTH(lists[j]) == m)) Rf_error("the designs, c and the volatility paths must be lists of length 1 or of one element a law");
    int nD = (int) XLENGTH(Ds), nc = (int) XLENGTH(cs), nv = (int) XLENGTH(vols);
    dfl_design *D = (dfl_design *) R_alloc(nD, sizeof(dfl_design));
    for (int j = 0; j < nD; j++) design_in(VECTOR_ELT(Ds, j), &D[j]);
    /* c, the options and the path of each law (the arrays are R's, held by the arguments) */
    double *c1 = (double *) R_alloc(m, sizeof(double)); const double *op = REAL(opts);
    dfl_vol *V = (dfl_vol *) R_alloc(m, sizeof(dfl_vol)); dfl_det_opts *ol = (dfl_det_opts *) R_alloc(m, sizeof(dfl_det_opts));
    for (int j = 0; j < m; j++) {
        SEXP c = VECTOR_ELT(cs, nc == 1 ? 0 : j), v = VECTOR_ELT(vols, nv == 1 ? 0 : j);
        int k = len(c, "c");
        if (k < 1) Rf_error("c must have a value");
        dfl_det_defaults(&ol[j]); ol[j].shortcuts = sh;
        c1[j] = REAL(c)[0]; ol[j].c0 = op[4 * j]; ol[j].start = (int) op[4 * j + 1]; ol[j].gamma0 = op[4 * j + 2]; ol[j].gls = op[4 * j + 3];
        if (Rf_isNull(v)) { if (k != 1) Rf_error("c must be a number without a volatility path"); continue; }
        if (!Rf_isNewList(v)) Rf_error("a volatility path must be a list");
        SEXP br = getel(v, "breaks"), om = getel(v, "omega");
        int nb = len(br, "the break dates"), no = len(om, "omega");
        if (no < 1 || nb != no - 1 || !(k == 1 || k == no)) Rf_error("the volatility path: nreg - 1 break dates, nreg standard deviations and one c or nreg");
        V[j].nreg = no; V[j].breaks = REAL(br); V[j].omega = REAL(om); V[j].c = k > 1 ? REAL(c) : NULL; ol[j].vol = &V[j];
    }
    /* the laws of the points */
    const dfl_design **Dp = (const dfl_design **) R_alloc(n, sizeof(dfl_design *));
    double *cc = (double *) R_alloc(n, sizeof(double)); dfl_det_opts *o = (dfl_det_opts *) R_alloc(n, sizeof(dfl_det_opts));
    for (int i = 0; i < n; i++) { int j = INTEGER(law)[i] - 1; Dp[i] = &D[nD == 1 ? 0 : j]; cc[i] = c1[j]; o[i] = ol[j]; }
    SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
    char err[ERRLEN] = "";
    clear_warnings();
    int rc = quantile ? dfl_det_quantile_each(n, Dp, REAL(x), cc, o, REAL(out), err, sizeof err)
                      : dfl_det_dist_each(2, n, Dp, REAL(x), cc, o, REAL(out), err, sizeof err);
    engine_error(rc, err);
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(res, 0, out); SET_VECTOR_ELT(res, 1, mkstr(dfl_det_warning()));
    UNPROTECT(2);
    return res;
}

/* the computation of the router: spec = list(D, model, start, g0, gls), D a design list or NULL (a classical case: the
 * model 1 to 4 with its start) */
static void spec_in(SEXP s, dfl_spec *S, dfl_design *D)
{
    if (!Rf_isNewList(s) || XLENGTH(s) != 5) Rf_error("spec must be a list of five elements");
    SEXP d = VECTOR_ELT(s, 0);
    if (Rf_isNull(d)) S->D = NULL; else { design_in(d, D); S->D = D; }
    S->model = int1(VECTOR_ELT(s, 1), "model"); S->start = int1(VECTOR_ELT(s, 2), "start");
    S->g0 = num1(VECTOR_ELT(s, 3), "g0"); S->gls = num1(VECTOR_ELT(s, 4), "gls");
}

/* .Call("dfl_r_route", what, x, spec, args, engine, shortcuts): the router (engine 0 auto, 1 classical, 2 general; with a classical
 * case and engine auto the R functions take the classical engine's own entry points where a method other than 0 or the
 * checked computation is asked for); list(value, the warnings, a character vector):
 *   "cdf" "pdf" x | args c c0 method verified          "icdf" p | c c0 tol method
 *   "cdfx" "pdfx" x | c c0 method verified rho nreg breaks omega c, "icdfx" p | c c0 tol method rho nreg breaks omega c:
 *   with the extensions of the limit (dfl_engine_dist_ext, dfl_engine_icdf_ext; method 0 auto, 1 line, 2 double, 3
 *   contour, 4 paths, 8 lines, 9 mixture, 10 shift)
 *   (these are the formula along parabolas with rho = 1, where engine and method must be 0; the names with the suffix
 *   "_old", "cdf_old" ... "icdfx_old", call the old functions dfl_engine_dist_old ... dfl_engine_icdf_ext_old, the router's
 *   choice of engine and method as before, for the R functions ltratio_cdf_old ... of the tests of the old engines and
 *   for the normal component)
 *   "mom" (x unused) | c c0 pmax [imethod tol verified]           "coefmom" (x unused) | c c0 pmax imethod tol
 *   "coef" y | c c0 [imethod tol verified]       "coefq" p | c c0 tol [imethod verified]     "coefpdf" y | c c0 imethod tol verified
 *   "lin" b | a model c cbar [imethod tol verified] (spec unused)   "lind" b | a c imethod tol verified (the design of spec)
 *   "env" cs | model alpha [imethod tol verified] (spec unused)
 * imethod (dfl_inv_opts): 0 automatic (the single inversion of Bao and Kan, the moments from jets, in their cases and
 * regions), 5 forces them, 6 the engines' computation of before, 1-4 the representations of the coefficient statistic; tol
 * NaN for the default; the error estimates of these functions are the third element of the list (NaN where the engines
 * computed)
 *   "adf" "adfpdf" x | c               "region" (x unused) | type par1 par2 c
 * shortcuts: 1 on, 0 off, -1 as dfl_set_shortcuts says, for "cdfx", "pdfx", "icdfx" (the router's calls have no field for
 * it: set for the calling thread around the engine's call only, which returns on every way out, before any error of R).
 * The warnings: where a computation of a classical case with engine auto takes the classical engine's one evaluation
 * in a regime in which it is known to be brittle, the message of dfl_brittle (as the classical entry points give it);
 * dfl_warning; dfl_det_warning. */
SEXP dfl_r_route(SEXP what, SEXP x, SEXP spec, SEXP args, SEXP engine, SEXP shortcuts)
{
    if (!Rf_isString(what) || XLENGTH(what) != 1) Rf_error("what must be a string");
    char wb[32]; snprintf(wb, sizeof wb, "%s", CHAR(STRING_ELT(what, 0)));
    /* (the old functions: the suffix "_old") */
    int old = 0; size_t wl = strlen(wb);
    if (wl > 4 && !strcmp(wb + wl - 4, "_old")) { old = 1; wb[wl - 4] = 0; }
    const char *w = wb;
    dfl_spec S; dfl_design D; spec_in(spec, &S, &D);
    int n = len(x, "x"), na = len(args, "args"), eng = int1(engine, "engine"), sh = int1(shortcuts, "shortcuts");
    const double *a = REAL(args), *xv = REAL(x);
#define NEED(k) do { if (na < (k)) Rf_error("%s needs %d arguments", w, (k)); } while (0)
    char err[ERRLEN] = "";
    int rc = 1, nout = n;
    if (!strcmp(w, "mom") || !strcmp(w, "coefmom")) { NEED(3); nout = (int) a[2]; if (nout < 1) Rf_error("p must be a positive integer"); }
    if (!strcmp(w, "region")) nout = 1;
    SEXP out = PROTECT(Rf_allocVector(REALSXP, nout)), eo = PROTECT(Rf_allocVector(REALSXP, nout));
    double *v = REAL(out), *ev = REAL(eo);
    for (int k = 0; k < nout; k++) ev[k] = NAN;
    /* the options of the single inversion from the trailing arguments from position k0 (dfl_inv_opts) */
#define IOPTS(k0) do { dfl_inv_defaults(&io); if (na > (k0)) io.method = (int) a[k0]; if (na > (k0) + 1) io.tol = a[(k0) + 1]; if (na > (k0) + 2) io.verified = a[(k0) + 2] != 0; } while (0)
    dfl_inv_opts io;
    /* the classical case of the computation (spec->D NULL), for the warnings of its brittle regimes */
    int cls = S.D == NULL && eng == DFL_ENGINE_AUTO && S.model >= 1 && S.model <= 4, stat = S.start == 2;
    double g0 = stat ? 0.0 : S.g0, gls = S.model == 4 ? DFL_CBAR_GLS : NAN;
    const char *bm[64]; int nb = 0;
    clear_warnings();
    if (!strcmp(w, "cdf") || !strcmp(w, "pdf")) {
        NEED(4); int kind = w[0] == 'c' ? 2 : 1, me = (int) a[2], ve = a[3] != 0;
        rc = (old ? dfl_engine_dist_old : dfl_engine_dist)(kind, n, xv, &S, a[0], a[1], eng, me, ve, v, err, sizeof err);
        if (!rc && old && cls && me == 0 && !ve) {
            /* (the points of the classical engine, as merged_dist of dfl_det_route.c chooses them) */
            int any = 0;
            for (int k = 0; k < n && !any; k++) {
                if (!isfinite(xv[k])) continue;
                if (dfl_autoengine(DFL_F_DIST, S.model, stat, g0, gls, a[0], a[1], xv[k]) == DFL_ENGINE_CLASSICAL) any = 1;
                else if (v[k] < 1e-3 && dfl_automethod(S.model, a[0], a[1], g0, stat, xv[k]) == 2) any = 1;
            }
            if (any) bm[nb] = dfl_brittle(kind, S.model, a[0], a[1], g0, stat, 0), nb += bm[nb] != NULL;
        }
    } else if (!strcmp(w, "cdfx") || !strcmp(w, "pdfx")) {
        NEED(4); double rho; const dfl_vol *vol; ext_in(a + 4, na - 4, &rho, &vol);
        dfl_shortcuts_thread(sh);
        rc = (old ? dfl_engine_dist_ext_old : dfl_engine_dist_ext)(w[0] == 'c' ? 2 : 1, n, xv, &S, a[0], a[1], eng, (int) a[2], a[3] != 0, vol, rho, v, err, sizeof err);
        dfl_shortcuts_thread(-1);
    } else if (!strcmp(w, "icdfx")) {
        NEED(4); double rho; const dfl_vol *vol; ext_in(a + 4, na - 4, &rho, &vol);
        dfl_shortcuts_thread(sh);
        rc = (old ? dfl_engine_icdf_ext_old : dfl_engine_icdf_ext)(n, xv, &S, a[0], a[1], eng, (int) a[3], a[2], vol, rho, v, err, sizeof err);
        dfl_shortcuts_thread(-1);
    } else if (!strcmp(w, "icdf")) {
        NEED(4);
        rc = (old ? dfl_engine_icdf_old : dfl_engine_icdf)(n, xv, &S, a[0], a[1], eng, (int) a[3], a[2], v, err, sizeof err);
        if (!rc && old && cls && a[3] == 0 && dfl_autoengine(DFL_F_ICDF, S.model, stat, g0, gls, a[0], a[1], 0.0) == DFL_ENGINE_CLASSICAL) {
            bm[nb] = dfl_brittle(2, S.model, a[0], a[1], g0, stat, 0); nb += bm[nb] != NULL;
        }
    } else if (!strcmp(w, "mom")) { IOPTS(3); rc = dfl_engine_mom_x(nout, &S, a[0], a[1], eng, &io, v, ev, err, sizeof err); }
    else if (!strcmp(w, "coefmom")) { IOPTS(3); rc = dfl_engine_coef_mom(nout, &S, a[0], a[1], eng, &io, v, ev, err, sizeof err); }
    else if (!strcmp(w, "coefpdf")) { NEED(2); IOPTS(2); rc = dfl_engine_coef_pdf(n, xv, &S, a[0], a[1], eng, &io, v, ev, err, sizeof err); }
    else if (!strcmp(w, "coef") || !strcmp(w, "coefq")) {
        NEED(2);
        if (w[4] == 'q') {
            NEED(3); dfl_inv_defaults(&io); if (na > 3) io.method = (int) a[3]; if (na > 4) io.verified = a[4] != 0;
            rc = dfl_engine_coef_icdf_x(n, xv, &S, a[0], a[1], eng, a[2], &io, v, ev, err, sizeof err);
        } else { IOPTS(2); rc = dfl_engine_coef_x(n, xv, &S, a[0], a[1], eng, &io, v, ev, err, sizeof err); }
        /* (where the engines computed: the t-ratio at 0 with the null value c0 + y) */
        if (!rc && cls && !io.verified && !dfl_inv_takes(&S, a[0], a[1], eng, io.method)) {
            /* (the t-ratio at 0 with the null value c0 + y: its engine and its brittle regime at each y, or at each
             * quantile) */
            for (int k = 0; k < n && nb < 64; k++) {
                double y = w[4] == 'q' ? v[k] : xv[k], c0y = a[1] + y;
                if (!isfinite(y) || dfl_autoengine(DFL_F_DIST, S.model, stat, g0, gls, a[0], c0y, 0.0) != DFL_ENGINE_CLASSICAL) continue;
                const char *m = dfl_brittle(2, S.model, a[0], c0y, g0, stat, 0);
                if (!m) continue;
                int seen = 0; for (int j = 0; j < nb; j++) if (!strcmp(bm[j], m)) seen = 1;
                /* (dfl_brittle writes into one buffer of its own: the message is copied below before the next call) */
                if (!seen) { char *cp = R_alloc(strlen(m) + 1, 1); strcpy(cp, m); bm[nb++] = cp; }
            }
        }
    } else if (!strcmp(w, "lin")) {
        NEED(4); IOPTS(4); dfl_spec S1 = {NULL, (int) a[1], 0, 0.0, NAN};
        rc = dfl_engine_lincdf_x(n, xv, a[0], &S1, a[2], a[3], eng, &io, v, ev, err, sizeof err);
    } else if (!strcmp(w, "lind")) { NEED(2); IOPTS(2); rc = dfl_engine_lincdf_x(n, xv, a[0], &S, a[1], NAN, eng, &io, v, ev, err, sizeof err); }
    else if (!strcmp(w, "env")) { NEED(2); IOPTS(2); rc = dfl_engine_envelope_x(n, xv, (int) a[0], a[1], eng, &io, v, ev, err, sizeof err); }
    else if (!strcmp(w, "adf") || !strcmp(w, "adfpdf")) { NEED(1); rc = dfl_engine_adfmax(w[3] == 'p' ? 1 : 2, n, xv, &S, a[0], eng, v, err, sizeof err); }
    else if (!strcmp(w, "region")) { NEED(4); double par[2] = {a[1], a[2]}; rc = dfl_engine_region((int) a[0], par, &S, a[3], eng, v, err, sizeof err); }
    else Rf_error("unknown function %s of the router", w);
#undef NEED
#undef IOPTS
    engine_error(rc, err);
    const char *w1 = dfl_warning(), *w2 = dfl_det_warning();
    int nw = nb + (w1 != NULL) + (w2 != NULL);
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 3)), ws = PROTECT(Rf_allocVector(STRSXP, nw));
    int j = 0;
    for (int i = 0; i < nb; i++) SET_STRING_ELT(ws, j++, Rf_mkChar(bm[i]));
    if (w1) SET_STRING_ELT(ws, j++, Rf_mkChar(w1));
    if (w2) SET_STRING_ELT(ws, j++, Rf_mkChar(w2));
    SET_VECTOR_ELT(res, 0, out); SET_VECTOR_ELT(res, 1, ws); SET_VECTOR_ELT(res, 2, eo);
    UNPROTECT(4);
    return res;
}

/* .Call("dfl_r_check", model, c, c0, g0, stat): the message of the classical engine's checks of the arguments
 * (dfl_check_args), "" where it accepts them; for the R side's choice of the engine of a design that is a classical
 * case */
SEXP dfl_r_check(SEXP model, SEXP c, SEXP c0, SEXP g0, SEXP stat)
{
    char err[ERRLEN] = "";
    int rc = dfl_check_args(int1(model, "model"), num1(c, "c"), num1(c0, "c0"), num1(g0, "g0"), int1(stat, "stat") != 0, err, sizeof err);
    return mkstr(rc ? (err[0] ? err : "the classical engine refuses the arguments") : "");
}

/* .Call("dfl_r_profile", y, D, lags, residuals): the variance profile of the series y for the design D, one regime per
 * observation (dfl_variance_profile; residuals 0 DFL_PROFILE_NULL, the unit root imposed, 1 DFL_PROFILE_LEVEL): list(the
 * n - 1 break dates t/n, the n standard deviations scaled as a volatility path has them) */
SEXP dfl_r_profile(SEXP y, SEXP Ds, SEXP lags, SEXP residuals)
{
    dfl_design D; design_in(Ds, &D);
    int n = len(y, "y"), k = int1(lags, "lags"), res = int1(residuals, "residuals");
    SEXP br = PROTECT(Rf_allocVector(REALSXP, n > 1 ? n - 1 : 0)), om = PROTECT(Rf_allocVector(REALSXP, n));
    char err[ERRLEN] = "";
    clear_warnings();
    int rc = dfl_variance_profile(n, REAL(y), &D, k, res, REAL(br), REAL(om), err, sizeof err);
    engine_error(rc, err);
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, br); SET_VECTOR_ELT(out, 1, om);
    UNPROTECT(3);
    return out;
}

/* .Call("dfl_r_empty_caches"): frees the cached prepared designs, paths and refined lines of the general engine */
SEXP dfl_r_empty_caches(void)
{
    dfl_det_empty_caches();
    return R_NilValue;
}
