/* dflimit_r.c: the R gateway to the classical engine (the files of src/ other than dflimit_r.c, dflimit_r_det.c and
 * dflimit_r.h are copied from c/ of dflimit-matlab by tools/sync-engine.sh and are not edited here).  Plain .Call entry
 * points, registered in R_init_dflimit (also those of the general engine and of the router, in dflimit_r_det.c); the R
 * functions in R/ check and convert the arguments (the case code to the model and the start, the method name to its
 * number), this file checks their types again and calls the engine.
 *
 * The engine runs its own worker threads (dfl_threads.c); no R API is called while it runs: the inputs are copied
 * and the outputs allocated before the call, and an error of the engine (a return code with a message in err[])
 * becomes an R error on the main thread after the call has returned.  Scratch space is taken with R_alloc, which R
 * releases also when an error is raised. */
#include "dflimit_r.h"
#include <R_ext/Rdynload.h>

/* .Call("dfl_r_dist", kind, x, model, c, c0, g0, stat, method, verified): list(value, nstatus, the brittle-regime message
 * of the one-evaluation default, "" if none, the warning of the points that the line integral refused, dfl_warning, ""
 * if none) */
static SEXP dfl_r_dist(SEXP kind, SEXP x, SEXP model, SEXP c, SEXP c0, SEXP g0, SEXP stat, SEXP method, SEXP verified)
{
    int n = len(x, "x"), ns = 0, k = int1(kind, "kind"), m = int1(model, "model"), st = int1(stat, "stat"), me = int1(method, "method"), ve = int1(verified, "verified");
    double cc = num1(c, "c"), cc0 = num1(c0, "c0"), gg0 = num1(g0, "g0");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
    char err[ERRLEN] = "";
    dfl_double_opts dv; dfl_double_defaults(&dv); dv.verified = ve != 0;
    int rc = dfl_dist(k, n, REAL(x), m, cc, cc0, gg0, st != 0, me, NULL, &dv, REAL(out), &ns, err, sizeof err);
    engine_error(rc, err);
    const char *bm = ve ? NULL : dfl_brittle(k, m, cc, cc0, gg0, st != 0, me), *wm = dfl_warning();
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 4));
    SET_VECTOR_ELT(res, 0, out);
    SET_VECTOR_ELT(res, 1, Rf_ScalarInteger(ns));
    SET_VECTOR_ELT(res, 2, Rf_mkString(bm ? bm : ""));
    SET_VECTOR_ELT(res, 3, Rf_mkString(wm ? wm : ""));
    UNPROTECT(2);
    return res;
}

/* .Call("dfl_r_icdf", p, model, c, c0, g0, stat, method, tol, verified): list(q, F, iter, conv, message, the warning of
 * the points that the line integral refused) */
static SEXP dfl_r_icdf(SEXP p, SEXP model, SEXP c, SEXP c0, SEXP g0, SEXP stat, SEXP method, SEXP tol, SEXP verified)
{
    int n = len(p, "p"), m = int1(model, "model"), st = int1(stat, "stat"), me = int1(method, "method"), ve = int1(verified, "verified");
    double cc = num1(c, "c"), cc0 = num1(c0, "c0"), gg0 = num1(g0, "g0"), tl = num1(tol, "tol");
    SEXP q = PROTECT(Rf_allocVector(REALSXP, n)), F = PROTECT(Rf_allocVector(REALSXP, n));
    SEXP it = PROTECT(Rf_allocVector(INTSXP, n)), cv = PROTECT(Rf_allocVector(LGLSXP, n));
    char err[ERRLEN] = "";
    dfl_double_opts dv; dfl_double_defaults(&dv); dv.verified = ve != 0;
    int rc = dfl_icdf(n, REAL(p), m, cc, cc0, gg0, st != 0, me, tl, NULL, &dv, REAL(q), REAL(F), INTEGER(it), LOGICAL(cv), err, sizeof err);
    engine_error(rc, err);
    const char *bm = ve ? NULL : dfl_brittle(2, m, cc, cc0, gg0, st != 0, me), *wm = dfl_warning();
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 6));
    SET_VECTOR_ELT(res, 0, q); SET_VECTOR_ELT(res, 1, F); SET_VECTOR_ELT(res, 2, it); SET_VECTOR_ELT(res, 3, cv);
    SET_VECTOR_ELT(res, 4, Rf_mkString(bm ? bm : ""));
    SET_VECTOR_ELT(res, 5, Rf_mkString(wm ? wm : ""));
    UNPROTECT(5);
    return res;
}

/* .Call("dfl_r_moments", pmax, model, c, c0, g0, stat): list(m, err) */
static SEXP dfl_r_moments(SEXP pmax, SEXP model, SEXP c, SEXP c0, SEXP g0, SEXP stat)
{
    int p = int1(pmax, "p"), m = int1(model, "model"), st = int1(stat, "stat");
    if (p < 1) Rf_error("p must be a positive integer");
    double cc = num1(c, "c"), cc0 = num1(c0, "c0"), gg0 = num1(g0, "g0");
    SEXP mo = PROTECT(Rf_allocVector(REALSXP, p)), e = PROTECT(Rf_allocVector(REALSXP, p));
    char err[ERRLEN] = "";
    int rc = dfl_moments(m, cc, cc0, gg0, st != 0, p, REAL(mo), REAL(e), err, sizeof err);
    engine_error(rc, err);
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(res, 0, mo); SET_VECTOR_ELT(res, 1, e);
    UNPROTECT(3);
    return res;
}

/* .Call("dfl_r_adfmax", kind, x, model, c, stat): list(value, err, status) */
static SEXP dfl_r_adfmax(SEXP kind, SEXP x, SEXP model, SEXP c, SEXP stat)
{
    int n = len(x, "x"), k = int1(kind, "kind"), m = int1(model, "model"), st = int1(stat, "stat");
    double cc = num1(c, "c");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, n)), er = PROTECT(Rf_allocVector(REALSXP, n)), su = PROTECT(Rf_allocVector(INTSXP, n));
    dfl_double_info *info = (dfl_double_info *) R_alloc((size_t) n + 1, sizeof(dfl_double_info));
    char err[ERRLEN] = "";
    int rc = dfl_adfmax(k, n, REAL(x), m, cc, st != 0, NULL, REAL(out), info, err, sizeof err);
    engine_error(rc, err);
    for (int j = 0; j < n; j++) { REAL(er)[j] = info[j].err; INTEGER(su)[j] = info[j].status; }
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 3));
    SET_VECTOR_ELT(res, 0, out); SET_VECTOR_ELT(res, 1, er); SET_VECTOR_ELT(res, 2, su);
    UNPROTECT(4);
    return res;
}

/* .Call("dfl_r_region", type, par, v0, brks, c): list(P, err, status) */
static SEXP dfl_r_region(SEXP type, SEXP par, SEXP v0, SEXP brks, SEXP c)
{
    int t = int1(type, "type"), nb = len(brks, "brks");
    if (len(par, "par") != 2) Rf_error("par must have two elements");
    double vv0 = num1(v0, "v0"), cc = num1(c, "c"), P = NA_REAL;
    dfl_double_info info;
    char err[ERRLEN] = "";
    int rc = dfl_region(t, REAL(par), vv0, nb, REAL(brks), cc, NULL, &P, &info, err, sizeof err);
    engine_error(rc, err);
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 3));
    SET_VECTOR_ELT(res, 0, Rf_ScalarReal(P)); SET_VECTOR_ELT(res, 1, Rf_ScalarReal(info.err)); SET_VECTOR_ELT(res, 2, Rf_ScalarInteger(info.status));
    UNPROTECT(1);
    return res;
}

/* .Call("dfl_r_autoengine", f, model, stat, g0, gls, c, c0, x): the engine of the router's rule (dfl_autoengine: 1 the
 * classical engine, 2 the general engine) */
static SEXP dfl_r_autoengine(SEXP f, SEXP model, SEXP stat, SEXP g0, SEXP gls, SEXP c, SEXP c0, SEXP x)
{
    return Rf_ScalarInteger(dfl_autoengine(int1(f, "f"), int1(model, "model"), int1(stat, "stat"), num1(g0, "g0"), num1(gls, "gls"),
                                           num1(c, "c"), num1(c0, "c0"), num1(x, "x")));
}

/* .Call("dfl_r_lincdf", b, a, model, c, cbar): P(U - aV <= b) (a = NaN: P(V <= b)) */
static SEXP dfl_r_lincdf(SEXP b, SEXP a, SEXP model, SEXP c, SEXP cbar)
{
    int n = len(b, "b"), m = int1(model, "model");
    double aa = num1(a, "a"), cc = num1(c, "c"), cb = num1(cbar, "cbar");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
    char err[ERRLEN] = "";
    int rc = dfl_lincdf(n, REAL(b), aa, m, cc, cb, NULL, REAL(out), err, sizeof err);
    engine_error(rc, err);
    UNPROTECT(1);
    return out;
}

/* .Call("dfl_r_envelope", c, model, alpha): the power envelope at the points c */
static SEXP dfl_r_envelope(SEXP c, SEXP model, SEXP alpha)
{
    int n = len(c, "c"), m = int1(model, "model");
    double al = num1(alpha, "alpha");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
    char err[ERRLEN] = "";
    int rc = dfl_power_envelope(n, REAL(c), m, al, NULL, REAL(out), err, sizeof err);
    engine_error(rc, err);
    UNPROTECT(1);
    return out;
}

/* .Call("dfl_r_threads", n): the number of worker threads, after setting it to n (NULL: unchanged) */
static SEXP dfl_r_threads(SEXP n)
{
    if (!Rf_isNull(n)) { int k = int1(n, "n"); if (k < 1) Rf_error("n must be a positive integer"); dfl_set_nworkers(k); }
    return Rf_ScalarInteger(dfl_nworkers());
}

/* .Call("dfl_r_shortcuts", on): whether the shortcuts of the t-ratio's functions are on (dfl_set_shortcuts), before setting
 * them to on (0 or 1; NULL: unchanged) */
static SEXP dfl_r_shortcuts(SEXP on)
{
    int old = dfl_shortcuts() != 0;
    if (!Rf_isNull(on)) dfl_set_shortcuts(int1(on, "on") != 0);
    return Rf_ScalarLogical(old);
}

static const R_CallMethodDef call_methods[] = {
    {"dfl_r_dist", (DL_FUNC) &dfl_r_dist, 9},
    {"dfl_r_icdf", (DL_FUNC) &dfl_r_icdf, 9},
    {"dfl_r_moments", (DL_FUNC) &dfl_r_moments, 6},
    {"dfl_r_adfmax", (DL_FUNC) &dfl_r_adfmax, 5},
    {"dfl_r_region", (DL_FUNC) &dfl_r_region, 5},
    {"dfl_r_autoengine", (DL_FUNC) &dfl_r_autoengine, 8},
    {"dfl_r_lincdf", (DL_FUNC) &dfl_r_lincdf, 5},
    {"dfl_r_envelope", (DL_FUNC) &dfl_r_envelope, 3},
    {"dfl_r_threads", (DL_FUNC) &dfl_r_threads, 1},
    {"dfl_r_shortcuts", (DL_FUNC) &dfl_r_shortcuts, 1},
    {"dfl_r_design", (DL_FUNC) &dfl_r_design, 6},
    {"dfl_r_regmat", (DL_FUNC) &dfl_r_regmat, 2},
    {"dfl_r_jumps", (DL_FUNC) &dfl_r_jumps, 1},
    {"dfl_r_det", (DL_FUNC) &dfl_r_det, 6},
    {"dfl_r_each", (DL_FUNC) &dfl_r_each, 8},
    {"dfl_r_route", (DL_FUNC) &dfl_r_route, 6},
    {"dfl_r_check", (DL_FUNC) &dfl_r_check, 5},
    {"dfl_r_profile", (DL_FUNC) &dfl_r_profile, 4},
    {"dfl_r_empty_caches", (DL_FUNC) &dfl_r_empty_caches, 0},
    {NULL, NULL, 0}
};

void R_init_dflimit(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
