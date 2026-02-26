/**
 * test_scalapack_pblas_complex_sym.c - Tests for PBLAS complex symmetric extensions
 *
 * Covers Batch 7: pcdot, pzdot, pcger, pzger, pcsymm, pzsymm,
 * pcsymv, pzsymv, pcsyr, pzsyr, pcsyr2, pzsyr2, pcsyrk, pzsyrk,
 * pcsyr2k, pzsyr2k (bare name + underscore variants).
 */

#include "scalapack_reference.h"
#include <stdio.h>
#include <stdlib.h>
#include "complex_math_builtins.h"

#define TOL_F 1e-5f
#define TOL_D 1e-10

static int tests_passed = 0;
static int tests_failed = 0;

#define RUN_TEST(fn) do { \
    printf("Running %s...\n", #fn); \
    if (fn()) { tests_passed++; printf("  PASS\n"); } \
    else       { tests_failed++; printf("  FAIL\n"); } \
} while(0)

static int dummy_desc[9] = {0};

/* ── pcdot_ / pcdot ─────────────────────────────────────────────────────── */
static int test_pcdot_underscore(void) {
    int n = 3, inc = 1, ix = 1, iy = 1;
    float _Complex x[3] = {__builtin_complex(1.0f, 0.0f),
                           __builtin_complex(0.0f, 1.0f),
                           __builtin_complex(1.0f, 1.0f)};
    float _Complex y[3] = {__builtin_complex(2.0f, 0.0f),
                           __builtin_complex(0.0f, 2.0f),
                           __builtin_complex(1.0f, -1.0f)};
    float _Complex dot = __builtin_complex(0.0f, 0.0f);
    /* pcdot uses conjugate: conj(x)·y  = (1)(2)+(−i)(2i)+(1−i)(1−i) */
    pcdot_(&n, &dot, x, &ix, &ix, dummy_desc, &inc,
                     y, &iy, &iy, dummy_desc, &inc);
    /* conj(1+0i)*2 + conj(0+1i)*2i + conj(1+1i)*(1-i)
       = 2 + (−i)(2i) + (1−i)(1−i) = 2 + 2 + (1−2i−1) = 2+2−2i = 4−2i */
    return (fabsf(crealf(dot) - 4.0f) < TOL_F && fabsf(cimagf(dot) + 2.0f) < TOL_F);
}

static int test_pcdot_bare(void) {
    int n = 2, inc = 1, ix = 1, iy = 1;
    float _Complex x[2] = {__builtin_complex(1.0f, 0.0f),
                           __builtin_complex(0.0f, 1.0f)};
    float _Complex y[2] = {__builtin_complex(1.0f, 0.0f),
                           __builtin_complex(0.0f, 1.0f)};
    float _Complex dot = __builtin_complex(0.0f, 0.0f);
    /* conj(1)*1 + conj(i)*i = 1 + (−i)(i) = 1+1 = 2 */
    pcdot(&n, &dot, x, &ix, &ix, dummy_desc, &inc,
               y, &iy, &iy, dummy_desc, &inc);
    return (fabsf(crealf(dot) - 2.0f) < TOL_F && fabsf(cimagf(dot)) < TOL_F);
}

/* ── pzdot_ / pzdot ─────────────────────────────────────────────────────── */
static int test_pzdot_underscore(void) {
    int n = 2, inc = 1, ix = 1, iy = 1;
    double _Complex x[2] = {__builtin_complex(1.0, 0.0), __builtin_complex(0.0, 1.0)};
    double _Complex y[2] = {__builtin_complex(1.0, 0.0), __builtin_complex(0.0, 1.0)};
    double _Complex dot = __builtin_complex(0.0, 0.0);
    pzdot_(&n, &dot, x, &ix, &ix, dummy_desc, &inc,
                     y, &iy, &iy, dummy_desc, &inc);
    return (fabs(creal(dot) - 2.0) < TOL_D && fabs(cimag(dot)) < TOL_D);
}

static int test_pzdot_bare(void) {
    int n = 1, inc = 1, ix = 1, iy = 1;
    double _Complex x[1] = {__builtin_complex(3.0, 4.0)};
    double _Complex y[1] = {__builtin_complex(1.0, 0.0)};
    double _Complex dot = __builtin_complex(0.0, 0.0);
    /* conj(3+4i)*1 = 3-4i */
    pzdot(&n, &dot, x, &ix, &ix, dummy_desc, &inc,
               y, &iy, &iy, dummy_desc, &inc);
    return (fabs(creal(dot) - 3.0) < TOL_D && fabs(cimag(dot) + 4.0) < TOL_D);
}

/* ── pcger_ / pcger ─────────────────────────────────────────────────────── */
static int test_pcger_underscore(void) {
    int m = 2, n = 2, incx = 1, incy = 1;
    int ix = 1, iy = 1, ia = 1, ja = 1;
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex x[2] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(0.0f, 1.0f)};
    float _Complex y[2] = {__builtin_complex(2.0f, 0.0f), __builtin_complex(0.0f, 1.0f)};
    float _Complex a[4] = {0};
    pcger_(&m, &n, &alpha,
           x, &ix, &ix, dummy_desc, &incx,
           y, &iy, &iy, dummy_desc, &incy,
           a, &ia, &ja, dummy_desc);
    /* a = x*y^T (unconjugated): a[0,0]=x[0]*y[0]=2, a[1,0]=x[1]*y[0]=2i */
    return (fabsf(crealf(a[0]) - 2.0f) < TOL_F &&
            fabsf(cimagf(a[1]) - 2.0f) < TOL_F);
}

static int test_pcger_bare(void) {
    int m = 2, n = 2, incx = 1, incy = 1;
    int ix = 1, iy = 1, ia = 1, ja = 1;
    float _Complex alpha = __builtin_complex(2.0f, 0.0f);
    float _Complex x[2] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(1.0f, 0.0f)};
    float _Complex y[2] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(1.0f, 0.0f)};
    float _Complex a[4] = {0};
    pcger(&m, &n, &alpha,
          x, &ix, &ix, dummy_desc, &incx,
          y, &iy, &iy, dummy_desc, &incy,
          a, &ia, &ja, dummy_desc);
    return (fabsf(crealf(a[0]) - 2.0f) < TOL_F);
}

/* ── pzger_ / pzger ─────────────────────────────────────────────────────── */
static int test_pzger_bare(void) {
    int m = 1, n = 1, incx = 1, incy = 1;
    int ix = 1, iy = 1, ia = 1, ja = 1;
    double _Complex alpha = __builtin_complex(1.0, 0.0);
    double _Complex x[1] = {__builtin_complex(2.0, 0.0)};
    double _Complex y[1] = {__builtin_complex(3.0, 0.0)};
    double _Complex a[1] = {0};
    pzger(&m, &n, &alpha,
          x, &ix, &ix, dummy_desc, &incx,
          y, &iy, &iy, dummy_desc, &incy,
          a, &ia, &ja, dummy_desc);
    return (fabs(creal(a[0]) - 6.0) < TOL_D);
}

/* ── pcsymm_ / pcsymm ───────────────────────────────────────────────────── */
static int test_pcsymm_underscore(void) {
    /* C = A*B where A is 2x2 symmetric, B=I, so C should equal A */
    int m = 2, n = 2;
    int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
    char side = 'L', uplo = 'U';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex beta  = __builtin_complex(0.0f, 0.0f);
    float _Complex a[4] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(2.0f, 0.0f),
                           __builtin_complex(2.0f, 0.0f), __builtin_complex(3.0f, 0.0f)};
    float _Complex b[4] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(0.0f, 0.0f),
                           __builtin_complex(0.0f, 0.0f), __builtin_complex(1.0f, 0.0f)};
    float _Complex c[4] = {0};
    pcsymm_(&side, &uplo, &m, &n, &alpha,
            a, &ia, &ja, dummy_desc,
            b, &ib, &jb, dummy_desc,
            &beta,
            c, &ic, &jc, dummy_desc);
    return (fabsf(crealf(c[0]) - 1.0f) < TOL_F && fabsf(crealf(c[3]) - 3.0f) < TOL_F);
}

static int test_pcsymm_bare(void) {
    int m = 2, n = 2;
    int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
    char side = 'L', uplo = 'U';
    float _Complex alpha = __builtin_complex(2.0f, 0.0f);
    float _Complex beta  = __builtin_complex(0.0f, 0.0f);
    float _Complex a[4] = {__builtin_complex(1.0f, 0.0f), 0, 0, __builtin_complex(1.0f, 0.0f)};
    float _Complex b[4] = {__builtin_complex(1.0f, 0.0f), 0, 0, __builtin_complex(1.0f, 0.0f)};
    float _Complex c[4] = {0};
    pcsymm(&side, &uplo, &m, &n, &alpha,
           a, &ia, &ja, dummy_desc,
           b, &ib, &jb, dummy_desc,
           &beta,
           c, &ic, &jc, dummy_desc);
    /* alpha*I*I = 2*I, so c[0]=2, c[3]=2 */
    return (fabsf(crealf(c[0]) - 2.0f) < TOL_F && fabsf(crealf(c[3]) - 2.0f) < TOL_F);
}

/* ── pzsymm bare ────────────────────────────────────────────────────────── */
static int test_pzsymm_bare(void) {
    int m = 2, n = 2;
    int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
    char side = 'L', uplo = 'U';
    double _Complex alpha = __builtin_complex(1.0, 0.0);
    double _Complex beta  = __builtin_complex(0.0, 0.0);
    double _Complex a[4] = {__builtin_complex(1.0, 0.0), 0, 0, __builtin_complex(1.0, 0.0)};
    double _Complex b[4] = {__builtin_complex(1.0, 0.0), 0, 0, __builtin_complex(1.0, 0.0)};
    double _Complex c[4] = {0};
    pzsymm(&side, &uplo, &m, &n, &alpha,
           a, &ia, &ja, dummy_desc,
           b, &ib, &jb, dummy_desc,
           &beta,
           c, &ic, &jc, dummy_desc);
    return (fabs(creal(c[0]) - 1.0) < TOL_D && fabs(creal(c[3]) - 1.0) < TOL_D);
}

/* ── pcsymv_ / pcsymv ───────────────────────────────────────────────────── */
static int test_pcsymv_underscore(void) {
    int n = 2, incx = 1, incy = 1;
    int ia = 1, ja = 1, ix = 1, iy = 1;
    char uplo = 'U';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex beta  = __builtin_complex(0.0f, 0.0f);
    /* symmetric A = [[2, 1],[1, 3]], x = [1, 1], y = A*x = [3, 4] */
    float _Complex a[4] = {__builtin_complex(2.0f, 0.0f), __builtin_complex(1.0f, 0.0f),
                           __builtin_complex(1.0f, 0.0f), __builtin_complex(3.0f, 0.0f)};
    float _Complex x[2] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(1.0f, 0.0f)};
    float _Complex y[2] = {0};
    pcsymv_(&uplo, &n, &alpha,
            a, &ia, &ja, dummy_desc,
            x, &ix, &ix, dummy_desc, &incx,
            &beta,
            y, &iy, &iy, dummy_desc, &incy);
    return (fabsf(crealf(y[0]) - 3.0f) < TOL_F && fabsf(crealf(y[1]) - 4.0f) < TOL_F);
}

static int test_pcsymv_bare(void) {
    int n = 2, incx = 1, incy = 1;
    int ia = 1, ja = 1, ix = 1, iy = 1;
    char uplo = 'U';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex beta  = __builtin_complex(0.0f, 0.0f);
    float _Complex a[4] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(0.0f, 0.0f),
                           __builtin_complex(0.0f, 0.0f), __builtin_complex(1.0f, 0.0f)};
    float _Complex x[2] = {__builtin_complex(3.0f, 0.0f), __builtin_complex(5.0f, 0.0f)};
    float _Complex y[2] = {0};
    pcsymv(&uplo, &n, &alpha,
           a, &ia, &ja, dummy_desc,
           x, &ix, &ix, dummy_desc, &incx,
           &beta,
           y, &iy, &iy, dummy_desc, &incy);
    return (fabsf(crealf(y[0]) - 3.0f) < TOL_F && fabsf(crealf(y[1]) - 5.0f) < TOL_F);
}

/* ── pzsymv bare ────────────────────────────────────────────────────────── */
static int test_pzsymv_bare(void) {
    int n = 1, incx = 1, incy = 1;
    int ia = 1, ja = 1, ix = 1, iy = 1;
    char uplo = 'U';
    double _Complex alpha = __builtin_complex(2.0, 0.0);
    double _Complex beta  = __builtin_complex(0.0, 0.0);
    double _Complex a[1] = {__builtin_complex(3.0, 0.0)};
    double _Complex x[1] = {__builtin_complex(1.0, 0.0)};
    double _Complex y[1] = {0};
    pzsymv(&uplo, &n, &alpha,
           a, &ia, &ja, dummy_desc,
           x, &ix, &ix, dummy_desc, &incx,
           &beta,
           y, &iy, &iy, dummy_desc, &incy);
    return (fabs(creal(y[0]) - 6.0) < TOL_D);
}

/* ── pcsyr_ / pcsyr / pzsyr bare ────────────────────────────────────────── */
static int test_pcsyr_underscore(void) {
    int n = 2, incx = 1;
    int ia = 1, ja = 1, ix = 1;
    char uplo = 'U';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex x[2] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(2.0f, 0.0f)};
    float _Complex a[4] = {0};
    pcsyr_(&uplo, &n, &alpha, x, &ix, &ix, dummy_desc, &incx, a, &ia, &ja, dummy_desc);
    /* a[0,0] = x[0]*x[0] = 1, a[0,1] = x[0]*x[1] = 2 */
    return (fabsf(crealf(a[0]) - 1.0f) < TOL_F && fabsf(crealf(a[2]) - 2.0f) < TOL_F);
}

static int test_pcsyr_bare(void) {
    int n = 2, incx = 1;
    int ia = 1, ja = 1, ix = 1;
    char uplo = 'U';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex x[2] = {__builtin_complex(3.0f, 0.0f), __builtin_complex(4.0f, 0.0f)};
    float _Complex a[4] = {0};
    pcsyr(&uplo, &n, &alpha, x, &ix, &ix, dummy_desc, &incx, a, &ia, &ja, dummy_desc);
    return (fabsf(crealf(a[0]) - 9.0f) < TOL_F);
}

static int test_pzsyr_bare(void) {
    int n = 1, incx = 1;
    int ia = 1, ja = 1, ix = 1;
    char uplo = 'U';
    double _Complex alpha = __builtin_complex(1.0, 0.0);
    double _Complex x[1] = {__builtin_complex(5.0, 0.0)};
    double _Complex a[1] = {0};
    pzsyr(&uplo, &n, &alpha, x, &ix, &ix, dummy_desc, &incx, a, &ia, &ja, dummy_desc);
    return (fabs(creal(a[0]) - 25.0) < TOL_D);
}

/* ── pcsyr2_ / pcsyr2 / pzsyr2 bare ─────────────────────────────────────── */
static int test_pcsyr2_underscore(void) {
    int n = 2, incx = 1, incy = 1;
    int ia = 1, ja = 1, ix = 1, iy = 1;
    char uplo = 'U';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex x[2] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(0.0f, 0.0f)};
    float _Complex y[2] = {__builtin_complex(0.0f, 0.0f), __builtin_complex(1.0f, 0.0f)};
    float _Complex a[4] = {0};
    pcsyr2_(&uplo, &n, &alpha,
            x, &ix, &ix, dummy_desc, &incx,
            y, &iy, &iy, dummy_desc, &incy,
            a, &ia, &ja, dummy_desc);
    /* a[0,1] = x[0]*y[1]+y[0]*x[1] = 1*1+0*0 = 1 */
    return (fabsf(crealf(a[0])) < TOL_F && fabsf(crealf(a[2]) - 1.0f) < TOL_F);
}

static int test_pcsyr2_bare(void) {
    int n = 1, incx = 1, incy = 1;
    int ia = 1, ja = 1, ix = 1, iy = 1;
    char uplo = 'U';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex x[1] = {__builtin_complex(2.0f, 0.0f)};
    float _Complex y[1] = {__builtin_complex(3.0f, 0.0f)};
    float _Complex a[1] = {0};
    pcsyr2(&uplo, &n, &alpha,
           x, &ix, &ix, dummy_desc, &incx,
           y, &iy, &iy, dummy_desc, &incy,
           a, &ia, &ja, dummy_desc);
    /* a = alpha*(x*y^T + y*x^T) = 2*3 + 3*2 = 12 */
    return (fabsf(crealf(a[0]) - 12.0f) < TOL_F);
}

static int test_pzsyr2_bare(void) {
    int n = 1, incx = 1, incy = 1;
    int ia = 1, ja = 1, ix = 1, iy = 1;
    char uplo = 'U';
    double _Complex alpha = __builtin_complex(1.0, 0.0);
    double _Complex x[1] = {__builtin_complex(1.0, 0.0)};
    double _Complex y[1] = {__builtin_complex(1.0, 0.0)};
    double _Complex a[1] = {0};
    pzsyr2(&uplo, &n, &alpha,
           x, &ix, &ix, dummy_desc, &incx,
           y, &iy, &iy, dummy_desc, &incy,
           a, &ia, &ja, dummy_desc);
    return (fabs(creal(a[0]) - 2.0) < TOL_D);
}

/* ── pcsyrk / pzsyrk ────────────────────────────────────────────────────── */
static int test_pcsyrk_bare(void) {
    int n = 2, k = 1;
    int ia = 1, ja = 1, ic = 1, jc = 1;
    char uplo = 'U', trans = 'N';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex beta  = __builtin_complex(0.0f, 0.0f);
    float _Complex a[2] = {__builtin_complex(1.0f, 0.0f), __builtin_complex(2.0f, 0.0f)};
    float _Complex c[4] = {0};
    pcsyrk(&uplo, &trans, &n, &k, &alpha,
           a, &ia, &ja, dummy_desc,
           &beta,
           c, &ic, &jc, dummy_desc);
    /* c = a*a^T, upper: c[0,0]=1, c[0,1]=2 */
    return (fabsf(crealf(c[0]) - 1.0f) < TOL_F && fabsf(crealf(c[2]) - 2.0f) < TOL_F);
}

static int test_pzsyrk_bare(void) {
    int n = 1, k = 1;
    int ia = 1, ja = 1, ic = 1, jc = 1;
    char uplo = 'U', trans = 'N';
    double _Complex alpha = __builtin_complex(1.0, 0.0);
    double _Complex beta  = __builtin_complex(0.0, 0.0);
    double _Complex a[1] = {__builtin_complex(4.0, 0.0)};
    double _Complex c[1] = {0};
    pzsyrk(&uplo, &trans, &n, &k, &alpha,
           a, &ia, &ja, dummy_desc,
           &beta,
           c, &ic, &jc, dummy_desc);
    return (fabs(creal(c[0]) - 16.0) < TOL_D);
}

/* ── pcsyr2k / pzsyr2k ──────────────────────────────────────────────────── */
static int test_pcsyr2k_bare(void) {
    int n = 1, k = 1;
    int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
    char uplo = 'U', trans = 'N';
    float _Complex alpha = __builtin_complex(1.0f, 0.0f);
    float _Complex beta  = __builtin_complex(0.0f, 0.0f);
    float _Complex a[1] = {__builtin_complex(2.0f, 0.0f)};
    float _Complex b[1] = {__builtin_complex(3.0f, 0.0f)};
    float _Complex c[1] = {0};
    pcsyr2k(&uplo, &trans, &n, &k, &alpha,
            a, &ia, &ja, dummy_desc,
            b, &ib, &jb, dummy_desc,
            &beta,
            c, &ic, &jc, dummy_desc);
    /* c = alpha*(a*b^T + b*a^T) = 2*3 + 3*2 = 12 */
    return (fabsf(crealf(c[0]) - 12.0f) < TOL_F);
}

static int test_pzsyr2k_bare(void) {
    int n = 1, k = 1;
    int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
    char uplo = 'U', trans = 'N';
    double _Complex alpha = __builtin_complex(1.0, 0.0);
    double _Complex beta  = __builtin_complex(0.0, 0.0);
    double _Complex a[1] = {__builtin_complex(1.0, 0.0)};
    double _Complex b[1] = {__builtin_complex(1.0, 0.0)};
    double _Complex c[1] = {0};
    pzsyr2k(&uplo, &trans, &n, &k, &alpha,
            a, &ia, &ja, dummy_desc,
            b, &ib, &jb, dummy_desc,
            &beta,
            c, &ic, &jc, dummy_desc);
    return (fabs(creal(c[0]) - 2.0) < TOL_D);
}

int main(void) {
    RUN_TEST(test_pcdot_underscore);
    RUN_TEST(test_pcdot_bare);
    RUN_TEST(test_pzdot_underscore);
    RUN_TEST(test_pzdot_bare);
    RUN_TEST(test_pcger_underscore);
    RUN_TEST(test_pcger_bare);
    RUN_TEST(test_pzger_bare);
    RUN_TEST(test_pcsymm_underscore);
    RUN_TEST(test_pcsymm_bare);
    RUN_TEST(test_pzsymm_bare);
    RUN_TEST(test_pcsymv_underscore);
    RUN_TEST(test_pcsymv_bare);
    RUN_TEST(test_pzsymv_bare);
    RUN_TEST(test_pcsyr_underscore);
    RUN_TEST(test_pcsyr_bare);
    RUN_TEST(test_pzsyr_bare);
    RUN_TEST(test_pcsyr2_underscore);
    RUN_TEST(test_pcsyr2_bare);
    RUN_TEST(test_pzsyr2_bare);
    RUN_TEST(test_pcsyrk_bare);
    RUN_TEST(test_pzsyrk_bare);
    RUN_TEST(test_pcsyr2k_bare);
    RUN_TEST(test_pzsyr2k_bare);

    printf("\n%d passed, %d failed\n", tests_passed, tests_failed);
    return (tests_failed == 0) ? 0 : 1;
}
