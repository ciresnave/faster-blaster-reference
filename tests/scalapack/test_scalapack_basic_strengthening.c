/*
 * test_scalapack_basic_strengthening.c - Assertion-based coverage for
 * previously untested ScaLAPACK basics and smoke-only complex routines.
 */

#include "../../include/scalapack_reference.h"
#include "../test_common.h"

/* NOLINTBEGIN(readability-identifier-naming, readability-isolate-declaration) */

extern void psiamax_(int *n, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);
extern void pdiamax_(int *n, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);
extern void pciamax_(int *n, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pziamax_(int *n, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void psrot_(int *n, float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy, int *descy,
                   int *incy, float *c, float *s);
extern void pdrot_(int *n, double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy, int *descy,
                   int *incy, double *c, double *s);
extern void pslacpy_(const char *uplo, int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *b, int *ib,
                     int *jb, int *descb);
extern void pdlacpy_(const char *uplo, int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *b,
                     int *ib, int *jb, int *descb);
extern void pclacpy_(const char *uplo, int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb);
extern void pzlacpy_(const char *uplo, int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb);

static float _Complex c32(float re, float im) {
    return csetf(re, im);
}

static double _Complex c64(double re, double im) {
    return cset(re, im);
}

static void assert_c32_eq(float _Complex actual, float re, float im, float tol, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), re, tol, label);
    ASSERT_EQ_FLT(cimagf(actual), im, tol, label);
}

static void assert_c64_eq(double _Complex actual, double re, double im, double tol, const char *label) {
    ASSERT_EQ_DBL(creal(actual), re, tol, label);
    ASSERT_EQ_DBL(cimag(actual), im, tol, label);
}

static void test_piamax_family(void) {
    TEST_CASE("p?iamax returns the expected 1-based index");

    int n = 3, one = 1, ix = 1, jx = 1;
    int descx[9] = {0};
    int indx = 0;
    float sx[3] = {-1.0F, 5.0F, -3.0F};
    double dx[3] = {-1.0, 5.0, -3.0};
    float _Complex cx[3] = {c32(1.0F, 1.0F), c32(3.0F, 0.0F), c32(1.0F, 4.0F)};
    double _Complex zx[3] = {c64(1.0, 1.0), c64(3.0, 0.0), c64(1.0, 4.0)};

    psiamax_(&n, &indx, sx, &ix, &jx, descx, &one);
    ASSERT_EQ_INT(indx, 2, "psiamax index");
    pdiamax_(&n, &indx, dx, &ix, &jx, descx, &one);
    ASSERT_EQ_INT(indx, 2, "pdiamax index");
    pciamax_(&n, &indx, cx, &ix, &jx, descx, &one);
    ASSERT_EQ_INT(indx, 3, "pciamax index");
    pziamax_(&n, &indx, zx, &ix, &jx, descx, &one);
    ASSERT_EQ_INT(indx, 3, "pziamax index");
}

static void test_prot_family(void) {
    TEST_CASE("psrot/pdrot apply the requested Givens rotation");

    int n = 2, one = 1, ix = 1, jx = 1, iy = 1, jy = 1;
    int descx[9] = {0}, descy[9] = {0};
    float sx[2] = {1.0F, 2.0F}, sy[2] = {3.0F, 4.0F};
    double dx[2] = {1.0, 2.0}, dy[2] = {3.0, 4.0};
    float c = 0.0F, s = 1.0F;
    double cd = 0.0, sd = 1.0;

    psrot_(&n, sx, &ix, &jx, descx, &one, sy, &iy, &jy, descy, &one, &c, &s);
    ASSERT_EQ_FLT(sx[0], 3.0F, 1e-6F, "psrot x0");
    ASSERT_EQ_FLT(sx[1], 4.0F, 1e-6F, "psrot x1");
    ASSERT_EQ_FLT(sy[0], -1.0F, 1e-6F, "psrot y0");
    ASSERT_EQ_FLT(sy[1], -2.0F, 1e-6F, "psrot y1");

    pdrot_(&n, dx, &ix, &jx, descx, &one, dy, &iy, &jy, descy, &one, &cd, &sd);
    ASSERT_EQ_DBL(dx[0], 3.0, 1e-12, "pdrot x0");
    ASSERT_EQ_DBL(dx[1], 4.0, 1e-12, "pdrot x1");
    ASSERT_EQ_DBL(dy[0], -1.0, 1e-12, "pdrot y0");
    ASSERT_EQ_DBL(dy[1], -2.0, 1e-12, "pdrot y1");
}

static void test_placpy_family(void) {
    TEST_CASE("p?lacpy copies full matrices");

    int m = 2, n = 2, ia = 1, ja = 1, ib = 1, jb = 1;
    int desca[9] = {0}, descb[9] = {0};
    float sa[4] = {1.0F, 2.0F, 3.0F, 4.0F}, sb[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    double da[4] = {1.0, 2.0, 3.0, 4.0}, db[4] = {0.0, 0.0, 0.0, 0.0};
    float _Complex ca[4] = {c32(1.0F, 1.0F), c32(2.0F, -1.0F), c32(3.0F, 0.5F), c32(4.0F, 2.0F)};
    float _Complex cb[4] = {0};
    double _Complex za[4] = {c64(1.0, 1.0), c64(2.0, -1.0), c64(3.0, 0.5), c64(4.0, 2.0)};
    double _Complex zb[4] = {0};

    pslacpy_("A", &m, &n, sa, &ia, &ja, desca, sb, &ib, &jb, descb);
    pdlacpy_("A", &m, &n, da, &ia, &ja, desca, db, &ib, &jb, descb);
    pclacpy_("A", &m, &n, ca, &ia, &ja, desca, cb, &ib, &jb, descb);
    pzlacpy_("A", &m, &n, za, &ia, &ja, desca, zb, &ib, &jb, descb);

    ASSERT_EQ_FLT(sb[0], sa[0], 1e-6F, "pslacpy elem0");
    ASSERT_EQ_DBL(db[3], da[3], 1e-12, "pdlacpy elem3");
    assert_c32_eq(cb[1], 2.0F, -1.0F, 1e-6F, "pclacpy elem1");
    assert_c64_eq(zb[2], 3.0, 0.5, 1e-12, "pzlacpy elem2");
}

static void test_complex_dots(void) {
    TEST_CASE("pcdotu/pcdotc and pzdotu/pzdotc compute expected inner products");

    int n = 2, one = 1, ix = 1, jx = 1, iy = 1, jy = 1;
    int descx[9] = {0}, descy[9] = {0};
    float _Complex cx[2] = {c32(1.0F, 1.0F), c32(2.0F, -1.0F)};
    float _Complex cy[2] = {c32(3.0F, -1.0F), c32(4.0F, 2.0F)};
    double _Complex zx[2] = {c64(1.0, 1.0), c64(2.0, -1.0)};
    double _Complex zy[2] = {c64(3.0, -1.0), c64(4.0, 2.0)};
    float _Complex cdot = 0.0F;
    double _Complex zdot = 0.0;

    pcdotu_(&n, &cdot, cx, &ix, &jx, descx, &one, cy, &iy, &jy, descy, &one);
    assert_c32_eq(cdot, 14.0F, 2.0F, 1e-5F, "pcdotu");
    pcdotc_(&n, &cdot, cx, &ix, &jx, descx, &one, cy, &iy, &jy, descy, &one);
    assert_c32_eq(cdot, 8.0F, 4.0F, 1e-5F, "pcdotc");

    pzdotu_(&n, &zdot, zx, &ix, &jx, descx, &one, zy, &iy, &jy, descy, &one);
    assert_c64_eq(zdot, 14.0, 2.0, 1e-12, "pzdotu");
    pzdotc_(&n, &zdot, zx, &ix, &jx, descx, &one, zy, &iy, &jy, descy, &one);
    assert_c64_eq(zdot, 8.0, 4.0, 1e-12, "pzdotc");
}

static void test_complex_rank1_updates(void) {
    TEST_CASE("pcgerc/pzgerc perform conjugated rank-1 updates");

    int m = 2, n = 2, one = 1;
    int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
    int descx[9] = {0}, descy[9] = {0}, desca[9] = {0};
    float _Complex alpha_c = c32(1.0F, 0.0F);
    double _Complex alpha_z = c64(1.0, 0.0);
    float _Complex cx[2] = {c32(1.0F, 1.0F), c32(2.0F, 0.0F)};
    float _Complex cy[2] = {c32(3.0F, 1.0F), c32(4.0F, -1.0F)};
    float _Complex ca[4] = {0};
    double _Complex zx[2] = {c64(1.0, 1.0), c64(2.0, 0.0)};
    double _Complex zy[2] = {c64(3.0, 1.0), c64(4.0, -1.0)};
    double _Complex za[4] = {0};

    pcgerc_(&m, &n, &alpha_c, cx, &ix, &jx, descx, &one, cy, &iy, &jy, descy, &one, ca, &ia, &ja, desca);
    assert_c32_eq(ca[0], 4.0F, 2.0F, 1e-5F, "pcgerc a00");
    assert_c32_eq(ca[1], 6.0F, -2.0F, 1e-5F, "pcgerc a10");
    assert_c32_eq(ca[2], 3.0F, 5.0F, 1e-5F, "pcgerc a01");
    assert_c32_eq(ca[3], 8.0F, 2.0F, 1e-5F, "pcgerc a11");

    pzgerc_(&m, &n, &alpha_z, zx, &ix, &jx, descx, &one, zy, &iy, &jy, descy, &one, za, &ia, &ja, desca);
    assert_c64_eq(za[0], 4.0, 2.0, 1e-12, "pzgerc a00");
    assert_c64_eq(za[1], 6.0, -2.0, 1e-12, "pzgerc a10");
    assert_c64_eq(za[2], 3.0, 5.0, 1e-12, "pzgerc a01");
    assert_c64_eq(za[3], 8.0, 2.0, 1e-12, "pzgerc a11");
}

static void test_hermitian_matrix_ops(void) {
    TEST_CASE("Hermitian matrix-vector and matrix-matrix operations work for 1x1 inputs");

    int n = 1, m = 1, k = 1, one = 1;
    int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1, ix = 1, jx = 1, iy = 1, jy = 1;
    int desca[9] = {0}, descb[9] = {0}, descc[9] = {0}, descx[9] = {0}, descy[9] = {0};
    float _Complex alpha_c = c32(1.0F, 0.0F), beta_c = c32(0.0F, 0.0F);
    double _Complex alpha_z = c64(1.0, 0.0), beta_z = c64(0.0, 0.0);
    float _Complex a_c[1] = {c32(2.0F, 0.0F)}, x_c[1] = {c32(1.0F, 1.0F)}, y_c[1] = {0}, b_c[1] = {c32(1.0F, 1.0F)},
                   c_c[1] = {0};
    double _Complex a_z[1] = {c64(2.0, 0.0)}, x_z[1] = {c64(1.0, 1.0)}, y_z[1] = {0}, b_z[1] = {c64(1.0, 1.0)},
                    c_z[1] = {0};

    pchemv_("U", &n, &alpha_c, a_c, &ia, &ja, desca, x_c, &ix, &jx, descx, &one, &beta_c, y_c, &iy, &jy, descy, &one);
    assert_c32_eq(y_c[0], 2.0F, 2.0F, 1e-5F, "pchemv");

    pzhemv_("U", &n, &alpha_z, a_z, &ia, &ja, desca, x_z, &ix, &jx, descx, &one, &beta_z, y_z, &iy, &jy, descy, &one);
    assert_c64_eq(y_z[0], 2.0, 2.0, 1e-12, "pzhemv");

    pchemm_("L", "U", &m, &n, &alpha_c, a_c, &ia, &ja, desca, b_c, &ib, &jb, descb, &beta_c, c_c, &ic, &jc, descc);
    assert_c32_eq(c_c[0], 2.0F, 2.0F, 1e-5F, "pchemm");

    pzhemm_("L", "U", &m, &n, &alpha_z, a_z, &ia, &ja, desca, b_z, &ib, &jb, descb, &beta_z, c_z, &ic, &jc, descc);
    assert_c64_eq(c_z[0], 2.0, 2.0, 1e-12, "pzhemm");

    {
        float alpha_r = 2.0F, beta_r = 0.5F;
        double alpha_rd = 2.0, beta_rd = 0.5;
        float _Complex her_a[1] = {c32(1.0F, 0.0F)};
        double _Complex her_z[1] = {c64(1.0, 0.0)};
        float _Complex x1[1] = {c32(1.0F, 1.0F)};
        double _Complex z1[1] = {c64(1.0, 1.0)};
        float _Complex y1[1] = {c32(2.0F, -1.0F)};
        double _Complex w1[1] = {c64(2.0, -1.0)};
        float _Complex cmat_c[1] = {c32(2.0F, 0.0F)};
        double _Complex cmat_z[1] = {c64(2.0, 0.0)};
        float _Complex one_alpha_c = c32(1.0F, 0.0F);
        double _Complex one_alpha_z = c64(1.0, 0.0);

        pcher_("U", &n, &alpha_r, x1, &ix, &jx, descx, &one, her_a, &ia, &ja, desca);
        ASSERT_EQ_FLT(crealf(her_a[0]), 5.0F, 1e-5F, "pcher diag real");
        ASSERT_EQ_FLT(cimagf(her_a[0]), 0.0F, 1e-5F, "pcher diag imag");

        pzher_("U", &n, &alpha_rd, z1, &ix, &jx, descx, &one, her_z, &ia, &ja, desca);
        ASSERT_EQ_DBL(creal(her_z[0]), 5.0, 1e-12, "pzher diag real");
        ASSERT_EQ_DBL(cimag(her_z[0]), 0.0, 1e-12, "pzher diag imag");

        her_a[0] = c32(1.0F, 0.0F);
        her_z[0] = c64(1.0, 0.0);
        pcher2_("U", &n, &one_alpha_c, x1, &ix, &jx, descx, &one, y1, &iy, &jy, descy, &one, her_a, &ia, &ja, desca);
        ASSERT_EQ_FLT(crealf(her_a[0]), 3.0F, 1e-5F, "pcher2 diag real");

        pzher2_("U", &n, &one_alpha_z, z1, &ix, &jx, descx, &one, w1, &iy, &jy, descy, &one, her_z, &ia, &ja, desca);
        ASSERT_EQ_DBL(creal(her_z[0]), 3.0, 1e-12, "pzher2 diag real");

        pcherk_("U", "N", &n, &k, &alpha_r, x1, &ia, &ja, desca, &beta_r, cmat_c, &ic, &jc, descc);
        ASSERT_EQ_FLT(crealf(cmat_c[0]), 5.0F, 1e-5F, "pcherk diag real");

        pzherk_("U", "N", &n, &k, &alpha_rd, z1, &ia, &ja, desca, &beta_rd, cmat_z, &ic, &jc, descc);
        ASSERT_EQ_DBL(creal(cmat_z[0]), 5.0, 1e-12, "pzherk diag real");

        cmat_c[0] = c32(2.0F, 0.0F);
        cmat_z[0] = c64(2.0, 0.0);
        pcher2k_("U", "N", &n, &k, &one_alpha_c, x1, &ia, &ja, desca, y1, &ib, &jb, descb, &beta_r, cmat_c, &ic, &jc,
                 descc);
        ASSERT_EQ_FLT(crealf(cmat_c[0]), 3.0F, 1e-5F, "pcher2k diag real");

        pzher2k_("U", "N", &n, &k, &one_alpha_z, z1, &ia, &ja, desca, w1, &ib, &jb, descb, &beta_rd, cmat_z, &ic, &jc,
                 descc);
        ASSERT_EQ_DBL(creal(cmat_z[0]), 3.0, 1e-12, "pzher2k diag real");
    }
}

static void test_pgeqrf_family(void) {
    TEST_CASE("psgeqrf/pdgeqrf factor a column vector into a length-5 reflector");

    int m = 2, n = 1, ia = 1, ja = 1, lwork = 16, info = -1;
    int desca[9] = {0};
    float a_s[2] = {3.0F, 4.0F}, tau_s[1] = {0.0F}, work_s[16] = {0.0F};
    double a_d[2] = {3.0, 4.0}, tau_d[1] = {0.0}, work_d[16] = {0.0};

    psgeqrf_(&m, &n, a_s, &ia, &ja, desca, tau_s, work_s, &lwork, &info);
    ASSERT_EQ_INT(info, 0, "psgeqrf info");
    ASSERT_EQ_FLT(fabsf(a_s[0]), 5.0F, 1e-5F, "psgeqrf |R00|");
    ASSERT_TRUE(fabsf(tau_s[0]) > 0.0F, "psgeqrf tau nonzero");

    info = -1;
    pdgeqrf_(&m, &n, a_d, &ia, &ja, desca, tau_d, work_d, &lwork, &info);
    ASSERT_EQ_INT(info, 0, "pdgeqrf info");
    ASSERT_EQ_DBL(fabs(a_d[0]), 5.0, 1e-12, "pdgeqrf |R00|");
    ASSERT_TRUE(fabs(tau_d[0]) > 0.0, "pdgeqrf tau nonzero");
}

int main(void) {
    TEST_SUITE("ScaLAPACK Strengthening Tests");
    reset_test_stats();

    test_piamax_family();
    test_prot_family();
    test_placpy_family();
    test_complex_dots();
    test_complex_rank1_updates();
    test_hermitian_matrix_ops();
    test_pgeqrf_family();

    print_test_summary("ScaLAPACK Strengthening Tests");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}

/* NOLINTEND(readability-identifier-naming, readability-isolate-declaration) */