/*
 * test_scalapack_wrapper_strengthening.c - Assertion-heavy coverage for
 * smoke-only ScaLAPACK wrapper families.
 */

#include "../../include/scalapack_reference.h"
#include "../test_common.h"

/* NOLINTBEGIN(readability-identifier-naming, readability-isolate-declaration) */

extern void pslaset_(const char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *ia, int *ja,
                     int *desca);
extern void pdlaset_(const char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *ia, int *ja,
                     int *desca);
extern void pclaset_(const char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta, float _Complex *a,
                     int *ia, int *ja, int *desca);
extern void pzlaset_(const char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta,
                     double _Complex *a, int *ia, int *ja, int *desca);

extern void pslascl_(const char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float *a, int *ia,
                     int *ja, int *desca, int *info);
extern void pdlascl_(const char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double *a, int *ia,
                     int *ja, int *desca, int *info);
extern void pclascl_(const char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float _Complex *a,
                     int *ia, int *ja, int *desca, int *info);
extern void pzlascl_(const char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double _Complex *a,
                     int *ia, int *ja, int *desca, int *info);

extern void pslapiv_(int *forwrd, int *m, int *n, float *x, int *ix, int *jx, int *descx, int *ipiv, int *descipiv);
extern void pdlapiv_(int *forwrd, int *m, int *n, double *x, int *ix, int *jx, int *descx, int *ipiv, int *descipiv);
extern void pclapiv_(int *forwrd, int *m, int *n, float _Complex *x, int *ix, int *jx, int *descx, int *ipiv,
                     int *descipiv);
extern void pzlapiv_(int *forwrd, int *m, int *n, double _Complex *x, int *ix, int *jx, int *descx, int *ipiv,
                     int *descipiv);

extern void pslap2d_(int *m, int *n, const float *a, int *lda, float *b, int *ib, int *jb, int *descb);
extern void pdlap2d_(int *m, int *n, const double *a, int *lda, double *b, int *ib, int *jb, int *descb);
extern void pclap2d_(int *m, int *n, const float _Complex *A, int *ia, int *ja, int *desca, double _Complex *B, int *ib,
                     int *jb, int *descb, int *info);
extern void pzlap2d_(int *m, int *n, const double _Complex *A, int *ia, int *ja, int *desca, float _Complex *B, int *ib,
                     int *jb, int *descb, int *info);

extern void pslap2e_(int *m, int *n, const float *A, int *ia, int *ja, int *desca, float *B, int *ib, int *jb,
                     int *descb, int *info);
extern void pdlap2e_(int *m, int *n, const double *A, int *ia, int *ja, int *desca, double *B, int *ib, int *jb,
                     int *descb, int *info);
extern void pclap2e_(int *m, int *n, const float _Complex *A, int *ia, int *ja, int *desca, float _Complex *B, int *ib,
                     int *jb, int *descb, int *info);
extern void pzlap2e_(int *m, int *n, const double _Complex *A, int *ia, int *ja, int *desca, double _Complex *B,
                     int *ib, int *jb, int *descb, int *info);

extern void pslarfg_(int *n, float *alpha, int *iax, int *jax, float *x, int *ix, int *jx, int *descx, int *incx,
                     float *tau);
extern void pdlarfg_(int *n, double *alpha, int *iax, int *jax, double *x, int *ix, int *jx, int *descx, int *incx,
                     double *tau);
extern void pclarfg_(int *n, float _Complex *alpha, int *iax, int *jax, float _Complex *x, int *ix, int *jx, int *descx,
                     int *incx, float _Complex *tau);
extern void pzlarfg_(int *n, double _Complex *alpha, int *iax, int *jax, double _Complex *x, int *ix, int *jx,
                     int *descx, int *incx, double _Complex *tau);

extern void pslartg_(float *f, float *g, float *cs, float *sn, float *r, int *ictxt);
extern void pdlartg_(double *f, double *g, double *cs, double *sn, double *r, int *ictxt);
extern void pclartg_(float _Complex *f, float _Complex *g, float *cs, float _Complex *sn, float _Complex *r,
                     int *ictxt);
extern void pzlartg_(double _Complex *f, double _Complex *g, double *cs, double _Complex *sn, double _Complex *r,
                     int *ictxt);

static float _Complex c32(float real_part, float imag_part) {
    return csetf(real_part, imag_part);
}

static double _Complex c64(double real_part, double imag_part) {
    return cset(real_part, imag_part);
}

static void assert_c32_eq(float _Complex actual, float real_part, float imag_part, float tol, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), real_part, tol, label);
    ASSERT_EQ_FLT(cimagf(actual), imag_part, tol, label);
}

static void assert_c64_eq(double _Complex actual, double real_part, double imag_part, double tol, const char *label) {
    ASSERT_EQ_DBL(creal(actual), real_part, tol, label);
    ASSERT_EQ_DBL(cimag(actual), imag_part, tol, label);
}

static void test_plaset_family(void) {
    TEST_CASE("p?laset forwards matrix initialization correctly");

    {
        char uplo = 'A';
        int m = 2, n = 3, ia = 1, ja = 1;
        int desca[9] = {0};
        float alpha = 1.25F, beta = -2.5F;
        float a[6] = {99.0F, 99.0F, 99.0F, 99.0F, 99.0F, 99.0F};

        pslaset_(&uplo, &m, &n, &alpha, &beta, a, &ia, &ja, desca);

        ASSERT_EQ_FLT(a[0], -2.5F, 1.0e-6F, "pslaset a00");
        ASSERT_EQ_FLT(a[1], 1.25F, 1.0e-6F, "pslaset a10");
        ASSERT_EQ_FLT(a[3], -2.5F, 1.0e-6F, "pslaset a11");
        ASSERT_EQ_FLT(a[5], 1.25F, 1.0e-6F, "pslaset a12");
    }

    {
        char uplo = 'u';
        int m = 3, n = 3, ia = 1, ja = 1;
        int desca[9] = {0};
        double alpha = 4.0, beta = 9.0;
        double a[9];

        for (int index = 0; index < 9; ++index) {
            a[index] = -7.0;
        }

        pdlaset_(&uplo, &m, &n, &alpha, &beta, a, &ia, &ja, desca);

        ASSERT_EQ_DBL(a[0], 9.0, 1.0e-12, "pdlaset diag00");
        ASSERT_EQ_DBL(a[4], 9.0, 1.0e-12, "pdlaset diag11");
        ASSERT_EQ_DBL(a[6], 4.0, 1.0e-12, "pdlaset upper02");
        ASSERT_EQ_DBL(a[1], -7.0, 1.0e-12, "pdlaset lower10 unchanged");
    }

    {
        char uplo = 'L';
        int m = 3, n = 3, ia = 1, ja = 1;
        int desca[9] = {0};
        float _Complex alpha = c32(3.0F, -2.0F);
        float _Complex beta = c32(7.0F, 1.0F);
        float _Complex a[9];

        for (int index = 0; index < 9; ++index) {
            a[index] = c32(-1.0F, 0.25F);
        }

        pclaset_(&uplo, &m, &n, &alpha, &beta, a, &ia, &ja, desca);

        assert_c32_eq(a[0], 7.0F, 1.0F, 1.0e-6F, "pclaset diag00");
        assert_c32_eq(a[1], 3.0F, -2.0F, 1.0e-6F, "pclaset lower10");
        assert_c32_eq(a[5], 3.0F, -2.0F, 1.0e-6F, "pclaset lower21");
        assert_c32_eq(a[3], -1.0F, 0.25F, 1.0e-6F, "pclaset upper01 unchanged");
    }

    {
        char uplo = 'A';
        int m = 3, n = 2, ia = 1, ja = 1;
        int desca[9] = {0};
        double _Complex alpha = c64(1.5, -2.0);
        double _Complex beta = c64(-4.0, 6.0);
        double _Complex a[6];

        for (int index = 0; index < 6; ++index) {
            a[index] = c64(12.0, 12.0);
        }

        pzlaset_(&uplo, &m, &n, &alpha, &beta, a, &ia, &ja, desca);

        assert_c64_eq(a[0], -4.0, 6.0, 1.0e-12, "pzlaset a00");
        assert_c64_eq(a[2], 1.5, -2.0, 1.0e-12, "pzlaset a20");
        assert_c64_eq(a[4], -4.0, 6.0, 1.0e-12, "pzlaset a11");
        assert_c64_eq(a[5], 1.5, -2.0, 1.0e-12, "pzlaset a21");
    }
}

static void test_plascl_family(void) {
    TEST_CASE("p?lascl forwards matrix scaling correctly");

    {
        char type = 'G';
        int kl = 0, ku = 0, m = 2, n = 2, ia = 1, ja = 1, info = -1;
        int desca[9] = {0};
        float cfrom = 2.0F, cto = 6.0F;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        pslascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(info, 0, "pslascl info");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "pslascl a0");
        ASSERT_EQ_FLT(a[1], 6.0F, 1.0e-6F, "pslascl a1");
        ASSERT_EQ_FLT(a[2], 9.0F, 1.0e-6F, "pslascl a2");
        ASSERT_EQ_FLT(a[3], 12.0F, 1.0e-6F, "pslascl a3");
    }

    {
        char type = 'U';
        int kl = 0, ku = 0, m = 2, n = 2, ia = 1, ja = 1, info = -1;
        int desca[9] = {0};
        double cfrom = 2.0, cto = 6.0;
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        pdlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(info, 0, "pdlascl info");
        ASSERT_EQ_DBL(a[0], 3.0, 1.0e-12, "pdlascl a11");
        ASSERT_EQ_DBL(a[1], 2.0, 1.0e-12, "pdlascl a21 untouched");
        ASSERT_EQ_DBL(a[2], 9.0, 1.0e-12, "pdlascl a12");
        ASSERT_EQ_DBL(a[3], 12.0, 1.0e-12, "pdlascl a22");
    }

    {
        char type = 'G';
        int kl = 0, ku = 0, m = 2, n = 2, ia = 1, ja = 1, info = -1;
        int desca[9] = {0};
        float cfrom = 2.0F, cto = 6.0F;
        float _Complex a[4] = {c32(1.0F, 2.0F), c32(3.0F, 4.0F), c32(5.0F, 6.0F), c32(7.0F, 8.0F)};

        pclascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(info, 0, "pclascl info");
        assert_c32_eq(a[0], 3.0F, 6.0F, 1.0e-6F, "pclascl a00");
        assert_c32_eq(a[3], 21.0F, 24.0F, 1.0e-6F, "pclascl a11");
    }

    {
        char type = 'H';
        int kl = 0, ku = 0, m = 3, n = 3, ia = 1, ja = 1, info = -1;
        int desca[9] = {0};
        double cfrom = 1.0, cto = 2.0;
        double _Complex a[9] = {c64(1.0, 1.0), c64(2.0, 2.0), c64(3.0, 3.0), c64(4.0, 4.0), c64(5.0, 5.0),
                                c64(6.0, 6.0), c64(7.0, 7.0), c64(8.0, 8.0), c64(9.0, 9.0)};

        pzlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(info, 0, "pzlascl info");
        assert_c64_eq(a[0], 2.0, 2.0, 1.0e-12, "pzlascl a11");
        assert_c64_eq(a[1], 4.0, 4.0, 1.0e-12, "pzlascl a21");
        assert_c64_eq(a[2], 3.0, 3.0, 1.0e-12, "pzlascl a31 untouched");
        assert_c64_eq(a[8], 18.0, 18.0, 1.0e-12, "pzlascl a33");
    }
}

static void test_plapiv_family(void) {
    TEST_CASE("p?lapiv applies the expected column permutations");

    {
        int forwrd = 1, m = 2, n = 3, ix = 1, jx = 1;
        int descx[9] = {0}, descipiv[9] = {0};
        int ipiv[3] = {2, 3, 1};
        float x[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};

        pslapiv_(&forwrd, &m, &n, x, &ix, &jx, descx, ipiv, descipiv);

        ASSERT_EQ_FLT(x[0], 3.0F, 1.0e-6F, "pslapiv col0 row0");
        ASSERT_EQ_FLT(x[1], 4.0F, 1.0e-6F, "pslapiv col0 row1");
        ASSERT_EQ_FLT(x[4], 1.0F, 1.0e-6F, "pslapiv col2 row0");
        ASSERT_EQ_FLT(x[5], 2.0F, 1.0e-6F, "pslapiv col2 row1");
    }

    {
        int forwrd = 0, m = 2, n = 3, ix = 1, jx = 1;
        int descx[9] = {0}, descipiv[9] = {0};
        int ipiv[3] = {2, 3, 1};
        double x[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

        pdlapiv_(&forwrd, &m, &n, x, &ix, &jx, descx, ipiv, descipiv);

        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "pdlapiv col0 row0");
        ASSERT_EQ_DBL(x[1], 6.0, 1.0e-12, "pdlapiv col0 row1");
        ASSERT_EQ_DBL(x[4], 3.0, 1.0e-12, "pdlapiv col2 row0");
        ASSERT_EQ_DBL(x[5], 4.0, 1.0e-12, "pdlapiv col2 row1");
    }

    {
        int forwrd = 1, m = 2, n = 3, ix = 1, jx = 1;
        int descx[9] = {0}, descipiv[9] = {0};
        int ipiv[3] = {2, 3, 1};
        float _Complex x[6] = {c32(1.0F, 1.0F), c32(2.0F, -1.0F), c32(3.0F, 0.0F),
                               c32(4.0F, 1.0F), c32(5.0F, -1.0F), c32(6.0F, 2.0F)};

        pclapiv_(&forwrd, &m, &n, x, &ix, &jx, descx, ipiv, descipiv);

        assert_c32_eq(x[0], 3.0F, 0.0F, 1.0e-6F, "pclapiv col0 row0");
        assert_c32_eq(x[1], 4.0F, 1.0F, 1.0e-6F, "pclapiv col0 row1");
        assert_c32_eq(x[4], 1.0F, 1.0F, 1.0e-6F, "pclapiv col2 row0");
        assert_c32_eq(x[5], 2.0F, -1.0F, 1.0e-6F, "pclapiv col2 row1");
    }

    {
        int forwrd = 0, m = 2, n = 3, ix = 1, jx = 1;
        int descx[9] = {0}, descipiv[9] = {0};
        int ipiv[3] = {2, 3, 1};
        double _Complex x[6] = {c64(1.0, 1.0), c64(2.0, -1.0), c64(3.0, 0.0),
                                c64(4.0, 1.0), c64(5.0, -1.0), c64(6.0, 2.0)};

        pzlapiv_(&forwrd, &m, &n, x, &ix, &jx, descx, ipiv, descipiv);

        assert_c64_eq(x[0], 5.0, -1.0, 1.0e-12, "pzlapiv col0 row0");
        assert_c64_eq(x[1], 6.0, 2.0, 1.0e-12, "pzlapiv col0 row1");
        assert_c64_eq(x[4], 3.0, 0.0, 1.0e-12, "pzlapiv col2 row0");
        assert_c64_eq(x[5], 4.0, 1.0, 1.0e-12, "pzlapiv col2 row1");
    }
}

static void test_plap2d_family(void) {
    TEST_CASE("p?lap2d copies and converts matrices as expected");

    {
        int m = 2, n = 2, lda = 2, ib = 1, jb = 1;
        int descb[9] = {0};
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        pslap2d_(&m, &n, a, &lda, b, &ib, &jb, descb);

        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-6F, "pslap2d b0");
        ASSERT_EQ_FLT(b[3], 4.0F, 1.0e-6F, "pslap2d b3");
    }

    {
        int m = 2, n = 2, lda = 2, ib = 1, jb = 1;
        int descb[9] = {0};
        double a[4] = {-1.0, 2.5, 3.5, -4.5};
        double b[4] = {0.0, 0.0, 0.0, 0.0};

        pdlap2d_(&m, &n, a, &lda, b, &ib, &jb, descb);

        ASSERT_EQ_DBL(b[0], -1.0, 1.0e-12, "pdlap2d b0");
        ASSERT_EQ_DBL(b[2], 3.5, 1.0e-12, "pdlap2d b2");
    }

    {
        int m = 2, n = 2, ia = 1, ja = 1, ib = 1, jb = 1, info = -1;
        int desca[9] = {0}, descb[9] = {0};
        float _Complex a[4] = {c32(1.0F, 2.0F), c32(3.0F, -4.0F), c32(5.0F, 0.5F), c32(7.0F, 8.0F)};
        double _Complex b[4] = {0};

        pclap2d_(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 0, "pclap2d info");
        assert_c64_eq(b[0], 1.0, 2.0, 1.0e-12, "pclap2d b0");
        assert_c64_eq(b[3], 7.0, 8.0, 1.0e-12, "pclap2d b3");
    }

    {
        int m = 2, n = 2, ia = 1, ja = 1, ib = 1, jb = 1, info = -1;
        int desca[9] = {0}, descb[9] = {0};
        double _Complex a[4] = {c64(1.5, -2.0), c64(3.25, 4.5), c64(-5.0, 6.0), c64(7.75, -8.5)};
        float _Complex b[4] = {0};

        pzlap2d_(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 0, "pzlap2d info");
        assert_c32_eq(b[0], 1.5F, -2.0F, 1.0e-6F, "pzlap2d b0");
        assert_c32_eq(b[2], -5.0F, 6.0F, 1.0e-6F, "pzlap2d b2");
    }
}

static void test_plap2e_family(void) {
    TEST_CASE("p?lap2e copies replicated data correctly");

    {
        int m = 2, n = 2, ia = 1, ja = 1, ib = 1, jb = 1, info = -1;
        int desca[9] = {0}, descb[9] = {0};
        float a[4] = {2.0F, 4.0F, 6.0F, 8.0F};
        float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        pslap2e_(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 0, "pslap2e info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-6F, "pslap2e b0");
        ASSERT_EQ_FLT(b[3], 8.0F, 1.0e-6F, "pslap2e b3");
    }

    {
        int m = 1, n = 3, ia = 1, ja = 1, ib = 1, jb = 1, info = -1;
        int desca[9] = {0}, descb[9] = {0};
        double a[3] = {1.0, -2.0, 3.5};
        double b[3] = {0.0, 0.0, 0.0};

        pdlap2e_(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 0, "pdlap2e info");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "pdlap2e b0");
        ASSERT_EQ_DBL(b[2], 3.5, 1.0e-12, "pdlap2e b2");
    }

    {
        int m = 2, n = 1, ia = 1, ja = 1, ib = 1, jb = 1, info = -1;
        int desca[9] = {0}, descb[9] = {0};
        float _Complex a[2] = {c32(1.0F, -1.0F), c32(2.5F, 3.0F)};
        float _Complex b[2] = {0};

        pclap2e_(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 0, "pclap2e info");
        assert_c32_eq(b[0], 1.0F, -1.0F, 1.0e-6F, "pclap2e b0");
        assert_c32_eq(b[1], 2.5F, 3.0F, 1.0e-6F, "pclap2e b1");
    }

    {
        int m = 2, n = 1, ia = 1, ja = 1, ib = 1, jb = 1, info = -1;
        int desca[9] = {0}, descb[9] = {0};
        double _Complex a[2] = {c64(1.0, -1.0), c64(2.5, 3.0)};
        double _Complex b[2] = {0};

        pzlap2e_(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 0, "pzlap2e info");
        assert_c64_eq(b[0], 1.0, -1.0, 1.0e-12, "pzlap2e b0");
        assert_c64_eq(b[1], 2.5, 3.0, 1.0e-12, "pzlap2e b1");
    }
}

static void test_plarfg_family(void) {
    TEST_CASE("p?larfg forwards Householder reflector generation correctly");

    {
        int n = 2, iax = 1, jax = 1, ix = 1, jx = 1, incx = 1;
        int descx[9] = {0};
        float alpha = 1.0F;
        float x[1] = {1.0F};
        float tau = 0.0F;

        pslarfg_(&n, &alpha, &iax, &jax, x, &ix, &jx, descx, &incx, &tau);

        ASSERT_EQ_FLT(alpha, -1.41421356F, 1.0e-5F, "pslarfg alpha");
        ASSERT_EQ_FLT(x[0], 0.41421356F, 1.0e-5F, "pslarfg x0");
        ASSERT_EQ_FLT(tau, 1.70710678F, 1.0e-5F, "pslarfg tau");
    }

    {
        int n = 3, iax = 1, jax = 1, ix = 1, jx = 1, incx = 2;
        int descx[9] = {0};
        double alpha = 2.0;
        double x[4] = {1.0, 99.0, 2.0, 88.0};
        double tau = 0.0;

        pdlarfg_(&n, &alpha, &iax, &jax, x, &ix, &jx, descx, &incx, &tau);

        ASSERT_EQ_DBL(alpha, -3.0, 1.0e-12, "pdlarfg alpha");
        ASSERT_EQ_DBL(x[0], 0.2, 1.0e-12, "pdlarfg x0");
        ASSERT_EQ_DBL(x[2], 0.4, 1.0e-12, "pdlarfg x2");
        ASSERT_EQ_DBL(x[1], 99.0, 1.0e-12, "pdlarfg unused x1");
        ASSERT_EQ_DBL(tau, 1.6666666666666667, 1.0e-12, "pdlarfg tau");
    }

    {
        int n = 2, iax = 1, jax = 1, ix = 1, jx = 1, incx = 1;
        int descx[9] = {0};
        float _Complex alpha = c32(1.0F, 1.0F);
        float _Complex x[1] = {c32(0.0F, 0.0F)};
        float _Complex tau = c32(0.0F, 0.0F);

        pclarfg_(&n, &alpha, &iax, &jax, x, &ix, &jx, descx, &incx, &tau);

        assert_c32_eq(alpha, -1.41421356F, 0.0F, 1.0e-5F, "pclarfg alpha");
        assert_c32_eq(x[0], 0.0F, 0.0F, 1.0e-6F, "pclarfg x0");
        assert_c32_eq(tau, 1.70710678F, -0.70710678F, 1.0e-5F, "pclarfg tau");
    }

    {
        int n = 2, iax = 1, jax = 1, ix = 1, jx = 1, incx = 1;
        int descx[9] = {0};
        double _Complex alpha = c64(1.0, 0.0);
        double _Complex x[1] = {c64(1.0, 0.0)};
        double _Complex tau = c64(0.0, 0.0);

        pzlarfg_(&n, &alpha, &iax, &jax, x, &ix, &jx, descx, &incx, &tau);

        assert_c64_eq(alpha, -1.4142135623730951, 0.0, 1.0e-12, "pzlarfg alpha");
        assert_c64_eq(x[0], 0.4142135623730951, 0.0, 1.0e-12, "pzlarfg x0");
        assert_c64_eq(tau, 1.7071067811865475, 0.0, 1.0e-12, "pzlarfg tau");
    }
}

static void test_plartg_family(void) {
    TEST_CASE("p?lartg forwards Givens rotation generation correctly");

    {
        int ictxt = 0;
        float f = 3.0F, g = 4.0F, cs = 0.0F, sn = 0.0F, r = 0.0F;

        pslartg_(&f, &g, &cs, &sn, &r, &ictxt);

        ASSERT_EQ_FLT(cs, 0.6F, 1.0e-6F, "pslartg cs");
        ASSERT_EQ_FLT(sn, 0.8F, 1.0e-6F, "pslartg sn");
        ASSERT_EQ_FLT(r, 5.0F, 1.0e-6F, "pslartg r");
    }

    {
        int ictxt = 0;
        double f = 0.0, g = -2.0, cs = -1.0, sn = 0.0, r = 0.0;

        pdlartg_(&f, &g, &cs, &sn, &r, &ictxt);

        ASSERT_EQ_DBL(cs, 0.0, 1.0e-12, "pdlartg cs");
        ASSERT_EQ_DBL(sn, -1.0, 1.0e-12, "pdlartg sn");
        ASSERT_EQ_DBL(r, 2.0, 1.0e-12, "pdlartg r");
    }

    {
        int ictxt = 0;
        float _Complex f = c32(0.0F, 0.0F);
        float _Complex g = c32(3.0F, -4.0F);
        float cs = 0.0F;
        float _Complex sn = c32(0.0F, 0.0F);
        float _Complex r = c32(0.0F, 0.0F);

        pclartg_(&f, &g, &cs, &sn, &r, &ictxt);

        ASSERT_EQ_FLT(cs, 0.0F, 1.0e-6F, "pclartg cs");
        assert_c32_eq(sn, 0.6F, 0.8F, 1.0e-6F, "pclartg sn");
        assert_c32_eq(r, 5.0F, 0.0F, 1.0e-6F, "pclartg r");
    }

    {
        int ictxt = 0;
        double _Complex f = c64(3.0, 0.0);
        double _Complex g = c64(4.0, 0.0);
        double cs = 0.0;
        double _Complex sn = c64(0.0, 0.0);
        double _Complex r = c64(0.0, 0.0);

        pzlartg_(&f, &g, &cs, &sn, &r, &ictxt);

        ASSERT_EQ_DBL(cs, 0.6, 1.0e-12, "pzlartg cs");
        assert_c64_eq(sn, 0.8, 0.0, 1.0e-12, "pzlartg sn");
        assert_c64_eq(r, 5.0, 0.0, 1.0e-12, "pzlartg r");
    }
}

int main(void) {
    srand(42);

    test_plaset_family();
    test_plascl_family();
    test_plapiv_family();
    test_plap2d_family();
    test_plap2e_family();
    test_plarfg_family();
    test_plartg_family();

    print_test_summary("ScaLAPACK wrapper strengthening");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
