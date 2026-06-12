/**
 * test_gemmt_basic.c - Tests for GEMMT (triangular result matrix-matrix multiply)
 * Covers sgemmt, dgemmt, cgemmt, zgemmt and their cblas_ / Fortran wrappers.
 *
 * Test matrix (col-major, 2x2), transa='N', transb='N':
 *   A stored as {1,3,2,4}  => A = [[1,2],[3,4]]
 *   B stored as {5,6,7,8}  => B = [[5,6],[7,8]]
 *   Full A*B col-major: {17,39,23,53}  =>  [[17,23],[39,53]]
 *   uplo='U': update indices 0,2,3 (C(0,0),C(0,1),C(1,1)); leave index 1 (C(1,0)) untouched
 *   uplo='L': update indices 0,1,3 (C(0,0),C(1,0),C(1,1)); leave index 2 (C(0,1)) untouched
 */

#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>
#include <string.h>

/* Helper to build complex values without complex.h */
static float _Complex fc(float r, float i) {
    float _Complex v = 0.0f;
    __real__(v) = r;
    __imag__(v) = i;
    return v;
}
static double _Complex zc(double r, double i) {
    double _Complex v = 0.0;
    __real__(v) = r;
    __imag__(v) = i;
    return v;
}

/* Plain-C interfaces */
extern void sgemmt(char uplo, char transa, char transb, int n, int k,
                   float alpha, const float *a, int lda, const float *b, int ldb,
                   float beta, float *c, int ldc);
extern void dgemmt(char uplo, char transa, char transb, int n, int k,
                   double alpha, const double *a, int lda, const double *b, int ldb,
                   double beta, double *c, int ldc);
extern void cgemmt(char uplo, char transa, char transb, int n, int k,
                   float _Complex alpha, const float _Complex *a, int lda,
                   const float _Complex *b, int ldb,
                   float _Complex beta, float _Complex *c, int ldc);
extern void zgemmt(char uplo, char transa, char transb, int n, int k,
                   double _Complex alpha, const double _Complex *a, int lda,
                   const double _Complex *b, int ldb,
                   double _Complex beta, double _Complex *c, int ldc);

/* cblas_ interfaces */
extern void cblas_sgemmt(char uplo, char transa, char transb, int n, int k,
                         float alpha, const float *a, int lda, const float *b, int ldb,
                         float beta, float *c, int ldc);
extern void cblas_dgemmt(char uplo, char transa, char transb, int n, int k,
                         double alpha, const double *a, int lda, const double *b, int ldb,
                         double beta, double *c, int ldc);
extern void cblas_cgemmt(char uplo, char transa, char transb, int n, int k,
                         float _Complex alpha, const float _Complex *a, int lda,
                         const float _Complex *b, int ldb,
                         float _Complex beta, float _Complex *c, int ldc);
extern void cblas_zgemmt(char uplo, char transa, char transb, int n, int k,
                         double _Complex alpha, const double _Complex *a, int lda,
                         const double _Complex *b, int ldb,
                         double _Complex beta, double _Complex *c, int ldc);

/* Fortran interfaces */
extern void sgemmt_(char *uplo, char *transa, char *transb, int *n, int *k,
                    float *alpha, const float *a, int *lda, const float *b, int *ldb,
                    float *beta, float *c, int *ldc);
extern void dgemmt_(char *uplo, char *transa, char *transb, int *n, int *k,
                    double *alpha, const double *a, int *lda, const double *b, int *ldb,
                    double *beta, double *c, int *ldc);

/* ------------------------------------------------------------------ */

static void test_sgemmt(void) {
    TEST_SUITE("sgemmt single precision");
    TEST_CASE("upper triangle 2x2");
    {
        const float a[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c[4]       = {0.0f, 0.0f, 0.0f, 0.0f};
        const float expected[4] = {17.0f, 0.0f, 23.0f, 53.0f};
        sgemmt('U', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 0.0f, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5f), "sgemmt upper triangle");
    }
    TEST_CASE("lower triangle 2x2");
    {
        const float a[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c[4]       = {0.0f, 0.0f, 0.0f, 0.0f};
        const float expected[4] = {17.0f, 39.0f, 0.0f, 53.0f};
        sgemmt('L', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 0.0f, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5f), "sgemmt lower triangle");
    }
    TEST_CASE("beta scaling");
    {
        const float a[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c[4] = {10.0f, 0.0f, 20.0f, 30.0f};
        const float expected[4] = {37.0f, 0.0f, 63.0f, 113.0f};
        sgemmt('U', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 2.0f, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5f), "sgemmt beta scaling");
    }
    TEST_CASE("zero dimension quick return leaves C unchanged");
    {
        const float a[1] = {NAN};
        const float b[1] = {-INFINITY};
        float c[4] = {NAN, -0.0f, INFINITY, FLT_TRUE_MIN};
        const float original[4] = {NAN, -0.0f, INFINITY, FLT_TRUE_MIN};

        sgemmt('U', 'N', 'N', 0, 2, 1.25f, a, 1, b, 1, -0.5f, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, original, 4, 0.0f), "sgemmt zero-dimension quick return");
    }
    TEST_CASE("k=0 scales stored upper triangle by beta");
    {
        const float a[1] = {NAN};
        const float b[1] = {-INFINITY};
        float c[4] = {NAN, FLT_TRUE_MIN, INFINITY, -0.0f};
        const float expected[4] = {NAN, FLT_TRUE_MIN, -INFINITY, 0.0f};

        sgemmt('U', 'N', 'N', 2, 0, 1.25f, a, 1, b, 1, -0.5f, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0f), "sgemmt k=0 beta scaling");
    }
    TEST_CASE("invalid ldc leaves C unchanged");
    {
        const float a[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c[4] = {NAN, -0.0f, INFINITY, FLT_TRUE_MIN};
        const float original[4] = {NAN, -0.0f, INFINITY, FLT_TRUE_MIN};

        sgemmt('U', 'N', 'N', 2, 2, 1.25f, a, 2, b, 2, -0.5f, c, 0);
        ASSERT_TRUE(compare_float_array_ieee(c, original, 4, 0.0f), "sgemmt invalid ldc no-op");
    }
}

static void test_dgemmt(void) {
    TEST_SUITE("dgemmt double precision");
    TEST_CASE("upper triangle 2x2");
    {
        const double a[4] = {1.0, 3.0, 2.0, 4.0};
        const double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4]       = {0.0, 0.0, 0.0, 0.0};
        const double expected[4] = {17.0, 0.0, 23.0, 53.0};
        dgemmt('U', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "dgemmt upper triangle");
    }
    TEST_CASE("lower triangle 2x2");
    {
        const double a[4] = {1.0, 3.0, 2.0, 4.0};
        const double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4]       = {0.0, 0.0, 0.0, 0.0};
        const double expected[4] = {17.0, 39.0, 0.0, 53.0};
        dgemmt('L', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "dgemmt lower triangle");
    }
    TEST_CASE("zero dimension quick return leaves C unchanged");
    {
        const double a[1] = {NAN};
        const double b[1] = {-INFINITY};
        double c[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        const double original[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        dgemmt('U', 'N', 'N', 0, 2, 1.25, a, 1, b, 1, -0.5, c, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, original, 4, 0.0), "dgemmt zero-dimension quick return");
    }
    TEST_CASE("k=0 scales stored upper triangle by beta");
    {
        const double a[1] = {NAN};
        const double b[1] = {-INFINITY};
        double c[4] = {NAN, DBL_TRUE_MIN, INFINITY, -0.0};
        const double expected[4] = {NAN, DBL_TRUE_MIN, -INFINITY, 0.0};

        dgemmt('U', 'N', 'N', 2, 0, 1.25, a, 1, b, 1, -0.5, c, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "dgemmt k=0 beta scaling");
    }
    TEST_CASE("invalid ldc leaves C unchanged");
    {
        const double a[4] = {1.0, 3.0, 2.0, 4.0};
        const double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        const double original[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        dgemmt('U', 'N', 'N', 2, 2, 1.25, a, 2, b, 2, -0.5, c, 0);
        ASSERT_TRUE(compare_double_array_ieee(c, original, 4, 0.0), "dgemmt invalid ldc no-op");
    }
}

static void test_cgemmt(void) {
    TEST_SUITE("cgemmt complex single precision");
    TEST_CASE("upper triangle 2x2, real-valued inputs");
    {
        float _Complex a[4] = {fc(1,0), fc(3,0), fc(2,0), fc(4,0)};
        float _Complex b[4] = {fc(5,0), fc(6,0), fc(7,0), fc(8,0)};
        float _Complex c[4] = {fc(0,0), fc(0,0), fc(0,0), fc(0,0)};
        const float _Complex expected[4] = {fc(17.0f, 0.0f), fc(0.0f, 0.0f), fc(23.0f, 0.0f), fc(53.0f, 0.0f)};
        cgemmt('U', 'N', 'N', 2, 2, fc(1,0), a, 2, b, 2, fc(0,0), c, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 1.0e-5f), "cgemmt upper triangle");
    }
    TEST_CASE("lower triangle complex alpha with beta scaling");
    {
        float _Complex a[4] = {fc(1.0f, 2.0f), fc(4.0f, 0.5f), fc(3.0f, -1.0f), fc(-2.0f, 1.0f)};
        float _Complex b[4] = {fc(1.0f, 0.0f), fc(0.0f, 0.0f), fc(0.0f, 0.0f), fc(1.0f, 0.0f)};
        float _Complex c[4] = {fc(0.25f, -0.5f), fc(1.0f, 1.25f), fc(7.0f, -8.0f), fc(-1.5f, 0.75f)};
        const float _Complex expected[4] = {fc(2.75f, -0.5f), fc(3.5f, -2.5f), fc(7.0f, -8.0f), fc(-1.5f, 3.25f)};

        cgemmt('L', 'N', 'N', 2, 2, fc(0.5f, -1.0f), a, 2, b, 2, fc(1.0f, 0.0f), c, 2);

        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 1.0e-5f), "cgemmt lower triangle");
    }
    TEST_CASE("zero dimension quick return leaves C unchanged");
    {
        const float _Complex a[1] = {fc(NAN, -0.0f)};
        const float _Complex b[1] = {fc(INFINITY, -INFINITY)};
        float _Complex c[4] = {fc(NAN, -0.0f), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN), fc(0.0f, -0.0f)};
        const float _Complex original[4] = {fc(NAN, -0.0f), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN),
                                            fc(0.0f, -0.0f)};

        cgemmt('U', 'N', 'N', 0, 2, fc(1.25f, -0.5f), a, 1, b, 1, fc(-0.5f, 0.25f), c, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, original, 4, 0.0f), "cgemmt zero-dimension quick return");
    }
    TEST_CASE("k=0 scales stored upper triangle by beta");
    {
        const float _Complex a[1] = {fc(NAN, -0.0f)};
        const float _Complex b[1] = {fc(INFINITY, -INFINITY)};
        float _Complex c[4] = {fc(1.0f, -0.0f), fc(NAN, -INFINITY), fc(-2.0f, 2.0f), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        const float _Complex expected[4] = {fc(0.0f, 1.0f), fc(NAN, -INFINITY), fc(-2.0f, -2.0f),
                                            fc(FLT_TRUE_MIN, FLT_TRUE_MIN)};

        cgemmt('U', 'N', 'N', 2, 0, fc(1.25f, -0.5f), a, 1, b, 1, fc(0.0f, 1.0f), c, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 0.0f), "cgemmt k=0 beta scaling");
    }
    TEST_CASE("invalid ldc leaves C unchanged");
    {
        const float _Complex a[4] = {fc(1.0f, 2.0f), fc(4.0f, 0.5f), fc(3.0f, -1.0f), fc(-2.0f, 1.0f)};
        const float _Complex b[4] = {fc(1.0f, 0.0f), fc(0.0f, 0.0f), fc(0.0f, 0.0f), fc(1.0f, 0.0f)};
        float _Complex c[4] = {fc(NAN, -0.0f), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN), fc(0.0f, -0.0f)};
        const float _Complex original[4] = {fc(NAN, -0.0f), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN),
                                            fc(0.0f, -0.0f)};

        cgemmt('U', 'N', 'N', 2, 2, fc(1.25f, -0.5f), a, 2, b, 2, fc(-0.5f, 0.25f), c, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, original, 4, 0.0f), "cgemmt invalid ldc no-op");
    }
}

static void test_zgemmt(void) {
    TEST_SUITE("zgemmt complex double precision");
    TEST_CASE("upper triangle 2x2, real-valued inputs");
    {
        double _Complex a[4] = {zc(1,0), zc(3,0), zc(2,0), zc(4,0)};
        double _Complex b[4] = {zc(5,0), zc(6,0), zc(7,0), zc(8,0)};
        double _Complex c[4] = {zc(0,0), zc(0,0), zc(0,0), zc(0,0)};
        const double _Complex expected[4] = {zc(17.0, 0.0), zc(0.0, 0.0), zc(23.0, 0.0), zc(53.0, 0.0)};
        zgemmt('U', 'N', 'N', 2, 2, zc(1,0), a, 2, b, 2, zc(0,0), c, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 1.0e-12), "zgemmt upper triangle");
    }
    TEST_CASE("lower triangle complex alpha with beta scaling");
    {
        double _Complex a[4] = {zc(1.0, 2.0), zc(4.0, 0.5), zc(3.0, -1.0), zc(-2.0, 1.0)};
        double _Complex b[4] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
        double _Complex c[4] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(7.0, -8.0), zc(-1.5, 0.75)};
        const double _Complex expected[4] = {zc(2.75, -0.5), zc(3.5, -2.5), zc(7.0, -8.0), zc(-1.5, 3.25)};

        zgemmt('L', 'N', 'N', 2, 2, zc(0.5, -1.0), a, 2, b, 2, zc(1.0, 0.0), c, 2);

        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 1.0e-12), "zgemmt lower triangle");
    }
    TEST_CASE("zero dimension quick return leaves C unchanged");
    {
        const double _Complex a[1] = {zc(NAN, -0.0)};
        const double _Complex b[1] = {zc(INFINITY, -INFINITY)};
        double _Complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN), zc(0.0, -0.0)};
        const double _Complex original[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN), zc(0.0, -0.0)};

        zgemmt('U', 'N', 'N', 0, 2, zc(1.25, -0.5), a, 1, b, 1, zc(-0.5, 0.25), c, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, original, 4, 0.0), "zgemmt zero-dimension quick return");
    }
    TEST_CASE("k=0 scales stored upper triangle by beta");
    {
        const double _Complex a[1] = {zc(NAN, -0.0)};
        const double _Complex b[1] = {zc(INFINITY, -INFINITY)};
        double _Complex c[4] = {zc(1.0, -0.0), zc(NAN, -INFINITY), zc(-2.0, 2.0), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        const double _Complex expected[4] = {zc(0.0, 1.0), zc(NAN, -INFINITY), zc(-2.0, -2.0),
                                             zc(DBL_TRUE_MIN, DBL_TRUE_MIN)};

        zgemmt('U', 'N', 'N', 2, 0, zc(1.25, -0.5), a, 1, b, 1, zc(0.0, 1.0), c, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 0.0), "zgemmt k=0 beta scaling");
    }
    TEST_CASE("invalid ldc leaves C unchanged");
    {
        const double _Complex a[4] = {zc(1.0, 2.0), zc(4.0, 0.5), zc(3.0, -1.0), zc(-2.0, 1.0)};
        const double _Complex b[4] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
        double _Complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN), zc(0.0, -0.0)};
        const double _Complex original[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN), zc(0.0, -0.0)};

        zgemmt('U', 'N', 'N', 2, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.5, 0.25), c, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, original, 4, 0.0), "zgemmt invalid ldc no-op");
    }
}

static void test_cblas_gemmt(void) {
    TEST_SUITE("cblas gemmt wrappers");
    TEST_CASE("cblas_sgemmt matches sgemmt");
    {
        const float a[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float c2[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        sgemmt('U', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 0.0f, c1, 2);
        cblas_sgemmt('U', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 0.0f, c2, 2);
        ASSERT_TRUE(compare_float_array_ieee(c1, c2, 4, 1e-6f), "cblas_sgemmt == sgemmt");
    }
    TEST_CASE("cblas_dgemmt matches dgemmt");
    {
        const double a[4] = {1.0, 3.0, 2.0, 4.0};
        const double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c1[4] = {0.0, 0.0, 0.0, 0.0};
        double c2[4] = {0.0, 0.0, 0.0, 0.0};
        dgemmt('U', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c1, 2);
        cblas_dgemmt('U', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c2, 2);
        ASSERT_TRUE(compare_double_array_ieee(c1, c2, 4, 1e-12), "cblas_dgemmt == dgemmt");
    }
    TEST_CASE("cblas_cgemmt matches cgemmt on lower triangle complex case");
    {
        const float _Complex a[4] = {fc(1.0f, 2.0f), fc(4.0f, 0.5f), fc(3.0f, -1.0f), fc(-2.0f, 1.0f)};
        const float _Complex b[4] = {fc(1.0f, 0.0f), fc(0.0f, 0.0f), fc(0.0f, 0.0f), fc(1.0f, 0.0f)};
        float _Complex c1[4] = {fc(0.25f, -0.5f), fc(1.0f, 1.25f), fc(7.0f, -8.0f), fc(-1.5f, 0.75f)};
        float _Complex c2[4] = {fc(0.25f, -0.5f), fc(1.0f, 1.25f), fc(7.0f, -8.0f), fc(-1.5f, 0.75f)};

        cgemmt('L', 'N', 'N', 2, 2, fc(0.5f, -1.0f), a, 2, b, 2, fc(1.0f, 0.0f), c1, 2);
        cblas_cgemmt('L', 'N', 'N', 2, 2, fc(0.5f, -1.0f), a, 2, b, 2, fc(1.0f, 0.0f), c2, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c2, c1, 4, 1.0e-5f), "cblas_cgemmt == cgemmt");
    }
    TEST_CASE("cblas_zgemmt matches zgemmt on lower triangle complex case");
    {
        const double _Complex a[4] = {zc(1.0, 2.0), zc(4.0, 0.5), zc(3.0, -1.0), zc(-2.0, 1.0)};
        const double _Complex b[4] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
        double _Complex c1[4] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(7.0, -8.0), zc(-1.5, 0.75)};
        double _Complex c2[4] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(7.0, -8.0), zc(-1.5, 0.75)};

        zgemmt('L', 'N', 'N', 2, 2, zc(0.5, -1.0), a, 2, b, 2, zc(1.0, 0.0), c1, 2);
        cblas_zgemmt('L', 'N', 'N', 2, 2, zc(0.5, -1.0), a, 2, b, 2, zc(1.0, 0.0), c2, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c2, c1, 4, 1.0e-12), "cblas_zgemmt == zgemmt");
    }
}

static void test_fortran_gemmt(void) {
    TEST_SUITE("Fortran gemmt wrappers");
    TEST_CASE("sgemmt_ matches sgemmt");
    {
        const float a[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float c2[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        sgemmt('U', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 0.0f, c1, 2);
        char uplo = 'U', ta = 'N', tb = 'N';
        int n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;
        float alpha = 1.0f, beta = 0.0f;
        sgemmt_(&uplo, &ta, &tb, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c2, &ldc);
        ASSERT_TRUE(compare_float_array_ieee(c1, c2, 4, 1e-6f), "sgemmt_ == sgemmt");
    }
    TEST_CASE("dgemmt_ matches dgemmt");
    {
        const double a[4] = {1.0, 3.0, 2.0, 4.0};
        const double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c1[4] = {0.0, 0.0, 0.0, 0.0};
        double c2[4] = {0.0, 0.0, 0.0, 0.0};
        dgemmt('U', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c1, 2);
        char uplo = 'U', ta = 'N', tb = 'N';
        int n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;
        double alpha = 1.0, beta = 0.0;
        dgemmt_(&uplo, &ta, &tb, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c2, &ldc);
        ASSERT_TRUE(compare_double_array_ieee(c1, c2, 4, 1e-12), "dgemmt_ == dgemmt");
    }
}

int main(void) {
    srand(42);
    test_sgemmt();
    test_dgemmt();
    test_cgemmt();
    test_zgemmt();
    test_cblas_gemmt();
    test_fortran_gemmt();
    print_test_summary("gemmt");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
