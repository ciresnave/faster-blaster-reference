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
        sgemmt('U', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 0.0f, c, 2);
        ASSERT_EQ_FLT(c[0], 17.0f, 1e-5f, "C(0,0)");
        ASSERT_EQ_FLT(c[1],  0.0f, 1e-5f, "C(1,0) unchanged");
        ASSERT_EQ_FLT(c[2], 23.0f, 1e-5f, "C(0,1)");
        ASSERT_EQ_FLT(c[3], 53.0f, 1e-5f, "C(1,1)");
    }
    TEST_CASE("lower triangle 2x2");
    {
        const float a[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c[4]       = {0.0f, 0.0f, 0.0f, 0.0f};
        sgemmt('L', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 0.0f, c, 2);
        ASSERT_EQ_FLT(c[0], 17.0f, 1e-5f, "C(0,0)");
        ASSERT_EQ_FLT(c[1], 39.0f, 1e-5f, "C(1,0)");
        ASSERT_EQ_FLT(c[2],  0.0f, 1e-5f, "C(0,1) unchanged");
        ASSERT_EQ_FLT(c[3], 53.0f, 1e-5f, "C(1,1)");
    }
    TEST_CASE("beta scaling");
    {
        const float a[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c[4] = {10.0f, 0.0f, 20.0f, 30.0f};
        sgemmt('U', 'N', 'N', 2, 2, 1.0f, a, 2, b, 2, 2.0f, c, 2);
        ASSERT_EQ_FLT(c[0], 17.0f + 20.0f, 1e-5f, "C(0,0) scaled");
        ASSERT_EQ_FLT(c[1],  0.0f,          1e-5f, "C(1,0) unchanged");
        ASSERT_EQ_FLT(c[2], 23.0f + 40.0f, 1e-5f, "C(0,1) scaled");
        ASSERT_EQ_FLT(c[3], 53.0f + 60.0f, 1e-5f, "C(1,1) scaled");
    }
}

static void test_dgemmt(void) {
    TEST_SUITE("dgemmt double precision");
    TEST_CASE("upper triangle 2x2");
    {
        const double a[4] = {1.0, 3.0, 2.0, 4.0};
        const double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4]       = {0.0, 0.0, 0.0, 0.0};
        dgemmt('U', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c, 2);
        ASSERT_EQ_DBL(c[0], 17.0, 1e-12, "C(0,0)");
        ASSERT_EQ_DBL(c[1],  0.0, 1e-12, "C(1,0) unchanged");
        ASSERT_EQ_DBL(c[2], 23.0, 1e-12, "C(0,1)");
        ASSERT_EQ_DBL(c[3], 53.0, 1e-12, "C(1,1)");
    }
    TEST_CASE("lower triangle 2x2");
    {
        const double a[4] = {1.0, 3.0, 2.0, 4.0};
        const double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4]       = {0.0, 0.0, 0.0, 0.0};
        dgemmt('L', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c, 2);
        ASSERT_EQ_DBL(c[0], 17.0, 1e-12, "C(0,0)");
        ASSERT_EQ_DBL(c[1], 39.0, 1e-12, "C(1,0)");
        ASSERT_EQ_DBL(c[2],  0.0, 1e-12, "C(0,1) unchanged");
        ASSERT_EQ_DBL(c[3], 53.0, 1e-12, "C(1,1)");
    }
}

static void test_cgemmt(void) {
    TEST_SUITE("cgemmt complex single precision");
    TEST_CASE("upper triangle 2x2, real-valued inputs");
    {
        float _Complex a[4] = {fc(1,0), fc(3,0), fc(2,0), fc(4,0)};
        float _Complex b[4] = {fc(5,0), fc(6,0), fc(7,0), fc(8,0)};
        float _Complex c[4] = {fc(0,0), fc(0,0), fc(0,0), fc(0,0)};
        cgemmt('U', 'N', 'N', 2, 2, fc(1,0), a, 2, b, 2, fc(0,0), c, 2);
        ASSERT_EQ_FLT(__real__(c[0]), 17.0f, 1e-5f, "C(0,0) real");
        ASSERT_EQ_FLT(__imag__(c[0]),  0.0f, 1e-5f, "C(0,0) imag");
        ASSERT_EQ_FLT(__real__(c[1]),  0.0f, 1e-5f, "C(1,0) unchanged real");
        ASSERT_EQ_FLT(__imag__(c[1]),  0.0f, 1e-5f, "C(1,0) unchanged imag");
        ASSERT_EQ_FLT(__real__(c[2]), 23.0f, 1e-5f, "C(0,1) real");
        ASSERT_EQ_FLT(__real__(c[3]), 53.0f, 1e-5f, "C(1,1) real");
    }
}

static void test_zgemmt(void) {
    TEST_SUITE("zgemmt complex double precision");
    TEST_CASE("upper triangle 2x2, real-valued inputs");
    {
        double _Complex a[4] = {zc(1,0), zc(3,0), zc(2,0), zc(4,0)};
        double _Complex b[4] = {zc(5,0), zc(6,0), zc(7,0), zc(8,0)};
        double _Complex c[4] = {zc(0,0), zc(0,0), zc(0,0), zc(0,0)};
        zgemmt('U', 'N', 'N', 2, 2, zc(1,0), a, 2, b, 2, zc(0,0), c, 2);
        ASSERT_EQ_DBL(__real__(c[0]), 17.0, 1e-12, "C(0,0) real");
        ASSERT_EQ_DBL(__imag__(c[0]),  0.0, 1e-12, "C(0,0) imag");
        ASSERT_EQ_DBL(__real__(c[1]),  0.0, 1e-12, "C(1,0) unchanged real");
        ASSERT_EQ_DBL(__imag__(c[1]),  0.0, 1e-12, "C(1,0) unchanged imag");
        ASSERT_EQ_DBL(__real__(c[2]), 23.0, 1e-12, "C(0,1) real");
        ASSERT_EQ_DBL(__real__(c[3]), 53.0, 1e-12, "C(1,1) real");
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
        ASSERT_TRUE(compare_float_array(c1, c2, 4, 1e-6f), "cblas_sgemmt == sgemmt");
    }
    TEST_CASE("cblas_dgemmt matches dgemmt");
    {
        const double a[4] = {1.0, 3.0, 2.0, 4.0};
        const double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c1[4] = {0.0, 0.0, 0.0, 0.0};
        double c2[4] = {0.0, 0.0, 0.0, 0.0};
        dgemmt('U', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c1, 2);
        cblas_dgemmt('U', 'N', 'N', 2, 2, 1.0, a, 2, b, 2, 0.0, c2, 2);
        ASSERT_TRUE(compare_double_array(c1, c2, 4, 1e-12), "cblas_dgemmt == dgemmt");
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
        ASSERT_TRUE(compare_float_array(c1, c2, 4, 1e-6f), "sgemmt_ == sgemmt");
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
        ASSERT_TRUE(compare_double_array(c1, c2, 4, 1e-12), "dgemmt_ == dgemmt");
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
