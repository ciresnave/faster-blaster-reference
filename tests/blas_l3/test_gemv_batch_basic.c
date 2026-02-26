/**
 * test_gemv_batch_basic.c - Tests for batched GEMV operations
 * Covers sgemv_batch, dgemv_batch, and their strided and cblas_ variants.
 *
 * Setup: 3 identical 2x2 matrices, each with y = A*x
 *   A = [[1,3],[2,4]] (col-major: {1,2,3,4})
 *   x = [1, 1]
 *   y_expected = [1*1+3*1, 2*1+4*1] = [4, 6]  (trans='N')
 */

#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>

/* Helper function for complex values */
static float _Complex fc(float r, float i) {
    float _Complex v = 0.0f; __real__(v) = r; __imag__(v) = i; return v;
}
static double _Complex zc(double r, double i) {
    double _Complex v = 0.0; __real__(v) = r; __imag__(v) = i; return v;
}

/* Batch functions */
extern void sgemv_batch(char trans, int m, int n, float alpha,
                        const float **a, int lda, const float **x, int incx,
                        float beta, float **y, int incy, int batch_count);
extern void dgemv_batch(char trans, int m, int n, double alpha,
                        const double **a, int lda, const double **x, int incx,
                        double beta, double **y, int incy, int batch_count);
extern void cgemv_batch(char trans, int m, int n, float _Complex alpha,
                        const float _Complex **a, int lda, const float _Complex **x, int incx,
                        float _Complex beta, float _Complex **y, int incy, int batch_count);
extern void zgemv_batch(char trans, int m, int n, double _Complex alpha,
                        const double _Complex **a, int lda, const double _Complex **x, int incx,
                        double _Complex beta, double _Complex **y, int incy, int batch_count);

/* Strided functions */
extern void sgemv_batch_strided(char trans, int m, int n, float alpha,
                                const float *a, int lda, long long stridea,
                                const float *x, int incx, long long stridex,
                                float beta, float *y, int incy, long long stridey, int batch_count);
extern void dgemv_batch_strided(char trans, int m, int n, double alpha,
                                const double *a, int lda, long long stridea,
                                const double *x, int incx, long long stridex,
                                double beta, double *y, int incy, long long stridey, int batch_count);

/* cblas_ variants */
extern void cblas_sgemv_batch(char trans, int m, int n, float alpha,
                              const float **a, int lda, const float **x, int incx,
                              float beta, float **y, int incy, int batch_count);
extern void cblas_dgemv_batch(char trans, int m, int n, double alpha,
                              const double **a, int lda, const double **x, int incx,
                              double beta, double **y, int incy, int batch_count);
extern void cblas_sgemv_batch_strided(char trans, int m, int n, float alpha,
                                      const float *a, int lda, long long stridea,
                                      const float *x, int incx, long long stridex,
                                      float beta, float *y, int incy, long long stridey, int batch_count);
extern void cblas_dgemv_batch_strided(char trans, int m, int n, double alpha,
                                      const double *a, int lda, long long stridea,
                                      const double *x, int incx, long long stridex,
                                      double beta, double *y, int incy, long long stridey, int batch_count);

/* ------------------------------------------------------------------ */

static void test_sgemv_batch(void) {
    TEST_SUITE("sgemv_batch single precision");
    TEST_CASE("batch of 3, trans=N");
    {
        /* 3 identical 2x2 matrices: A = [[1,3],[2,4]] col-major */
        const float a0[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        const float a1[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        const float a2[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        const float x0[2] = {1.0f, 1.0f};
        const float x1[2] = {1.0f, 1.0f};
        const float x2[2] = {1.0f, 1.0f};
        float y0[2] = {0.0f, 0.0f}, y1[2] = {0.0f, 0.0f}, y2[2] = {0.0f, 0.0f};
        const float *ap[3] = {a0, a1, a2};
        const float *xp[3] = {x0, x1, x2};
        float *yp[3] = {y0, y1, y2};
        sgemv_batch('N', 2, 2, 1.0f, ap, 2, xp, 1, 0.0f, yp, 1, 3);
        /* A*x = [1+3, 2+4] = [4, 6] for each batch item */
        ASSERT_EQ_FLT(y0[0], 4.0f, 1e-5f, "batch[0] y[0]");
        ASSERT_EQ_FLT(y0[1], 6.0f, 1e-5f, "batch[0] y[1]");
        ASSERT_EQ_FLT(y1[0], 4.0f, 1e-5f, "batch[1] y[0]");
        ASSERT_EQ_FLT(y2[0], 4.0f, 1e-5f, "batch[2] y[0]");
    }
}

static void test_dgemv_batch(void) {
    TEST_SUITE("dgemv_batch double precision");
    TEST_CASE("batch of 2, trans=N");
    {
        const double a0[4] = {1.0, 2.0, 3.0, 4.0};
        const double a1[4] = {1.0, 2.0, 3.0, 4.0};
        const double x0[2] = {1.0, 1.0};
        const double x1[2] = {1.0, 1.0};
        double y0[2] = {0.0, 0.0}, y1[2] = {0.0, 0.0};
        const double *ap[2] = {a0, a1};
        const double *xp[2] = {x0, x1};
        double *yp[2] = {y0, y1};
        dgemv_batch('N', 2, 2, 1.0, ap, 2, xp, 1, 0.0, yp, 1, 2);
        ASSERT_EQ_DBL(y0[0], 4.0, 1e-12, "batch[0] y[0]");
        ASSERT_EQ_DBL(y0[1], 6.0, 1e-12, "batch[0] y[1]");
        ASSERT_EQ_DBL(y1[0], 4.0, 1e-12, "batch[1] y[0]");
        ASSERT_EQ_DBL(y1[1], 6.0, 1e-12, "batch[1] y[1]");
    }
    TEST_CASE("batch of 1, trans=T");
    {
        /* A^T * x: trans='T', A=[[1,3],[2,4]], x=[1,1] -> A^T*x=[1+2,3+4]=[3,7] */
        const double a[4] = {1.0, 2.0, 3.0, 4.0};
        const double x[2] = {1.0, 1.0};
        double y[2] = {0.0, 0.0};
        const double *ap[1] = {a};
        const double *xp[1] = {x};
        double *yp[1] = {y};
        dgemv_batch('T', 2, 2, 1.0, ap, 2, xp, 1, 0.0, yp, 1, 1);
        ASSERT_EQ_DBL(y[0], 3.0, 1e-12, "trans=T y[0]");
        ASSERT_EQ_DBL(y[1], 7.0, 1e-12, "trans=T y[1]");
    }
}

static void test_sgemv_batch_strided(void) {
    TEST_SUITE("sgemv_batch_strided");
    TEST_CASE("3 items, unit strides");
    {
        /* Pack 3 matrices + 3 x-vectors + 3 y-vectors contiguously */
        const float a[12] = {
            1.0f, 2.0f, 3.0f, 4.0f,   /* mat 0 */
            1.0f, 2.0f, 3.0f, 4.0f,   /* mat 1 */
            1.0f, 2.0f, 3.0f, 4.0f    /* mat 2 */
        };
        const float x[6] = {1.0f, 1.0f,  1.0f, 1.0f,  1.0f, 1.0f};
        float y[6] = {0};
        sgemv_batch_strided('N', 2, 2, 1.0f, a, 2, 4LL, x, 1, 2LL, 0.0f, y, 1, 2LL, 3);
        ASSERT_EQ_FLT(y[0], 4.0f, 1e-5f, "item0 y[0]");
        ASSERT_EQ_FLT(y[1], 6.0f, 1e-5f, "item0 y[1]");
        ASSERT_EQ_FLT(y[2], 4.0f, 1e-5f, "item1 y[0]");
        ASSERT_EQ_FLT(y[4], 4.0f, 1e-5f, "item2 y[0]");
    }
}

static void test_dgemv_batch_strided(void) {
    TEST_SUITE("dgemv_batch_strided");
    TEST_CASE("2 items");
    {
        const double a[8] = {1.0, 2.0, 3.0, 4.0,  1.0, 2.0, 3.0, 4.0};
        const double x[4] = {1.0, 1.0,  1.0, 1.0};
        double y[4] = {0};
        dgemv_batch_strided('N', 2, 2, 1.0, a, 2, 4LL, x, 1, 2LL, 0.0, y, 1, 2LL, 2);
        ASSERT_EQ_DBL(y[0], 4.0, 1e-12, "item0 y[0]");
        ASSERT_EQ_DBL(y[1], 6.0, 1e-12, "item0 y[1]");
        ASSERT_EQ_DBL(y[2], 4.0, 1e-12, "item1 y[0]");
        ASSERT_EQ_DBL(y[3], 6.0, 1e-12, "item1 y[1]");
    }
}

static void test_cgemv_batch(void) {
    TEST_SUITE("cgemv_batch complex single");
    TEST_CASE("batch of 2, real inputs");
    {
        const float _Complex a0[4] = {fc(1,0), fc(2,0), fc(3,0), fc(4,0)};
        const float _Complex a1[4] = {fc(1,0), fc(2,0), fc(3,0), fc(4,0)};
        const float _Complex x0[2] = {fc(1,0), fc(1,0)};
        const float _Complex x1[2] = {fc(1,0), fc(1,0)};
        float _Complex y0[2] = {fc(0,0), fc(0,0)};
        float _Complex y1[2] = {fc(0,0), fc(0,0)};
        const float _Complex *ap[2] = {a0, a1};
        const float _Complex *xp[2] = {x0, x1};
        float _Complex *yp[2] = {y0, y1};
        cgemv_batch('N', 2, 2, fc(1,0), ap, 2, xp, 1, fc(0,0), yp, 1, 2);
        ASSERT_EQ_FLT(__real__(y0[0]), 4.0f, 1e-5f, "y0[0] real");
        ASSERT_EQ_FLT(__real__(y0[1]), 6.0f, 1e-5f, "y0[1] real");
        ASSERT_EQ_FLT(__real__(y1[0]), 4.0f, 1e-5f, "y1[0] real");
    }
}

static void test_zgemv_batch(void) {
    TEST_SUITE("zgemv_batch complex double");
    TEST_CASE("batch of 1, real inputs");
    {
        const double _Complex a[4] = {zc(1,0), zc(2,0), zc(3,0), zc(4,0)};
        const double _Complex x[2] = {zc(1,0), zc(1,0)};
        double _Complex y[2] = {zc(0,0), zc(0,0)};
        const double _Complex *ap[1] = {a};
        const double _Complex *xp[1] = {x};
        double _Complex *yp[1] = {y};
        zgemv_batch('N', 2, 2, zc(1,0), ap, 2, xp, 1, zc(0,0), yp, 1, 1);
        ASSERT_EQ_DBL(__real__(y[0]), 4.0, 1e-12, "y[0] real");
        ASSERT_EQ_DBL(__real__(y[1]), 6.0, 1e-12, "y[1] real");
    }
}

static void test_cblas_gemv_batch(void) {
    TEST_SUITE("cblas_gemv_batch wrappers");
    TEST_CASE("cblas_sgemv_batch matches sgemv_batch");
    {
        const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        const float x[2] = {1.0f, 1.0f};
        float y1[2] = {0.0f, 0.0f}, y2[2] = {0.0f, 0.0f};
        const float *ap[1] = {a};
        const float *xp[1] = {x};
        float *yp1[1] = {y1}, *yp2[1] = {y2};
        sgemv_batch('N', 2, 2, 1.0f, ap, 2, xp, 1, 0.0f, yp1, 1, 1);
        cblas_sgemv_batch('N', 2, 2, 1.0f, ap, 2, xp, 1, 0.0f, yp2, 1, 1);
        ASSERT_TRUE(compare_float_array(y1, y2, 2, 1e-6f), "cblas_sgemv_batch matches");
    }
    TEST_CASE("cblas_sgemv_batch_strided matches sgemv_batch_strided");
    {
        const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        const float x[2] = {1.0f, 1.0f};
        float y1[2] = {0.0f, 0.0f}, y2[2] = {0.0f, 0.0f};
        sgemv_batch_strided('N', 2, 2, 1.0f, a, 2, 4LL, x, 1, 2LL, 0.0f, y1, 1, 2LL, 1);
        cblas_sgemv_batch_strided('N', 2, 2, 1.0f, a, 2, 4LL, x, 1, 2LL, 0.0f, y2, 1, 2LL, 1);
        ASSERT_TRUE(compare_float_array(y1, y2, 2, 1e-6f), "cblas_sgemv_batch_strided matches");
    }
    TEST_CASE("cblas_dgemv_batch matches dgemv_batch");
    {
        const double a[4] = {1.0, 2.0, 3.0, 4.0};
        const double x[2] = {1.0, 1.0};
        double y1[2] = {0.0, 0.0}, y2[2] = {0.0, 0.0};
        const double *ap[1] = {a};
        const double *xp[1] = {x};
        double *yp1[1] = {y1}, *yp2[1] = {y2};
        dgemv_batch('N', 2, 2, 1.0, ap, 2, xp, 1, 0.0, yp1, 1, 1);
        cblas_dgemv_batch('N', 2, 2, 1.0, ap, 2, xp, 1, 0.0, yp2, 1, 1);
        ASSERT_TRUE(compare_double_array(y1, y2, 2, 1e-12), "cblas_dgemv_batch matches");
    }
}

int main(void) {
    srand(42);
    test_sgemv_batch();
    test_dgemv_batch();
    test_sgemv_batch_strided();
    test_dgemv_batch_strided();
    test_cgemv_batch();
    test_zgemv_batch();
    test_cblas_gemv_batch();
    print_test_summary("gemv_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
