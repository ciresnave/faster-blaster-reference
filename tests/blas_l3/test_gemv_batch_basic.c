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
extern void cgemv_batch_strided(char trans, int m, int n, float _Complex alpha, const float _Complex *a, int lda,
                                long long stridea, const float _Complex *x, int incx, long long stridex,
                                float _Complex beta, float _Complex *y, int incy, long long stridey, int batch_count);
extern void zgemv_batch_strided(char trans, int m, int n, double _Complex alpha, const double _Complex *a, int lda,
                                long long stridea, const double _Complex *x, int incx, long long stridex,
                                double _Complex beta, double _Complex *y, int incy, long long stridey, int batch_count);

/* cblas_ variants */
extern void cblas_sgemv_batch(char trans, int m, int n, float alpha,
                              const float **a, int lda, const float **x, int incx,
                              float beta, float **y, int incy, int batch_count);
extern void cblas_dgemv_batch(char trans, int m, int n, double alpha,
                              const double **a, int lda, const double **x, int incx,
                              double beta, double **y, int incy, int batch_count);
extern void cblas_cgemv_batch(char trans, int m, int n, float _Complex alpha, const float _Complex **a, int lda,
                              const float _Complex **x, int incx, float _Complex beta, float _Complex **y, int incy,
                              int batch_count);
extern void cblas_zgemv_batch(char trans, int m, int n, double _Complex alpha, const double _Complex **a, int lda,
                              const double _Complex **x, int incx, double _Complex beta, double _Complex **y, int incy,
                              int batch_count);
extern void cblas_sgemv_batch_strided(char trans, int m, int n, float alpha,
                                      const float *a, int lda, long long stridea,
                                      const float *x, int incx, long long stridex,
                                      float beta, float *y, int incy, long long stridey, int batch_count);
extern void cblas_dgemv_batch_strided(char trans, int m, int n, double alpha,
                                      const double *a, int lda, long long stridea,
                                      const double *x, int incx, long long stridex,
                                      double beta, double *y, int incy, long long stridey, int batch_count);
extern void cblas_cgemv_batch_strided(char trans, int m, int n, float _Complex alpha, const float _Complex *a, int lda,
                                      long long stridea, const float _Complex *x, int incx, long long stridex,
                                      float _Complex beta, float _Complex *y, int incy, long long stridey,
                                      int batch_count);
extern void cblas_zgemv_batch_strided(char trans, int m, int n, double _Complex alpha, const double _Complex *a,
                                      int lda, long long stridea, const double _Complex *x, int incx, long long stridex,
                                      double _Complex beta, double _Complex *y, int incy, long long stridey,
                                      int batch_count);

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
        const float y_expected[2] = {4.0f, 6.0f};
        const float *ap[3] = {a0, a1, a2};
        const float *xp[3] = {x0, x1, x2};
        float *yp[3] = {y0, y1, y2};

        sgemv_batch('N', 2, 2, 1.0f, ap, 2, xp, 1, 0.0f, yp, 1, 3);
        ASSERT_TRUE(compare_float_array_ieee(y0, y_expected, 2, 1e-5f), "batch[0] y");
        ASSERT_TRUE(compare_float_array_ieee(y1, y_expected, 2, 1e-5f), "batch[1] y");
        ASSERT_TRUE(compare_float_array_ieee(y2, y_expected, 2, 1e-5f), "batch[2] y");
    }

    TEST_CASE("batch_count=0 leaves outputs unchanged");
    {
        const float a0[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        const float x0[2] = {1.0f, 1.0f};
        float y0[2] = {5.0f, -6.0f};
        const float expected[2] = {5.0f, -6.0f};
        const float *ap[1] = {a0};
        const float *xp[1] = {x0};
        float *yp[1] = {y0};

        sgemv_batch('N', 2, 2, 1.0f, ap, 2, xp, 1, -1.0f, yp, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(y0, expected, 2, 0.0f), "batch_count zero y");
    }

    TEST_CASE("alpha zero scales outputs without input batches");
    {
        float y0[2] = {5.0f, -6.0f};
        float y1[2] = {1.5f, 2.0f};
        const float expected0[2] = {-10.0f, 12.0f};
        const float expected1[2] = {-3.0f, -4.0f};
        float *yp[2] = {y0, y1};

        sgemv_batch('N', 2, 2, 0.0f, NULL, 2, NULL, 1, -2.0f, yp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(y0, expected0, 2, 1e-6f), "alpha zero batch0 y");
        ASSERT_TRUE(compare_float_array_ieee(y1, expected1, 2, 1e-6f), "alpha zero batch1 y");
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
        const double y_expected[2] = {4.0, 6.0};
        const double *ap[2] = {a0, a1};
        const double *xp[2] = {x0, x1};
        double *yp[2] = {y0, y1};

        dgemv_batch('N', 2, 2, 1.0, ap, 2, xp, 1, 0.0, yp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(y0, y_expected, 2, 1e-12), "batch[0] y");
        ASSERT_TRUE(compare_double_array_ieee(y1, y_expected, 2, 1e-12), "batch[1] y");
    }
    TEST_CASE("batch of 1, trans=T");
    {
        /* A^T * x: trans='T', A=[[1,3],[2,4]], x=[1,1] -> A^T*x=[1+2,3+4]=[3,7] */
        const double a[4] = {1.0, 2.0, 3.0, 4.0};
        const double x[2] = {1.0, 1.0};
        double y[2] = {0.0, 0.0};
        const double expected[2] = {3.0, 7.0};
        const double *ap[1] = {a};
        const double *xp[1] = {x};
        double *yp[1] = {y};

        dgemv_batch('T', 2, 2, 1.0, ap, 2, xp, 1, 0.0, yp, 1, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 2, 1e-12), "trans=T y");
    }

    TEST_CASE("alpha zero scales outputs without input batches");
    {
        double y0[2] = {5.0, -6.0};
        double y1[2] = {1.5, 2.0};
        const double expected0[2] = {-10.0, 12.0};
        const double expected1[2] = {-3.0, -4.0};
        double *yp[2] = {y0, y1};

        dgemv_batch('N', 2, 2, 0.0, NULL, 2, NULL, 1, -2.0, yp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(y0, expected0, 2, 1e-12), "alpha zero batch0 y");
        ASSERT_TRUE(compare_double_array_ieee(y1, expected1, 2, 1e-12), "alpha zero batch1 y");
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
        const float a_expected[12] = {1.0f, 2.0f, 3.0f, 4.0f, 1.0f, 2.0f, 3.0f, 4.0f, 1.0f, 2.0f, 3.0f, 4.0f};
        const float x[6] = {1.0f, 1.0f,  1.0f, 1.0f,  1.0f, 1.0f};
        const float x_expected[6] = {1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f};
        float y[6] = {0};
        const float expected[6] = {4.0f, 6.0f, 4.0f, 6.0f, 4.0f, 6.0f};

        sgemv_batch_strided('N', 2, 2, 1.0f, a, 2, 4LL, x, 1, 2LL, 0.0f, y, 1, 2LL, 3);
        ASSERT_TRUE(compare_float_array_ieee(a, a_expected, 12, 0.0f), "unit stride A unchanged");
        ASSERT_TRUE(compare_float_array_ieee(x, x_expected, 6, 0.0f), "unit stride x unchanged");
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 6, 1e-5f), "unit stride y");
    }

    TEST_CASE("alpha zero scales outputs without input buffers");
    {
        float y[4] = {5.0f, -6.0f, 1.5f, 2.0f};
        const float expected[4] = {-10.0f, 12.0f, -3.0f, -4.0f};

        sgemv_batch_strided('N', 2, 2, 0.0f, NULL, 2, 0LL, NULL, 1, 0LL, -2.0f, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 4, 1e-6f), "alpha zero strided");
    }
}

static void test_dgemv_batch_strided(void) {
    TEST_SUITE("dgemv_batch_strided");
    TEST_CASE("2 items");
    {
        const double a[8] = {1.0, 2.0, 3.0, 4.0,  1.0, 2.0, 3.0, 4.0};
        const double a_expected[8] = {1.0, 2.0, 3.0, 4.0, 1.0, 2.0, 3.0, 4.0};
        const double x[4] = {1.0, 1.0,  1.0, 1.0};
        const double x_expected[4] = {1.0, 1.0, 1.0, 1.0};
        double y[4] = {0};
        const double expected[4] = {4.0, 6.0, 4.0, 6.0};

        dgemv_batch_strided('N', 2, 2, 1.0, a, 2, 4LL, x, 1, 2LL, 0.0, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_double_array_ieee(a, a_expected, 8, 0.0), "strided A unchanged");
        ASSERT_TRUE(compare_double_array_ieee(x, x_expected, 4, 0.0), "strided x unchanged");
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 4, 1e-12), "strided y");
    }

    TEST_CASE("non-unit stride preserves guards");
    {
        const double a[12] = {1.0, 2.0, 3.0, 4.0, 99.0, 98.0, 2.0, 1.0, -1.0, 3.0, 97.0, 96.0};
        const double a_expected[12] = {1.0, 2.0, 3.0, 4.0, 99.0, 98.0, 2.0, 1.0, -1.0, 3.0, 97.0, 96.0};
        const double x[6] = {1.0, -1.0, 77.0, -2.0, 0.5, 78.0};
        const double x_expected[6] = {1.0, -1.0, 77.0, -2.0, 0.5, 78.0};
        double y[6] = {0.5, -0.5, 55.0, 1.0, -1.0, 56.0};
        const double expected[6] = {-2.75, -2.25, 55.0, -6.125, -0.125, 56.0};

        dgemv_batch_strided('N', 2, 2, 1.25, a, 2, 6LL, x, 1, 3LL, -0.5, y, 1, 3LL, 2);
        ASSERT_TRUE(compare_double_array_ieee(a, a_expected, 12, 0.0), "non-unit stride A unchanged");
        ASSERT_TRUE(compare_double_array_ieee(x, x_expected, 6, 0.0), "non-unit stride x unchanged");
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 6, 1e-12), "non-unit stride y");
    }

    TEST_CASE("alpha zero scales outputs without input buffers");
    {
        double y[4] = {5.0, -6.0, 1.5, 2.0};
        const double expected[4] = {-10.0, 12.0, -3.0, -4.0};

        dgemv_batch_strided('N', 2, 2, 0.0, NULL, 2, 0LL, NULL, 1, 0LL, -2.0, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 4, 1e-12), "alpha zero strided");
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
        const float _Complex y_expected[2] = {fc(4.0f, 0.0f), fc(6.0f, 0.0f)};
        const float _Complex *ap[2] = {a0, a1};
        const float _Complex *xp[2] = {x0, x1};
        float _Complex *yp[2] = {y0, y1};

        cgemv_batch('N', 2, 2, fc(1,0), ap, 2, xp, 1, fc(0,0), yp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(y0, y_expected, 2, 1e-5f), "batch[0] y");
        ASSERT_TRUE(compare_complex_float_array_ieee(y1, y_expected, 2, 1e-5f), "batch[1] y");
    }

    TEST_CASE("batch of 1, trans=C uses conjugation");
    {
        const float _Complex a[4] = {fc(1.0f, 1.0f), fc(3.0f, -1.0f), fc(2.0f, 0.0f), fc(4.0f, 2.0f)};
        const float _Complex x[2] = {fc(1.0f, -1.0f), fc(2.0f, 1.0f)};
        float _Complex y[2] = {fc(0.0f, 0.0f), fc(0.0f, 0.0f)};
        const float _Complex expected[2] = {fc(5.0f, 3.0f), fc(12.0f, -2.0f)};
        const float _Complex *ap[1] = {a};
        const float _Complex *xp[1] = {x};
        float _Complex *yp[1] = {y};

        cgemv_batch('C', 2, 2, fc(1.0f, 0.0f), ap, 2, xp, 1, fc(0.0f, 0.0f), yp, 1, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, expected, 2, 1e-5f), "conj-trans y");
    }

    TEST_CASE("alpha zero scales outputs without input batches");
    {
        float _Complex y0[2] = {fc(5.0f, -1.0f), fc(-6.0f, 2.0f)};
        float _Complex y1[2] = {fc(1.5f, 0.5f), fc(2.0f, -0.25f)};
        const float _Complex expected0[2] = {fc(-10.0f, 2.0f), fc(12.0f, -4.0f)};
        const float _Complex expected1[2] = {fc(-3.0f, -1.0f), fc(-4.0f, 0.5f)};
        float _Complex *yp[2] = {y0, y1};

        cgemv_batch('N', 2, 2, fc(0.0f, 0.0f), NULL, 2, NULL, 1, fc(-2.0f, 0.0f), yp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(y0, expected0, 2, 1e-5f), "alpha zero batch0 y");
        ASSERT_TRUE(compare_complex_float_array_ieee(y1, expected1, 2, 1e-5f), "alpha zero batch1 y");
    }
}

static void test_cgemv_batch_strided(void) {
    TEST_SUITE("cgemv_batch_strided complex single");
    TEST_CASE("non-unit stride with complex values preserves guards");
    {
        const float _Complex a[12] = {fc(1.0f, 1.0f),  fc(3.0f, 0.0f),  fc(2.0f, -1.0f), fc(4.0f, 2.0f),
                                      fc(90.0f, 0.0f), fc(91.0f, 0.0f), fc(2.0f, 0.0f),  fc(-1.0f, 1.0f),
                                      fc(0.5f, 2.0f),  fc(3.0f, -1.0f), fc(92.0f, 0.0f), fc(93.0f, 0.0f)};
        const float _Complex a_expected[12] = {fc(1.0f, 1.0f),  fc(3.0f, 0.0f),  fc(2.0f, -1.0f), fc(4.0f, 2.0f),
                                               fc(90.0f, 0.0f), fc(91.0f, 0.0f), fc(2.0f, 0.0f),  fc(-1.0f, 1.0f),
                                               fc(0.5f, 2.0f),  fc(3.0f, -1.0f), fc(92.0f, 0.0f), fc(93.0f, 0.0f)};
        const float _Complex x[6] = {fc(1.0f, -1.0f), fc(2.0f, 0.0f),  fc(80.0f, 0.0f),
                                     fc(1.0f, 2.0f),  fc(-0.5f, 0.0f), fc(81.0f, 0.0f)};
        const float _Complex x_expected[6] = {fc(1.0f, -1.0f), fc(2.0f, 0.0f),  fc(80.0f, 0.0f),
                                              fc(1.0f, 2.0f),  fc(-0.5f, 0.0f), fc(81.0f, 0.0f)};
        float _Complex y[6] = {fc(0.5f, 0.25f), fc(-1.0f, 0.5f), fc(70.0f, 0.0f),
                               fc(1.0f, -1.0f), fc(-2.0f, 0.5f), fc(71.0f, 0.0f)};
        const float _Complex expected[6] = {fc(6.0f, -2.0f), fc(11.0f, 1.0f),  fc(70.0f, 0.0f),
                                            fc(1.75f, 3.0f), fc(-4.5f, -0.5f), fc(71.0f, 0.0f)};

        cgemv_batch_strided('N', 2, 2, fc(1.0f, 0.0f), a, 2, 6LL, x, 1, 3LL, fc(0.0f, 0.0f), y, 1, 3LL, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(a, a_expected, 12, 0.0f), "non-unit stride A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(x, x_expected, 6, 0.0f), "non-unit stride x unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(y, expected, 6, 1e-5f), "non-unit stride y");
    }

    TEST_CASE("alpha zero scales outputs without input buffers");
    {
        float _Complex y[4] = {fc(5.0f, -1.0f), fc(-6.0f, 2.0f), fc(1.5f, 0.5f), fc(2.0f, -0.25f)};
        const float _Complex expected[4] = {fc(-10.0f, 2.0f), fc(12.0f, -4.0f), fc(-3.0f, -1.0f), fc(-4.0f, 0.5f)};

        cgemv_batch_strided('N', 2, 2, fc(0.0f, 0.0f), NULL, 2, 0LL, NULL, 1, 0LL, fc(-2.0f, 0.0f), y, 1, 2LL, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, expected, 4, 1e-5f), "alpha zero strided");
    }

    TEST_CASE("batch of 1, trans=C uses conjugation");
    {
        const float _Complex a[4] = {fc(1.0f, 1.0f), fc(3.0f, -1.0f), fc(2.0f, 0.0f), fc(4.0f, 2.0f)};
        const float _Complex x[2] = {fc(1.0f, -1.0f), fc(2.0f, 1.0f)};
        float _Complex y[2] = {fc(0.0f, 0.0f), fc(0.0f, 0.0f)};
        const float _Complex expected[2] = {fc(5.0f, 3.0f), fc(12.0f, -2.0f)};

        cgemv_batch_strided('C', 2, 2, fc(1.0f, 0.0f), a, 2, 4LL, x, 1, 2LL, fc(0.0f, 0.0f), y, 1, 2LL, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, expected, 2, 1e-5f), "conj-trans strided y");
    }
}

static void test_zgemv_batch(void) {
    TEST_SUITE("zgemv_batch complex double");
    TEST_CASE("batch of 1, real inputs");
    {
        const double _Complex a[4] = {zc(1,0), zc(2,0), zc(3,0), zc(4,0)};
        const double _Complex x[2] = {zc(1,0), zc(1,0)};
        double _Complex y[2] = {zc(0,0), zc(0,0)};
        const double _Complex expected[2] = {zc(4.0, 0.0), zc(6.0, 0.0)};
        const double _Complex *ap[1] = {a};
        const double _Complex *xp[1] = {x};
        double _Complex *yp[1] = {y};

        zgemv_batch('N', 2, 2, zc(1,0), ap, 2, xp, 1, zc(0,0), yp, 1, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 2, 1e-12), "batch[0] y");
    }

    TEST_CASE("alpha zero scales outputs without input batches");
    {
        double _Complex y0[2] = {zc(5.0, -1.0), zc(-6.0, 2.0)};
        double _Complex y1[2] = {zc(1.5, 0.5), zc(2.0, -0.25)};
        const double _Complex expected0[2] = {zc(-10.0, 2.0), zc(12.0, -4.0)};
        const double _Complex expected1[2] = {zc(-3.0, -1.0), zc(-4.0, 0.5)};
        double _Complex *yp[2] = {y0, y1};

        zgemv_batch('N', 2, 2, zc(0.0, 0.0), NULL, 2, NULL, 1, zc(-2.0, 0.0), yp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(y0, expected0, 2, 1e-12), "alpha zero batch0 y");
        ASSERT_TRUE(compare_complex_double_array_ieee(y1, expected1, 2, 1e-12), "alpha zero batch1 y");
    }

    TEST_CASE("batch of 1, trans=C uses conjugation");
    {
        const double _Complex a[4] = {zc(1.0, 1.0), zc(3.0, -1.0), zc(2.0, 0.0), zc(4.0, 2.0)};
        const double _Complex x[2] = {zc(1.0, -1.0), zc(2.0, 1.0)};
        double _Complex y[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};
        const double _Complex expected[2] = {zc(5.0, 3.0), zc(12.0, -2.0)};
        const double _Complex *ap[1] = {a};
        const double _Complex *xp[1] = {x};
        double _Complex *yp[1] = {y};

        zgemv_batch('C', 2, 2, zc(1.0, 0.0), ap, 2, xp, 1, zc(0.0, 0.0), yp, 1, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 2, 1e-12), "conj-trans y");
    }
}

static void test_zgemv_batch_strided(void) {
    TEST_SUITE("zgemv_batch_strided complex double");
    TEST_CASE("non-unit stride with complex values preserves guards");
    {
        const double _Complex a[12] = {zc(1.0, 1.0),  zc(3.0, 0.0),  zc(2.0, -1.0), zc(4.0, 2.0),
                                       zc(90.0, 0.0), zc(91.0, 0.0), zc(2.0, 0.0),  zc(-1.0, 1.0),
                                       zc(0.5, 2.0),  zc(3.0, -1.0), zc(92.0, 0.0), zc(93.0, 0.0)};
        const double _Complex a_expected[12] = {zc(1.0, 1.0),  zc(3.0, 0.0),  zc(2.0, -1.0), zc(4.0, 2.0),
                                                zc(90.0, 0.0), zc(91.0, 0.0), zc(2.0, 0.0),  zc(-1.0, 1.0),
                                                zc(0.5, 2.0),  zc(3.0, -1.0), zc(92.0, 0.0), zc(93.0, 0.0)};
        const double _Complex x[6] = {zc(1.0, -1.0), zc(2.0, 0.0),  zc(80.0, 0.0),
                                      zc(1.0, 2.0),  zc(-0.5, 0.0), zc(81.0, 0.0)};
        const double _Complex x_expected[6] = {zc(1.0, -1.0), zc(2.0, 0.0),  zc(80.0, 0.0),
                                               zc(1.0, 2.0),  zc(-0.5, 0.0), zc(81.0, 0.0)};
        double _Complex y[6] = {zc(0.5, 0.25), zc(-1.0, 0.5), zc(70.0, 0.0),
                                zc(1.0, -1.0), zc(-2.0, 0.5), zc(71.0, 0.0)};
        const double _Complex expected[6] = {zc(6.0, -2.0), zc(11.0, 1.0),  zc(70.0, 0.0),
                                             zc(1.75, 3.0), zc(-4.5, -0.5), zc(71.0, 0.0)};

        zgemv_batch_strided('N', 2, 2, zc(1.0, 0.0), a, 2, 6LL, x, 1, 3LL, zc(0.0, 0.0), y, 1, 3LL, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a, a_expected, 12, 0.0), "non-unit stride A unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(x, x_expected, 6, 0.0), "non-unit stride x unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 6, 1e-12), "non-unit stride y");
    }

    TEST_CASE("alpha zero scales outputs without input buffers");
    {
        double _Complex y[4] = {zc(5.0, -1.0), zc(-6.0, 2.0), zc(1.5, 0.5), zc(2.0, -0.25)};
        const double _Complex expected[4] = {zc(-10.0, 2.0), zc(12.0, -4.0), zc(-3.0, -1.0), zc(-4.0, 0.5)};

        zgemv_batch_strided('N', 2, 2, zc(0.0, 0.0), NULL, 2, 0LL, NULL, 1, 0LL, zc(-2.0, 0.0), y, 1, 2LL, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 4, 1e-12), "alpha zero strided");
    }

    TEST_CASE("batch of 1, trans=C uses conjugation");
    {
        const double _Complex a[4] = {zc(1.0, 1.0), zc(3.0, -1.0), zc(2.0, 0.0), zc(4.0, 2.0)};
        const double _Complex x[2] = {zc(1.0, -1.0), zc(2.0, 1.0)};
        double _Complex y[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};
        const double _Complex expected[2] = {zc(5.0, 3.0), zc(12.0, -2.0)};

        zgemv_batch_strided('C', 2, 2, zc(1.0, 0.0), a, 2, 4LL, x, 1, 2LL, zc(0.0, 0.0), y, 1, 2LL, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 2, 1e-12), "conj-trans strided y");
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
        ASSERT_TRUE(compare_float_array_ieee(y1, y2, 2, 1e-6f), "cblas_sgemv_batch matches");
    }
    TEST_CASE("cblas_sgemv_batch_strided matches sgemv_batch_strided");
    {
        const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        const float x[2] = {1.0f, 1.0f};
        float y1[2] = {0.0f, 0.0f}, y2[2] = {0.0f, 0.0f};
        sgemv_batch_strided('N', 2, 2, 1.0f, a, 2, 4LL, x, 1, 2LL, 0.0f, y1, 1, 2LL, 1);
        cblas_sgemv_batch_strided('N', 2, 2, 1.0f, a, 2, 4LL, x, 1, 2LL, 0.0f, y2, 1, 2LL, 1);
        ASSERT_TRUE(compare_float_array_ieee(y1, y2, 2, 1e-6f), "cblas_sgemv_batch_strided matches");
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
        ASSERT_TRUE(compare_double_array_ieee(y1, y2, 2, 1e-12), "cblas_dgemv_batch matches");
    }
    TEST_CASE("cblas_dgemv_batch_strided matches dgemv_batch_strided");
    {
        const double a[4] = {1.0, 2.0, 3.0, 4.0};
        const double x[2] = {1.0, 1.0};
        double y1[2] = {0.0, 0.0};
        double y2[2] = {0.0, 0.0};

        dgemv_batch_strided('N', 2, 2, 1.0, a, 2, 4LL, x, 1, 2LL, 0.0, y1, 1, 2LL, 1);
        cblas_dgemv_batch_strided('N', 2, 2, 1.0, a, 2, 4LL, x, 1, 2LL, 0.0, y2, 1, 2LL, 1);
        ASSERT_TRUE(compare_double_array_ieee(y1, y2, 2, 1e-12), "cblas_dgemv_batch_strided matches");
    }

    TEST_CASE("cblas_cgemv_batch matches cgemv_batch");
    {
        const float _Complex a[4] = {fc(1.0f, 1.0f), fc(3.0f, -1.0f), fc(2.0f, 0.0f), fc(4.0f, 2.0f)};
        const float _Complex x[2] = {fc(1.0f, -1.0f), fc(2.0f, 0.0f)};
        float _Complex y1[2] = {fc(0.0f, 0.0f), fc(0.0f, 0.0f)};
        float _Complex y2[2] = {fc(0.0f, 0.0f), fc(0.0f, 0.0f)};
        const float _Complex *ap[1] = {a};
        const float _Complex *xp[1] = {x};
        float _Complex *yp1[1] = {y1};
        float _Complex *yp2[1] = {y2};

        cgemv_batch('N', 2, 2, fc(1.0f, 0.0f), ap, 2, xp, 1, fc(0.0f, 0.0f), yp1, 1, 1);
        cblas_cgemv_batch('N', 2, 2, fc(1.0f, 0.0f), ap, 2, xp, 1, fc(0.0f, 0.0f), yp2, 1, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(y1, y2, 2, 1e-5f), "cblas_cgemv_batch matches");
    }
    TEST_CASE("cblas_cgemv_batch_strided matches cgemv_batch_strided");
    {
        const float _Complex a[4] = {fc(1.0f, 1.0f), fc(3.0f, 0.0f), fc(2.0f, -1.0f), fc(4.0f, 2.0f)};
        const float _Complex x[2] = {fc(1.0f, -1.0f), fc(2.0f, 0.0f)};
        float _Complex y1[2] = {fc(0.0f, 0.0f), fc(0.0f, 0.0f)};
        float _Complex y2[2] = {fc(0.0f, 0.0f), fc(0.0f, 0.0f)};

        cgemv_batch_strided('N', 2, 2, fc(1.0f, 0.0f), a, 2, 4LL, x, 1, 2LL, fc(0.0f, 0.0f), y1, 1, 2LL, 1);
        cblas_cgemv_batch_strided('N', 2, 2, fc(1.0f, 0.0f), a, 2, 4LL, x, 1, 2LL, fc(0.0f, 0.0f), y2, 1, 2LL, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(y1, y2, 2, 1e-5f), "cblas_cgemv_batch_strided matches");
    }

    TEST_CASE("cblas_zgemv_batch matches zgemv_batch");
    {
        const double _Complex a[4] = {zc(1.0, 1.0), zc(3.0, -1.0), zc(2.0, 0.0), zc(4.0, 2.0)};
        const double _Complex x[2] = {zc(1.0, -1.0), zc(2.0, 0.0)};
        double _Complex y1[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};
        double _Complex y2[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};
        const double _Complex *ap[1] = {a};
        const double _Complex *xp[1] = {x};
        double _Complex *yp1[1] = {y1};
        double _Complex *yp2[1] = {y2};

        zgemv_batch('N', 2, 2, zc(1.0, 0.0), ap, 2, xp, 1, zc(0.0, 0.0), yp1, 1, 1);
        cblas_zgemv_batch('N', 2, 2, zc(1.0, 0.0), ap, 2, xp, 1, zc(0.0, 0.0), yp2, 1, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(y1, y2, 2, 1e-12), "cblas_zgemv_batch matches");
    }

    TEST_CASE("cblas_zgemv_batch_strided matches zgemv_batch_strided");
    {
        const double _Complex a[4] = {zc(1.0, 1.0), zc(3.0, 0.0), zc(2.0, -1.0), zc(4.0, 2.0)};
        const double _Complex x[2] = {zc(1.0, -1.0), zc(2.0, 0.0)};
        double _Complex y1[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};
        double _Complex y2[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};

        zgemv_batch_strided('N', 2, 2, zc(1.0, 0.0), a, 2, 4LL, x, 1, 2LL, zc(0.0, 0.0), y1, 1, 2LL, 1);
        cblas_zgemv_batch_strided('N', 2, 2, zc(1.0, 0.0), a, 2, 4LL, x, 1, 2LL, zc(0.0, 0.0), y2, 1, 2LL, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(y1, y2, 2, 1e-12), "cblas_zgemv_batch_strided matches");
    }
}

int main(void) {
    srand(42);
    test_sgemv_batch();
    test_dgemv_batch();
    test_sgemv_batch_strided();
    test_dgemv_batch_strided();
    test_cgemv_batch();
    test_cgemv_batch_strided();
    test_zgemv_batch();
    test_zgemv_batch_strided();
    test_cblas_gemv_batch();
    print_test_summary("gemv_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
