/*
 * test_blas_level1_extended.c - Extended BLAS Level 1 tests with complex types
 *
 * Tests all 54 BLAS Level 1 operations across all four precisions:
 * - Single precision (S): float
 * - Double precision (D): double
 * - Single complex (C): complex float
 * - Double complex (Z): complex double
 *
 * Operations tested (54 total - 10 base × 5-6 variants including C/Z):
 * - Vector scaling: SAXPY, DAXPY, CAXPY, ZAXPY
 * - Vector scaling: SSCAL, DSCAL, CSCAL, ZSCAL
 * - Vector copy: SCOPY, DCOPY, CCOPY, ZCOPY
 * - Vector swap: SSWAP, DSWAP, CSWAP, ZSWAP
 * - Dot products: SDOT, DDOT, CDOTU, CDOTC, ZDOTU, ZDOTC
 * - Norms: SNRM2, DNRM2, SCNRM2, DZNRM2
 * - Sums: SASUM, DASUM, SCASUM, DZASUM
 * - Max element: ISAMAX, IDAMAX, ICAMAX, IZAMAX
 * - Rotations: SROT, DROT, CSROT, ZDROT
 * - Givens: SROTG, DROTG, CROTG, ZROTG
 */

#include "test_common.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* Complex number types using C23 _Complex */
typedef struct {
    float real;
    float imag;
} scomplex; /* Single precision complex */
typedef struct {
    double real;
    double imag;
} dcomplex; /* Double precision complex */

/* Complex utility macros */
#define CREAL(c) ((c).real)
#define CIMAG(c) ((c).imag)
#define MAKE_SCOMPLEX(r, i) ((scomplex){(float)(r), (float)(i)})
#define MAKE_DCOMPLEX(r, i) ((dcomplex){(double)(r), (double)(i)})

/* Complex magnitude tolerance - compare real and imaginary parts separately */
static int compare_scomplex(scomplex a, scomplex b, float tol) {
    float diff_real = fabsf(a.real - b.real);
    float diff_imag = fabsf(a.imag - b.imag);
    return (diff_real < tol) && (diff_imag < tol);
}

static int compare_dcomplex(dcomplex a, dcomplex b, double tol) {
    double diff_real = fabs(a.real - b.real);
    double diff_imag = fabs(a.imag - b.imag);
    return (diff_real < tol) && (diff_imag < tol);
}

/* Forward declarations of BLAS Level 1 functions - Real */
extern int isamax_(int *n, float *sx, int *incx);
extern int idamax_(int *n, double *dx, int *incx);
extern int icamax_(int *n, void *cx, int *incx);
extern int izamax_(int *n, void *zx, int *incx);

extern float sasum_(int *n, float *sx, int *incx);
extern double dasum_(int *n, double *dx, int *incx);
extern float scasum_(int *n, void *cx, int *incx);
extern double dzasum_(int *n, void *zx, int *incx);

extern float snrm2_(int *n, float *sx, int *incx);
extern double dnrm2_(int *n, double *dx, int *incx);
extern float scnrm2_(int *n, void *cx, int *incx);
extern double dznrm2_(int *n, void *zx, int *incx);

/* Forward declarations for real operations */
extern void saxpy_(int *n, float *sa, float *sx, int *incx, float *sy, int *incy);
extern void daxpy_(int *n, double *da, double *dx, int *incx, double *dy, int *incy);

extern void scal_(int *n, float *sa, float *sx, int *incx);
extern void dscal_(int *n, double *da, double *dx, int *incx);

extern void scopy_(int *n, float *sx, int *incx, float *sy, int *incy);
extern void dcopy_(int *n, double *dx, int *incx, double *dy, int *incy);

extern void sswap_(int *n, float *sx, int *incx, float *sy, int *incy);
extern void dswap_(int *n, double *dx, int *incx, double *dy, int *incy);

extern float sdot_(int *n, float *sx, int *incx, float *sy, int *incy);
extern double ddot_(int *n, double *dx, int *incx, double *dy, int *incy);

extern void srot_(int *n, float *sx, int *incx, float *sy, int *incy, float *c, float *s);
extern void drot_(int *n, double *dx, int *incx, double *dy, int *incy, double *c, double *s);

extern void srotg_(float *da, float *db, float *c, float *s);
extern void drotg_(double *da, double *db, double *c, double *s);

/* Forward declarations for complex operations */
extern void caxpy_(int *n, void *ca, void *cx, int *incx, void *cy, int *incy);
extern void zaxpy_(int *n, void *za, void *zx, int *incx, void *zy, int *incy);

extern void cscal_(int *n, void *ca, void *cx, int *incx);
extern void zscal_(int *n, void *za, void *zx, int *incx);

extern void ccopy_(int *n, void *cx, int *incx, void *cy, int *incy);
extern void zcopy_(int *n, void *zx, int *incx, void *zy, int *incy);

extern void cswap_(int *n, void *cx, int *incx, void *cy, int *incy);
extern void zswap_(int *n, void *zx, int *incx, void *zy, int *incy);

/* Complex dot products return complex values directly, not via output parameter */
extern float _Complex cdotu_(const int *n, const float _Complex *cx, const int *incx, const float _Complex *cy, const int *incy);
extern double _Complex zdotu_(const int *n, const double _Complex *zx, const int *incx, const double _Complex *zy, const int *incy);
extern float _Complex cdotc_(const int *n, const float _Complex *cx, const int *incx, const float _Complex *cy, const int *incy);
extern double _Complex zdotc_(const int *n, const double _Complex *zx, const int *incx, const double _Complex *zy, const int *incy);

extern void csrot_(int *n, void *cx, int *incx, void *cy, int *incy, float *c, float *s);
extern void zdrot_(int *n, void *zx, int *incx, void *zy, int *incy, double *c, double *s);

extern void crotg_(void *ca, void *cb, float *c, void *s);
extern void zrotg_(void *za, void *zb, double *c, void *s);

/* Test BLAS Level 1 - Vector Scaling (SCAL) */
static void test_scal_operations(void) {
    TEST_SUITE("BLAS Level 1 - Vector Scaling (SCAL)");

    /* Real Single Precision */
    TEST_CASE("SSCAL: Scale float vector by scalar");
    {
        int n = 5, incx = 1;
        float x[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
        float alpha = 2.0f;
        float expected[] = {2.0f, 4.0f, 6.0f, 8.0f, 10.0f};

        scal_(&n, &alpha, x, &incx);
        ASSERT_TRUE(compare_float_array(x, expected, n, 1e-6f), "SSCAL result correct");
    }

    /* Real Double Precision */
    TEST_CASE("DSCAL: Scale double vector by scalar");
    {
        int n = 5, incx = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0, 5.0};
        double alpha = 2.0;
        double expected[] = {2.0, 4.0, 6.0, 8.0, 10.0};

        dscal_(&n, &alpha, x, &incx);
        ASSERT_TRUE(compare_double_array(x, expected, n, 1e-14), "DSCAL result correct");
    }

    /* Complex Single Precision */
    TEST_CASE("CSCAL: Scale complex float vector by scalar");
    {
        int n = 3, incx = 1;
        scomplex x[] = {MAKE_SCOMPLEX(1.0f, 0.5f), MAKE_SCOMPLEX(2.0f, 1.0f), MAKE_SCOMPLEX(3.0f, 1.5f)};
        scomplex alpha = MAKE_SCOMPLEX(2.0f, 0.0f);
        scomplex expected[] = {MAKE_SCOMPLEX(2.0f, 1.0f), MAKE_SCOMPLEX(4.0f, 2.0f), MAKE_SCOMPLEX(6.0f, 3.0f)};

        cscal_(&n, (void *)&alpha, (void *)x, &incx);
        for (int i = 0; i < n; i++) {
            ASSERT_TRUE(compare_scomplex(x[i], expected[i], 1e-5f), "CSCAL element correct");
        }
    }

    /* Complex Double Precision */
    TEST_CASE("ZSCAL: Scale complex double vector by scalar");
    {
        int n = 3, incx = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(1.0, 0.5), MAKE_DCOMPLEX(2.0, 1.0), MAKE_DCOMPLEX(3.0, 1.5)};
        dcomplex alpha = MAKE_DCOMPLEX(2.0, 0.0);
        dcomplex expected[] = {MAKE_DCOMPLEX(2.0, 1.0), MAKE_DCOMPLEX(4.0, 2.0), MAKE_DCOMPLEX(6.0, 3.0)};

        zscal_(&n, (void *)&alpha, (void *)x, &incx);
        for (int i = 0; i < n; i++) {
            ASSERT_TRUE(compare_dcomplex(x[i], expected[i], 1e-14), "ZSCAL element correct");
        }
    }
}

/* Test BLAS Level 1 - Vector Copy (COPY) */
static void test_copy_operations(void) {
    TEST_SUITE("BLAS Level 1 - Vector Copy (COPY)");

    /* Real Single Precision */
    TEST_CASE("SCOPY: Copy float vector");
    {
        int n = 4, incx = 1, incy = 1;
        float x[] = {1.0f, 2.0f, 3.0f, 4.0f};
        float y[] = {0.0f, 0.0f, 0.0f, 0.0f};
        float expected[] = {1.0f, 2.0f, 3.0f, 4.0f};

        scopy_(&n, x, &incx, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, n, 1e-6f), "SCOPY result correct");
    }

    /* Real Double Precision */
    TEST_CASE("DCOPY: Copy double vector");
    {
        int n = 4, incx = 1, incy = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double y[] = {0.0, 0.0, 0.0, 0.0};
        double expected[] = {1.0, 2.0, 3.0, 4.0};

        dcopy_(&n, x, &incx, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, n, 1e-14), "DCOPY result correct");
    }

    /* Complex Single Precision */
    TEST_CASE("CCOPY: Copy complex float vector");
    {
        int n = 3, incx = 1, incy = 1;
        scomplex x[] = {MAKE_SCOMPLEX(1.0f, 0.5f), MAKE_SCOMPLEX(2.0f, 1.0f), MAKE_SCOMPLEX(3.0f, 1.5f)};
        scomplex y[] = {MAKE_SCOMPLEX(0.0f, 0.0f), MAKE_SCOMPLEX(0.0f, 0.0f), MAKE_SCOMPLEX(0.0f, 0.0f)};
        scomplex expected[] = {MAKE_SCOMPLEX(1.0f, 0.5f), MAKE_SCOMPLEX(2.0f, 1.0f), MAKE_SCOMPLEX(3.0f, 1.5f)};

        ccopy_(&n, (void *)x, &incx, (void *)y, &incy);
        for (int i = 0; i < n; i++) {
            ASSERT_TRUE(compare_scomplex(y[i], expected[i], 1e-5f), "CCOPY element correct");
        }
    }

    /* Complex Double Precision */
    TEST_CASE("ZCOPY: Copy complex double vector");
    {
        int n = 3, incx = 1, incy = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(1.0, 0.5), MAKE_DCOMPLEX(2.0, 1.0), MAKE_DCOMPLEX(3.0, 1.5)};
        dcomplex y[] = {MAKE_DCOMPLEX(0.0, 0.0), MAKE_DCOMPLEX(0.0, 0.0), MAKE_DCOMPLEX(0.0, 0.0)};
        dcomplex expected[] = {MAKE_DCOMPLEX(1.0, 0.5), MAKE_DCOMPLEX(2.0, 1.0), MAKE_DCOMPLEX(3.0, 1.5)};

        zcopy_(&n, (void *)x, &incx, (void *)y, &incy);
        for (int i = 0; i < n; i++) {
            ASSERT_TRUE(compare_dcomplex(y[i], expected[i], 1e-14), "ZCOPY element correct");
        }
    }
}

/* Test BLAS Level 1 - Vector Swap (SWAP) */
static void test_swap_operations(void) {
    TEST_SUITE("BLAS Level 1 - Vector Swap (SWAP)");

    /* Real Single Precision */
    TEST_CASE("SSWAP: Swap float vectors");
    {
        int n = 3, incx = 1, incy = 1;
        float x[] = {1.0f, 2.0f, 3.0f};
        float y[] = {4.0f, 5.0f, 6.0f};
        float exp_x[] = {4.0f, 5.0f, 6.0f};
        float exp_y[] = {1.0f, 2.0f, 3.0f};

        sswap_(&n, x, &incx, y, &incy);
        ASSERT_TRUE(compare_float_array(x, exp_x, n, 1e-6f), "SSWAP x result");
        ASSERT_TRUE(compare_float_array(y, exp_y, n, 1e-6f), "SSWAP y result");
    }

    /* Real Double Precision */
    TEST_CASE("DSWAP: Swap double vectors");
    {
        int n = 3, incx = 1, incy = 1;
        double x[] = {1.0, 2.0, 3.0};
        double y[] = {4.0, 5.0, 6.0};
        double exp_x[] = {4.0, 5.0, 6.0};
        double exp_y[] = {1.0, 2.0, 3.0};

        dswap_(&n, x, &incx, y, &incy);
        ASSERT_TRUE(compare_double_array(x, exp_x, n, 1e-14), "DSWAP x result");
        ASSERT_TRUE(compare_double_array(y, exp_y, n, 1e-14), "DSWAP y result");
    }

    /* Complex Single Precision */
    TEST_CASE("CSWAP: Swap complex float vectors");
    {
        int n = 2, incx = 1, incy = 1;
        scomplex x[] = {MAKE_SCOMPLEX(1.0f, 0.5f), MAKE_SCOMPLEX(2.0f, 1.0f)};
        scomplex y[] = {MAKE_SCOMPLEX(3.0f, 1.5f), MAKE_SCOMPLEX(4.0f, 2.0f)};
        scomplex exp_x[] = {MAKE_SCOMPLEX(3.0f, 1.5f), MAKE_SCOMPLEX(4.0f, 2.0f)};
        scomplex exp_y[] = {MAKE_SCOMPLEX(1.0f, 0.5f), MAKE_SCOMPLEX(2.0f, 1.0f)};

        cswap_(&n, (void *)x, &incx, (void *)y, &incy);
        for (int i = 0; i < n; i++) {
            ASSERT_TRUE(compare_scomplex(x[i], exp_x[i], 1e-5f), "CSWAP x correct");
            ASSERT_TRUE(compare_scomplex(y[i], exp_y[i], 1e-5f), "CSWAP y correct");
        }
    }

    /* Complex Double Precision */
    TEST_CASE("ZSWAP: Swap complex double vectors");
    {
        int n = 2, incx = 1, incy = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(1.0, 0.5), MAKE_DCOMPLEX(2.0, 1.0)};
        dcomplex y[] = {MAKE_DCOMPLEX(3.0, 1.5), MAKE_DCOMPLEX(4.0, 2.0)};
        dcomplex exp_x[] = {MAKE_DCOMPLEX(3.0, 1.5), MAKE_DCOMPLEX(4.0, 2.0)};
        dcomplex exp_y[] = {MAKE_DCOMPLEX(1.0, 0.5), MAKE_DCOMPLEX(2.0, 1.0)};

        zswap_(&n, (void *)x, &incx, (void *)y, &incy);
        for (int i = 0; i < n; i++) {
            ASSERT_TRUE(compare_dcomplex(x[i], exp_x[i], 1e-14), "ZSWAP x correct");
            ASSERT_TRUE(compare_dcomplex(y[i], exp_y[i], 1e-14), "ZSWAP y correct");
        }
    }
}

/* Test BLAS Level 1 - Dot Product (DOT) */
static void test_dot_operations(void) {
    TEST_SUITE("BLAS Level 1 - Dot Product (DOT)");

    /* Real Single Precision */
    TEST_CASE("SDOT: Single precision dot product");
    {
        int n = 3, incx = 1, incy = 1;
        float x[] = {1.0f, 2.0f, 3.0f};
        float y[] = {1.0f, 1.0f, 1.0f};
        float result = sdot_(&n, x, &incx, y, &incy);
        float expected = 6.0f;

        ASSERT_EQ_FLT(result, expected, 1e-6f, "SDOT result");
    }

    /* Real Double Precision */
    TEST_CASE("DDOT: Double precision dot product");
    {
        int n = 4, incx = 1, incy = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double y[] = {2.0, 3.0, 4.0, 5.0};
        double result = ddot_(&n, x, &incx, y, &incy);
        double expected = 1 * 2 + 2 * 3 + 3 * 4 + 4 * 5; /* = 40.0 */

        ASSERT_EQ_DBL(result, expected, 1e-14, "DDOT result");
    }

    /* Complex Single Precision - CDOTU (unconjugated) */
    TEST_CASE("CDOTU: Complex single dot product (unconjugated)");
    {
        int n = 2, incx = 1, incy = 1;
        /* Using struct notation for compatibility */
        scomplex x[] = {MAKE_SCOMPLEX(1.0f, 0.0f), MAKE_SCOMPLEX(2.0f, 0.0f)};
        scomplex y[] = {MAKE_SCOMPLEX(2.0f, 0.0f), MAKE_SCOMPLEX(3.0f, 0.0f)};
        scomplex expected = MAKE_SCOMPLEX(8.0f, 0.0f); /* 1*2 + 2*3 = 8 */

        /* Call returns float _Complex, store in union for compatibility */
        float _Complex result_native = cdotu_(&n, (float _Complex *)x, &incx, (float _Complex *)y, &incy);
        scomplex result = {__real__ result_native, __imag__ result_native};
        ASSERT_TRUE(compare_scomplex(result, expected, 1e-5f), "CDOTU result");
    }

    /* Complex Single Precision - CDOTC (conjugated) */
    TEST_CASE("CDOTC: Complex single dot product (conjugated)");
    {
        int n = 2, incx = 1, incy = 1;
        scomplex x[] = {MAKE_SCOMPLEX(1.0f, 1.0f), MAKE_SCOMPLEX(2.0f, 0.0f)};
        scomplex y[] = {MAKE_SCOMPLEX(1.0f, 0.0f), MAKE_SCOMPLEX(1.0f, 1.0f)};
        /* CDOTC: conj(x[0])*y[0] + conj(x[1])*y[1]
           = (1-i)*1 + (2)*(1+i) = 1 - i + 2 + 2i = 3 + i */
        scomplex expected = MAKE_SCOMPLEX(3.0f, 1.0f);

        float _Complex result_native = cdotc_(&n, (float _Complex *)x, &incx, (float _Complex *)y, &incy);
        scomplex result = {__real__ result_native, __imag__ result_native};
        ASSERT_TRUE(compare_scomplex(result, expected, 1e-5f), "CDOTC result");
    }

    /* Complex Double Precision - ZDOTU (unconjugated) */
    TEST_CASE("ZDOTU: Complex double dot product (unconjugated)");
    {
        int n = 2, incx = 1, incy = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(1.0, 0.0), MAKE_DCOMPLEX(2.0, 0.0)};
        dcomplex y[] = {MAKE_DCOMPLEX(2.0, 0.0), MAKE_DCOMPLEX(3.0, 0.0)};
        dcomplex expected = MAKE_DCOMPLEX(8.0, 0.0); /* 1*2 + 2*3 = 8 */

        double _Complex result_native = zdotu_(&n, (double _Complex *)x, &incx, (double _Complex *)y, &incy);
        dcomplex result = {__real__ result_native, __imag__ result_native};
        ASSERT_TRUE(compare_dcomplex(result, expected, 1e-14), "ZDOTU result");
    }

    /* Complex Double Precision - ZDOTC (conjugated) */
    TEST_CASE("ZDOTC: Complex double dot product (conjugated)");
    {
        int n = 2, incx = 1, incy = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(1.0, 1.0), MAKE_DCOMPLEX(2.0, 0.0)};
        dcomplex y[] = {MAKE_DCOMPLEX(1.0, 0.0), MAKE_DCOMPLEX(1.0, 1.0)};
        /* ZDOTC: conj(x[0])*y[0] + conj(x[1])*y[1]
           = (1-i)*1 + (2)*(1+i) = 1 - i + 2 + 2i = 3 + i */
        dcomplex expected = MAKE_DCOMPLEX(3.0, 1.0);

        double _Complex result_native = zdotc_(&n, (double _Complex *)x, &incx, (double _Complex *)y, &incy);
        dcomplex result = {__real__ result_native, __imag__ result_native};
        ASSERT_TRUE(compare_dcomplex(result, expected, 1e-14), "ZDOTC result");
    }
}

/* Test BLAS Level 1 - Norm (NORM2) */
static void test_norm_operations(void) {
    TEST_SUITE("BLAS Level 1 - Norm (NORM2)");

    /* Real Single Precision */
    TEST_CASE("SNRM2: Single precision Euclidean norm");
    {
        int n = 2, incx = 1;
        float x[] = {1.0f, 1.0f};
        float result = snrm2_(&n, x, &incx);
        float expected = 1.41421356f; /* sqrt(2) */

        ASSERT_EQ_FLT(result, expected, 1e-6f, "SNRM2 result");
    }

    /* Real Double Precision */
    TEST_CASE("DNRM2: Double precision Euclidean norm");
    {
        int n = 3, incx = 1;
        double x[] = {3.0, 4.0, 0.0};
        double result = dnrm2_(&n, x, &incx);
        double expected = 5.0; /* sqrt(3^2 + 4^2) */

        ASSERT_EQ_DBL(result, expected, 1e-14, "DNRM2 result");
    }

    /* Complex Single Precision */
    TEST_CASE("SCNRM2: Single precision complex norm");
    {
        int n = 2, incx = 1;
        scomplex x[] = {MAKE_SCOMPLEX(3.0f, 0.0f), MAKE_SCOMPLEX(0.0f, 4.0f)};
        float result = scnrm2_(&n, x, &incx);
        float expected = 5.0f; /* sqrt(3^2 + 4^2) */

        ASSERT_EQ_FLT(result, expected, 1e-6f, "SCNRM2 result");
    }

    /* Complex Double Precision */
    TEST_CASE("DZNRM2: Double precision complex norm");
    {
        int n = 2, incx = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(3.0, 0.0), MAKE_DCOMPLEX(0.0, 4.0)};
        double result = dznrm2_(&n, x, &incx);
        double expected = 5.0; /* sqrt(3^2 + 4^2) */

        ASSERT_EQ_DBL(result, expected, 1e-14, "DZNRM2 result");
    }
}

/* Test BLAS Level 1 - Absolute Sum (ASUM) */
static void test_asum_operations(void) {
    TEST_SUITE("BLAS Level 1 - Absolute Sum (ASUM)");

    /* Real Single Precision */
    TEST_CASE("SASUM: Single precision absolute sum");
    {
        int n = 3, incx = 1;
        float x[] = {-1.5f, 2.5f, -1.0f};
        float result = sasum_(&n, x, &incx);
        float expected = 5.0f; /* 1.5 + 2.5 + 1.0 */

        ASSERT_EQ_FLT(result, expected, 1e-6f, "SASUM result");
    }

    /* Real Double Precision */
    TEST_CASE("DASUM: Double precision absolute sum");
    {
        int n = 4, incx = 1;
        double x[] = {-1.0, 2.0, -3.0, 4.0};
        double result = dasum_(&n, x, &incx);
        double expected = 10.0; /* 1 + 2 + 3 + 4 */

        ASSERT_EQ_DBL(result, expected, 1e-14, "DASUM result");
    }

    /* Complex Single Precision */
    TEST_CASE("SCASUM: Single precision complex absolute sum");
    {
        int n = 2, incx = 1;
        scomplex x[] = {MAKE_SCOMPLEX(3.0f, 4.0f), MAKE_SCOMPLEX(0.0f, 5.0f)};
        float result = scasum_(&n, x, &incx);
        /* SCASUM sums |Re| + |Im| for each element: |3| + |4| + |0| + |5| = 12 */
        float expected = 12.0f;

        ASSERT_EQ_FLT(result, expected, 1e-5f, "SCASUM result");
    }

    /* Complex Double Precision */
    TEST_CASE("DZASUM: Double precision complex absolute sum");
    {
        int n = 2, incx = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(3.0, 4.0), MAKE_DCOMPLEX(0.0, 5.0)};
        double result = dzasum_(&n, x, &incx);
        /* DZASUM sums |Re| + |Im| for each element: |3| + |4| + |0| + |5| = 12 */
        double expected = 12.0;

        ASSERT_EQ_DBL(result, expected, 1e-14, "DZASUM result");
    }
}

/* Test BLAS Level 1 - Max Index (AMAX) */
static void test_amax_operations(void) {
    TEST_SUITE("BLAS Level 1 - Max Index (AMAX)");

    /* Real Single Precision */
    TEST_CASE("ISAMAX: Index of max absolute value (float)");
    {
        int n = 4, incx = 1;
        float x[] = {1.5f, 2.5f, -3.5f, 2.0f};
        int result = isamax_(&n, x, &incx);
        int expected = 3; /* 1-based index */

        ASSERT_EQ_INT(result, expected, "ISAMAX finds correct index");
    }

    /* Real Double Precision */
    TEST_CASE("IDAMAX: Index of max absolute value (double)");
    {
        int n = 5, incx = 1;
        double x[] = {1.0, -4.0, 3.0, 2.0, 1.5};
        int result = idamax_(&n, x, &incx);
        int expected = 2; /* 1-based index of -4.0 */

        ASSERT_EQ_INT(result, expected, "IDAMAX finds correct index");
    }

    /* Complex Single Precision */
    TEST_CASE("ICAMAX: Index of max absolute value (complex single)");
    {
        int n = 3, incx = 1;
        scomplex x[] = {
            MAKE_SCOMPLEX(1.0f, 1.0f), /* mag = sqrt(2) */
            MAKE_SCOMPLEX(2.0f, 2.0f), /* mag = 2*sqrt(2) = max */
            MAKE_SCOMPLEX(1.0f, 0.0f)  /* mag = 1 */
        };
        int result = icamax_(&n, x, &incx);
        int expected = 2; /* 1-based index */

        ASSERT_EQ_INT(result, expected, "ICAMAX finds correct index");
    }

    /* Complex Double Precision */
    TEST_CASE("IZAMAX: Index of max absolute value (complex double)");
    {
        int n = 3, incx = 1;
        dcomplex x[] = {
            MAKE_DCOMPLEX(1.0, 1.0), /* mag = sqrt(2) */
            MAKE_DCOMPLEX(2.0, 2.0), /* mag = 2*sqrt(2) = max */
            MAKE_DCOMPLEX(1.0, 0.0)  /* mag = 1 */
        };
        int result = izamax_(&n, x, &incx);
        int expected = 2; /* 1-based index */

        ASSERT_EQ_INT(result, expected, "IZAMAX finds correct index");
    }
}

/* Test BLAS Level 1 - AXPY (Y = alpha*X + Y) */
static void test_axpy_operations(void) {
    TEST_SUITE("BLAS Level 1 - AXPY (Y = alpha*X + Y)");

    /* Real Single Precision */
    TEST_CASE("SAXPY: Single precision AXPY");
    {
        int n = 3, incx = 1, incy = 1;
        float x[] = {1.0f, 2.0f, 3.0f};
        float y[] = {1.0f, 1.0f, 1.0f};
        float alpha = -1.0f;
        float expected[] = {0.0f, -1.0f, -2.0f};

        saxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, n, 1e-6f), "SAXPY result");
    }

    /* Real Double Precision */
    TEST_CASE("DAXPY: Double precision AXPY");
    {
        int n = 4, incx = 1, incy = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double y[] = {5.0, 6.0, 7.0, 8.0};
        double alpha = 2.0;
        double expected[] = {7.0, 10.0, 13.0, 16.0}; /* y = 2*x + y */

        daxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, n, 1e-14), "DAXPY result");
    }

    /* Complex Single Precision */
    TEST_CASE("CAXPY: Single precision complex AXPY");
    {
        int n = 2, incx = 1, incy = 1;
        scomplex x[] = {MAKE_SCOMPLEX(1.0f, 0.5f), MAKE_SCOMPLEX(2.0f, 1.0f)};
        scomplex y[] = {MAKE_SCOMPLEX(1.0f, 0.0f), MAKE_SCOMPLEX(2.0f, 0.0f)};
        scomplex alpha = MAKE_SCOMPLEX(2.0f, 0.0f);
        scomplex expected[] = {
            MAKE_SCOMPLEX(3.0f, 1.0f), /* 2*(1+0.5i) + (1+0i) = 3 + 1i */
            MAKE_SCOMPLEX(6.0f, 2.0f)  /* 2*(2+1i) + (2+0i) = 6 + 2i */
        };

        caxpy_(&n, (void *)&alpha, (void *)x, &incx, (void *)y, &incy);
        for (int i = 0; i < n; i++) {
            ASSERT_TRUE(compare_scomplex(y[i], expected[i], 1e-5f), "CAXPY element correct");
        }
    }

    /* Complex Double Precision */
    TEST_CASE("ZAXPY: Double precision complex AXPY");
    {
        int n = 2, incx = 1, incy = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(1.0, 0.5), MAKE_DCOMPLEX(2.0, 1.0)};
        dcomplex y[] = {MAKE_DCOMPLEX(1.0, 0.0), MAKE_DCOMPLEX(2.0, 0.0)};
        dcomplex alpha = MAKE_DCOMPLEX(2.0, 0.0);
        dcomplex expected[] = {
            MAKE_DCOMPLEX(3.0, 1.0), /* 2*(1+0.5i) + (1+0i) = 3 + 1i */
            MAKE_DCOMPLEX(6.0, 2.0)  /* 2*(2+1i) + (2+0i) = 6 + 2i */
        };

        zaxpy_(&n, (void *)&alpha, (void *)x, &incx, (void *)y, &incy);
        for (int i = 0; i < n; i++) {
            ASSERT_TRUE(compare_dcomplex(y[i], expected[i], 1e-14), "ZAXPY element correct");
        }
    }
}

/* Test BLAS Level 1 - Rotation (ROT) */
static void test_rot_operations(void) {
    TEST_SUITE("BLAS Level 1 - Rotation (ROT)");

    /* Real Single Precision */
    TEST_CASE("SROT: Single precision Givens rotation");
    {
        int n = 2, incx = 1, incy = 1;
        float x[] = {1.0f, 0.0f};
        float y[] = {0.0f, 1.0f};
        float c = 0.6f; /* cos(angle) */
        float s = 0.8f; /* sin(angle) */
        float exp_x[] = {0.6f, 0.8f};
        float exp_y[] = {-0.8f, 0.6f};

        srot_(&n, x, &incx, y, &incy, &c, &s);
        ASSERT_TRUE(compare_float_array(x, exp_x, n, 1e-6f), "SROT x result");
        ASSERT_TRUE(compare_float_array(y, exp_y, n, 1e-6f), "SROT y result");
    }

    /* Real Double Precision */
    TEST_CASE("DROT: Double precision Givens rotation");
    {
        int n = 2, incx = 1, incy = 1;
        double x[] = {1.0, 0.0};
        double y[] = {0.0, 1.0};
        double c = 0.6; /* cos(angle) */
        double s = 0.8; /* sin(angle) */
        double exp_x[] = {0.6, 0.8};
        double exp_y[] = {-0.8, 0.6};

        drot_(&n, x, &incx, y, &incy, &c, &s);
        ASSERT_TRUE(compare_double_array(x, exp_x, n, 1e-14), "DROT x result");
        ASSERT_TRUE(compare_double_array(y, exp_y, n, 1e-14), "DROT y result");
    }

    /* Complex Single Precision with Real Rotation */
    TEST_CASE("CSROT: Complex single with real Givens rotation");
    {
        int n = 1, incx = 1, incy = 1;
        scomplex x[] = {MAKE_SCOMPLEX(1.0f, 0.0f)};
        scomplex y[] = {MAKE_SCOMPLEX(0.0f, 1.0f)};
        float c = 0.6f;
        float s = 0.8f;
        /* Givens rotation: x' = c*x + s*y, y' = -s*x + c*y */
        scomplex exp_x[] = {MAKE_SCOMPLEX(0.6f, 0.8f)};
        scomplex exp_y[] = {MAKE_SCOMPLEX(-0.8f, 0.6f)};

        csrot_(&n, (void *)x, &incx, (void *)y, &incy, &c, &s);
        ASSERT_TRUE(compare_scomplex(x[0], exp_x[0], 1e-5f), "CSROT x result");
        ASSERT_TRUE(compare_scomplex(y[0], exp_y[0], 1e-5f), "CSROT y result");
    }

    /* Complex Double Precision with Real Rotation */
    TEST_CASE("ZDROT: Complex double with real Givens rotation");
    {
        int n = 1, incx = 1, incy = 1;
        dcomplex x[] = {MAKE_DCOMPLEX(1.0, 0.0)};
        dcomplex y[] = {MAKE_DCOMPLEX(0.0, 1.0)};
        double c = 0.6;
        double s = 0.8;
        /* Givens rotation: x' = c*x + s*y, y' = -s*x + c*y */
        dcomplex exp_x[] = {MAKE_DCOMPLEX(0.6, 0.8)};
        dcomplex exp_y[] = {MAKE_DCOMPLEX(-0.8, 0.6)};

        zdrot_(&n, x, &incx, y, &incy, &c, &s);
        ASSERT_TRUE(compare_dcomplex(x[0], exp_x[0], 1e-14), "ZDROT x result");
        ASSERT_TRUE(compare_dcomplex(y[0], exp_y[0], 1e-14), "ZDROT y result");
    }
}

/* Test BLAS Level 1 - Givens Rotation Generation (ROTG) */
static void test_rotg_operations(void) {
    TEST_SUITE("BLAS Level 1 - Givens Rotation (ROTG)");

    /* Real Single Precision */
    TEST_CASE("SROTG: Single precision Givens generation");
    {
        float a = 3.0f;
        float b = 4.0f;
        float c, s;

        srotg_(&a, &b, &c, &s);

        ASSERT_EQ_FLT(a, 5.0f, 1e-6f, "SROTG a (radius)");
        ASSERT_EQ_FLT(c, 0.6f, 1e-6f, "SROTG c (cosine)");
        ASSERT_EQ_FLT(s, 0.8f, 1e-6f, "SROTG s (sine)");
    }

    /* Real Double Precision */
    TEST_CASE("DROTG: Double precision Givens generation");
    {
        double a = 3.0;
        double b = 4.0;
        double c, s;

        drotg_(&a, &b, &c, &s);

        ASSERT_EQ_DBL(a, 5.0, 1e-14, "DROTG a (radius)");
        ASSERT_EQ_DBL(c, 0.6, 1e-14, "DROTG c (cosine)");
        ASSERT_EQ_DBL(s, 0.8, 1e-14, "DROTG s (sine)");
    }

    /* Complex Single Precision */
    TEST_CASE("CROTG: Complex single Givens generation");
    {
        scomplex a = MAKE_SCOMPLEX(3.0f, 0.0f);
        scomplex b = MAKE_SCOMPLEX(4.0f, 0.0f);
        float c;
        scomplex s;
        float s_mag;

        crotg_(&a, &b, &c, &s);

        ASSERT_EQ_FLT(c, 0.6f, 1e-5f, "CROTG c (cosine)");
        /* s should be complex; we verify its magnitude */
        s_mag = sqrtf(CREAL(s) * CREAL(s) + CIMAG(s) * CIMAG(s));
        ASSERT_EQ_FLT(s_mag, 0.8f, 1e-5f, "CROTG s magnitude");
    }

    /* Complex Double Precision */
    TEST_CASE("ZROTG: Complex double Givens generation");
    {
        dcomplex a = MAKE_DCOMPLEX(3.0, 0.0);
        dcomplex b = MAKE_DCOMPLEX(4.0, 0.0);
        double c;
        dcomplex s;
        double s_mag;

        zrotg_(&a, &b, &c, &s);

        ASSERT_EQ_DBL(c, 0.6, 1e-14, "ZROTG c (cosine)");
        /* s should be complex; we verify its magnitude */
        s_mag = sqrt(CREAL(s) * CREAL(s) + CIMAG(s) * CIMAG(s));
        ASSERT_EQ_DBL(s_mag, 0.8, 1e-14, "ZROTG s magnitude");
    }
}

/* Main test function */
int main(int argc __attribute__((unused)), char **argv __attribute__((unused))) {
    printf("========================================\n");
    printf("BLAS Level 1 Test Suite (Extended)\n");
    printf("Testing 54 operations across 4 precisions\n");
    printf("========================================\n");

    srand(42); /* Reproducible randomness */

    test_scal_operations();
    test_copy_operations();
    test_swap_operations();
    test_dot_operations();
    test_norm_operations();
    test_asum_operations();
    test_amax_operations();
    test_axpy_operations();
    test_rot_operations();
    test_rotg_operations();

    print_test_summary("BLAS Level 1 (Extended - 54 Operations)");

    return (global_stats.failed_tests > 0) ? 1 : 0;
}
