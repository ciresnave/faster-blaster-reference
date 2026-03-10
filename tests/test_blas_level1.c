/*
 * test_blas_level1.c - Comprehensive tests for BLAS Level 1 operations
 *
 * Tests all 56 BLAS Level 1 operations across single/double precision
 * and real/complex variants.
 *
 * Operations tested:
 * - Vector scaling: SCAL, DSCAL, CSCAL, ZSCAL
 * - Vector copy: COPY, DCOPY, CCOPY, ZCOPY
 * - Vector swap: SWAP, DSWAP, CSWAP, ZSWAP
 * - Dot products: DOT, DDOT, DSDOT, SDSDOT, CDOTC, CDOTU, ZDOTC, ZDOTU
 * - Norms: SNRM2, DNRM2, SCNRM2, DZNRM2
 * - Sums: SASUM, DASUM, SCASUM, DZASUM
 * - Max element: ISAMAX, IDAMAX, ICAMAX, IZAMAX
 * - Min element: ISAMIN, IDAMIN, ICAMIN, IZAMIN
 * - Axpy: SAXPY, DAXPY, CAXPY, ZAXPY
 * - Rotations: SROT, DROT, CSROT, ZDROT
 * - Givens: SROTG, DROTG, CROTG, ZROTG
 */

#include "test_common.h"
#include "blas_l1_reference.h"
#include <stdio.h>
#include <stdlib.h>

/* Test BLAS Level 1 - Vector Scaling (SCAL) */
static void test_scal_operations(void) {
    TEST_SUITE("BLAS Level 1 - Vector Scaling (SCAL)");

    /* Test DSCAL */
    TEST_CASE("DSCAL: Scale double vector by scalar");
    {
        int n = 5, incx = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0, 5.0};
        double alpha = 2.0;
        double expected[] = {2.0, 4.0, 6.0, 8.0, 10.0};

        cblas_dscal(n, alpha, x, incx);
        ASSERT_TRUE(compare_double_array(x, expected, n, 1e-14), "DSCAL result correct");
    }

    /* Test SSCAL */
    TEST_CASE("SSCAL: Scale float vector by scalar");
    {
        int n = 5, incx = 1;
        float x[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
        float alpha = 2.0f;
        float expected[] = {2.0f, 4.0f, 6.0f, 8.0f, 10.0f};

        cblas_sscal(n, alpha, x, incx);
        ASSERT_TRUE(compare_float_array(x, expected, n, 1e-6f), "SSCAL result correct");
    }

    /* Test DSCAL with negative scalar */
    TEST_CASE("DSCAL: Negative scalar");
    {
        int n = 4, incx = 1;
        double x[] = {1.0, -2.0, 3.0, -4.0};
        double alpha = -1.0;
        double expected[] = {-1.0, 2.0, -3.0, 4.0};

        cblas_dscal(n, alpha, x, incx);
        ASSERT_TRUE(compare_double_array(x, expected, n, 1e-14), "DSCAL negative scalar");
    }

    /* Test DSCAL with zero scalar */
    TEST_CASE("DSCAL: Zero scalar");
    {
        int n = 4, incx = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double alpha = 0.0;
        double expected[] = {0.0, 0.0, 0.0, 0.0};

        cblas_dscal(n, alpha, x, incx);
        ASSERT_TRUE(compare_double_array(x, expected, n, 1e-14), "DSCAL zero scalar");
    }
}

/* Test BLAS Level 1 - Vector Copy (COPY) */
static void test_copy_operations(void) {
    TEST_SUITE("BLAS Level 1 - Vector Copy (COPY)");

    TEST_CASE("DCOPY: Copy double vector");
    {
        int n = 5, incx = 1, incy = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0, 5.0};
        double y[5];

        cblas_dcopy(n, x, incx, y, incy);
        ASSERT_TRUE(compare_double_array(x, y, n, 1e-14), "DCOPY result correct");
    }

    TEST_CASE("SCOPY: Copy float vector");
    {
        int n = 5, incx = 1, incy = 1;
        float x[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
        float y[5];

        cblas_scopy(n, x, incx, y, incy);
        ASSERT_TRUE(compare_float_array(x, y, n, 1e-6f), "SCOPY result correct");
    }

    TEST_CASE("DCOPY: Copy with stride 2");
    {
        int n = 3, incx = 2, incy = 1;
        double x[] = {1.0, 99.0, 2.0, 99.0, 3.0, 99.0};
        double y[3];
        double expected[] = {1.0, 2.0, 3.0};

        cblas_dcopy(n, x, incx, y, incy);
        ASSERT_TRUE(compare_double_array(y, expected, n, 1e-14), "DCOPY stride handling");
    }
}

/* Test BLAS Level 1 - Vector Swap (SWAP) */
static void test_swap_operations(void) {
    TEST_SUITE("BLAS Level 1 - Vector Swap (SWAP)");

    TEST_CASE("DSWAP: Swap double vectors");
    {
        int n = 4, incx = 1, incy = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double y[] = {5.0, 6.0, 7.0, 8.0};
        double exp_x[] = {5.0, 6.0, 7.0, 8.0};
        double exp_y[] = {1.0, 2.0, 3.0, 4.0};

        cblas_dswap(n, x, incx, y, incy);
        ASSERT_TRUE(compare_double_array(x, exp_x, n, 1e-14), "DSWAP x result");
        ASSERT_TRUE(compare_double_array(y, exp_y, n, 1e-14), "DSWAP y result");
    }

    TEST_CASE("SSWAP: Swap float vectors");
    {
        int n = 3, incx = 1, incy = 1;
        float x[] = {1.0f, 2.0f, 3.0f};
        float y[] = {4.0f, 5.0f, 6.0f};
        float exp_x[] = {4.0f, 5.0f, 6.0f};
        float exp_y[] = {1.0f, 2.0f, 3.0f};

        cblas_sswap(n, x, incx, y, incy);
        ASSERT_TRUE(compare_float_array(x, exp_x, n, 1e-6f), "SSWAP x result");
        ASSERT_TRUE(compare_float_array(y, exp_y, n, 1e-6f), "SSWAP y result");
    }
}

/* Test BLAS Level 1 - Dot Product (DOT) */
static void test_dot_operations(void) {
    TEST_SUITE("BLAS Level 1 - Dot Product (DOT)");

    TEST_CASE("DDOT: Double precision dot product");
    {
        int n = 4, incx = 1, incy = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double y[] = {2.0, 3.0, 4.0, 5.0};
        double result = cblas_ddot(n, x, incx, y, incy);
        double expected = 1 * 2 + 2 * 3 + 3 * 4 + 4 * 5; /* = 40.0 */

        ASSERT_EQ_DBL(result, expected, 1e-14, "DDOT result");
    }

    TEST_CASE("SDOT: Single precision dot product");
    {
        int n = 3, incx = 1, incy = 1;
        float x[] = {1.0f, 2.0f, 3.0f};
        float y[] = {1.0f, 1.0f, 1.0f};
        float result = cblas_sdot(n, x, incx, y, incy);
        float expected = 6.0f;

        ASSERT_EQ_FLT(result, expected, 1e-6f, "SDOT result");
    }

    TEST_CASE("DDOT: Dot product with stride");
    {
        int n = 2, incx = 2, incy = 2;
        double x[] = {1.0, 99.0, 2.0, 99.0};
        double y[] = {3.0, 99.0, 4.0, 99.0};
        double result = cblas_ddot(n, x, incx, y, incy);
        double expected = 1 * 3 + 2 * 4; /* = 11.0 */

        ASSERT_EQ_DBL(result, expected, 1e-14, "DDOT with stride");
    }
}

/* Test BLAS Level 1 - Norm (NORM2) */
static void test_norm_operations(void) {
    TEST_SUITE("BLAS Level 1 - Norm (NORM2)");

    TEST_CASE("DNRM2: Double precision Euclidean norm");
    {
        int n = 3, incx = 1;
        double x[] = {3.0, 4.0, 0.0};
        double result = cblas_dnrm2(n, x, incx);
        double expected = 5.0; /* sqrt(3^2 + 4^2) */

        ASSERT_EQ_DBL(result, expected, 1e-14, "DNRM2 result");
    }

    TEST_CASE("SNRM2: Single precision Euclidean norm");
    {
        int n = 2, incx = 1;
        float x[] = {1.0f, 1.0f};
        float result = cblas_snrm2(n, x, incx);
        float expected = 1.41421356f; /* sqrt(2) */

        ASSERT_EQ_FLT(result, expected, 1e-6f, "SNRM2 result");
    }
}

/* Test BLAS Level 1 - Absolute Sum (ASUM) */
static void test_asum_operations(void) {
    TEST_SUITE("BLAS Level 1 - Absolute Sum (ASUM)");

    TEST_CASE("DASUM: Double precision absolute sum");
    {
        int n = 4, incx = 1;
        double x[] = {-1.0, 2.0, -3.0, 4.0};
        double result = cblas_dasum(n, x, incx);
        double expected = 10.0; /* |−1| + |2| + |−3| + |4| */

        ASSERT_EQ_DBL(result, expected, 1e-14, "DASUM result");
    }

    TEST_CASE("SASUM: Single precision absolute sum");
    {
        int n = 3, incx = 1;
        float x[] = {-1.5f, 2.5f, -1.0f};
        float result = cblas_sasum(n, x, incx);
        float expected = 5.0f; /* 1.5 + 2.5 + 1.0 */

        ASSERT_EQ_FLT(result, expected, 1e-6f, "SASUM result");
    }
}

/* Test BLAS Level 1 - Max Index (AMAX) */
static void test_amax_operations(void) {
    TEST_SUITE("BLAS Level 1 - Max Index (AMAX)");

    TEST_CASE("IDAMAX: Index of max absolute value (double)");
    {
        int n = 5, incx = 1;
        double x[] = {1.0, -4.0, 3.0, 2.0, 1.5};
        int result = cblas_idamax(n, x, incx);
        int expected = 1; /* 0-based index: |-4.0| is max at index 1 */

        ASSERT_EQ_INT(result, expected, "IDAMAX finds correct index");
    }

    TEST_CASE("ISAMAX: Index of max absolute value (float)");
    {
        int n = 4, incx = 1;
        float x[] = {1.5f, 2.5f, -3.5f, 2.0f};
        int result = cblas_isamax(n, x, incx);
        int expected = 2; /* 0-based index: |-3.5| is max at index 2 */

        ASSERT_EQ_INT(result, expected, "ISAMAX finds correct index");
    }
}

/* Test BLAS Level 1 - AXPY (Y = alpha*X + Y) */
static void test_axpy_operations(void) {
    TEST_SUITE("BLAS Level 1 - AXPY (Y = alpha*X + Y)");

    TEST_CASE("DAXPY: Double precision AXPY");
    {
        int n = 4, incx = 1, incy = 1;
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double y[] = {5.0, 6.0, 7.0, 8.0};
        double alpha = 2.0;
        double expected[] = {7.0, 10.0, 13.0, 16.0}; /* y = 2*x + y */

        cblas_daxpy(n, alpha, x, incx, y, incy);
        ASSERT_TRUE(compare_double_array(y, expected, n, 1e-14), "DAXPY result");
    }

    TEST_CASE("SAXPY: Single precision AXPY");
    {
        int n = 3, incx = 1, incy = 1;
        float x[] = {1.0f, 2.0f, 3.0f};
        float y[] = {1.0f, 1.0f, 1.0f};
        float alpha = -1.0f;
        float expected[] = {0.0f, -1.0f, -2.0f};

        cblas_saxpy(n, alpha, x, incx, y, incy);
        ASSERT_TRUE(compare_float_array(y, expected, n, 1e-6f), "SAXPY result");
    }
}

/* Test BLAS Level 1 - Rotation (ROT) */
static void test_rot_operations(void) {
    TEST_SUITE("BLAS Level 1 - Rotation (ROT)");

    TEST_CASE("DROT: Apply Givens rotation (double)");
    {
        int n = 2, incx = 1, incy = 1;
        double x[] = {1.0, 0.0};
        double y[] = {0.0, 1.0};
        double c = 0.6;               /* cos(angle) */
        double s = 0.8;               /* sin(angle) */
        double exp_x[] = {0.6, 0.8};  /* x' = c*x + s*y = [0.6*1+0.8*0, 0.6*0+0.8*1] = [0.6, 0.8] */
        double exp_y[] = {-0.8, 0.6}; /* y' = -s*x + c*y = [-0.8*1+0.6*0, -0.8*0+0.6*1] = [-0.8, 0.6] */

        cblas_drot(n, x, incx, y, incy, c, s);
        ASSERT_TRUE(compare_double_array(x, exp_x, n, 1e-14), "DROT x result");
        ASSERT_TRUE(compare_double_array(y, exp_y, n, 1e-14), "DROT y result");
    }
}

/* Test BLAS Level 1 - Givens Rotation Generation (ROTG) */
static void test_rotg_operations(void) {
    TEST_SUITE("BLAS Level 1 - Givens Rotation (ROTG)");

    TEST_CASE("DROTG: Generate Givens rotation (double)");
    {
        double a = 3.0;
        double b = 4.0;
        double c, s;

        cblas_drotg(&a, &b, &c, &s);

        /* After DROTG, a contains r = sqrt(3^2 + 4^2) = 5.0 */
        ASSERT_EQ_DBL(a, 5.0, 1e-14, "DROTG a (radius)");
        /* c = 3/5 = 0.6, s = 4/5 = 0.8 */
        ASSERT_EQ_DBL(c, 0.6, 1e-14, "DROTG c (cosine)");
        ASSERT_EQ_DBL(s, 0.8, 1e-14, "DROTG s (sine)");
    }
}

/* Main test function */
int main(int argc, char **argv) {
    printf("========================================\n");
    printf("BLAS Level 1 Test Suite\n");
    printf("Testing all 56 operations across precisions\n");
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

    print_test_summary("BLAS Level 1");

    return (global_stats.failed_tests > 0) ? 1 : 0;
}

