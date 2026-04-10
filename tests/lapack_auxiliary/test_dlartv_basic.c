/* Test for dlartv_ - apply a vector of real plane rotations (double precision) */
#define _USE_MATH_DEFINES
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void dlartv_(int *n, double *x, int *incx, double *y, int *incy,
                    double *c, double *s, int *incc);

static const double TOL = 1e-14;

/* Test 1: Identity rotation (c=1, s=0) — x, y unchanged */
static void test_identity(void) {
    TEST_SUITE("dlartv_ identity (c=1, s=0)");
    double x[] = {1.0, 2.0, 3.0};
    double y[] = {4.0, 5.0, 6.0};
    double c[] = {1.0, 1.0, 1.0};
    double s[] = {0.0, 0.0, 0.0};
    int n = 3, incx = 1, incy = 1, incc = 1;

    dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(x[0], 1.0, TOL, "x[0] unchanged");
    ASSERT_EQ_DBL(x[1], 2.0, TOL, "x[1] unchanged");
    ASSERT_EQ_DBL(x[2], 3.0, TOL, "x[2] unchanged");
    ASSERT_EQ_DBL(y[0], 4.0, TOL, "y[0] unchanged");
    ASSERT_EQ_DBL(y[1], 5.0, TOL, "y[1] unchanged");
    ASSERT_EQ_DBL(y[2], 6.0, TOL, "y[2] unchanged");
}

/* Test 2: Swap rotation (c=0, s=1) — x=y_old, y=-x_old */
static void test_swap(void) {
    TEST_SUITE("dlartv_ swap (c=0, s=1)");
    double x[] = {1.0, 2.0};
    double y[] = {3.0, 4.0};
    double c[] = {0.0, 0.0};
    double s[] = {1.0, 1.0};
    int n = 2, incx = 1, incy = 1, incc = 1;

    dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(x[0], 3.0, TOL, "x[0] = y_old[0]");
    ASSERT_EQ_DBL(x[1], 4.0, TOL, "x[1] = y_old[1]");
    ASSERT_EQ_DBL(y[0], -1.0, TOL, "y[0] = -x_old[0]");
    ASSERT_EQ_DBL(y[1], -2.0, TOL, "y[1] = -x_old[1]");
}

/* Test 3: Standard Givens rotation (c=0.6, s=0.8) */
static void test_givens(void) {
    TEST_SUITE("dlartv_ Givens (c=0.6, s=0.8)");
    double x[] = {5.0};
    double y[] = {10.0};
    double c[] = {0.6};
    double s[] = {0.8};
    int n = 1, incx = 1, incy = 1, incc = 1;

    dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(x[0], 11.0, TOL, "x = c*x + s*y");
    ASSERT_EQ_DBL(y[0], 2.0, TOL, "y = c*y - s*x");
}

/* Test 4: Different c/s per element */
static void test_varying_rotations(void) {
    TEST_SUITE("dlartv_ varying c/s per element");
    double x[] = {1.0, 2.0, 3.0};
    double y[] = {4.0, 5.0, 6.0};
    double c[] = {1.0, 0.0, 0.6};
    double s[] = {0.0, 1.0, 0.8};
    int n = 3, incx = 1, incy = 1, incc = 1;

    dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(x[0], 1.0, TOL, "x[0] identity");
    ASSERT_EQ_DBL(y[0], 4.0, TOL, "y[0] identity");
    ASSERT_EQ_DBL(x[1], 5.0, TOL, "x[1] swap");
    ASSERT_EQ_DBL(y[1], -2.0, TOL, "y[1] swap");
    ASSERT_EQ_DBL(x[2], 6.6, TOL, "x[2] Givens");
    ASSERT_EQ_DBL(y[2], 1.2, TOL, "y[2] Givens");
}

/* Test 5: Non-unit stride */
static void test_non_unit_stride(void) {
    TEST_SUITE("dlartv_ non-unit stride");
    double x[] = {1.0, 99.0, 2.0, 99.0};
    double y[] = {3.0, 99.0, 99.0, 4.0, 99.0, 99.0};
    double c[] = {0.6, 99.0, 0.8};
    double s[] = {0.8, 99.0, 0.6};
    int n = 2, incx = 2, incy = 3, incc = 2;

    dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(x[0], 0.6 * 1.0 + 0.8 * 3.0, TOL, "x[0] strided");
    ASSERT_EQ_DBL(y[0], 0.6 * 3.0 - 0.8 * 1.0, TOL, "y[0] strided");
    ASSERT_EQ_DBL(x[2], 0.8 * 2.0 + 0.6 * 4.0, TOL, "x[2] strided");
    ASSERT_EQ_DBL(y[3], 0.8 * 4.0 - 0.6 * 2.0, TOL, "y[3] strided");
}

/* Test 6: n=0 quick return */
static void test_n_zero(void) {
    TEST_SUITE("dlartv_ n=0 quick return");
    double x[] = {1.0};
    double y[] = {2.0};
    double c[] = {0.6};
    double s[] = {0.8};
    int n = 0, incx = 1, incy = 1, incc = 1;

    dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(x[0], 1.0, TOL, "x unchanged with n=0");
    ASSERT_EQ_DBL(y[0], 2.0, TOL, "y unchanged with n=0");
}

/* Test 7: Negative values */
static void test_negative_values(void) {
    TEST_SUITE("dlartv_ negative values");
    double x[] = {-3.0, 7.0};
    double y[] = {4.0, -2.0};
    double c[] = {0.8, 0.5};
    double s[] = {0.6, -0.5};
    int n = 2, incx = 1, incy = 1, incc = 1;

    dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(x[0], 0.0, TOL, "x[0] neg vals");
    ASSERT_EQ_DBL(y[0], 5.0, TOL, "y[0] neg vals");
    ASSERT_EQ_DBL(x[1], 4.5, TOL, "x[1] neg vals");
    ASSERT_EQ_DBL(y[1], 2.5, TOL, "y[1] neg vals");
}

/* Test 8: Exact 45-degree rotation */
static void test_exact_rotation(void) {
    TEST_SUITE("dlartv_ exact 45-degree rotation");
    double c45 = cos(M_PI / 4.0);
    double s45 = sin(M_PI / 4.0);
    double x[] = {1.0};
    double y[] = {0.0};
    double c[] = {c45};
    double s[] = {s45};
    int n = 1, incx = 1, incy = 1, incc = 1;

    dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(x[0], c45, TOL, "x after 45-deg");
    ASSERT_EQ_DBL(y[0], -s45, TOL, "y after 45-deg");
}

int main(void) {
    srand(42);
    test_identity();
    test_swap();
    test_givens();
    test_varying_rotations();
    test_non_unit_stride();
    test_n_zero();
    test_negative_values();
    test_exact_rotation();
    print_test_summary("dlartv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
