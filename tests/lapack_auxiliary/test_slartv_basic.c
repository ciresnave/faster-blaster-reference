/* Test for slartv_ - apply a vector of real plane rotations (single precision) */
#define _USE_MATH_DEFINES
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void slartv_(int *n, float *x, int *incx, float *y, int *incy,
                    float *c, float *s, int *incc);

static const float TOL = 1e-6f;

/* Test 1: Identity rotation (c=1, s=0) — x, y unchanged */
static void test_identity(void) {
    TEST_SUITE("slartv_ identity (c=1, s=0)");
    float x[] = {1.0f, 2.0f, 3.0f};
    float y[] = {4.0f, 5.0f, 6.0f};
    float c[] = {1.0f, 1.0f, 1.0f};
    float s[] = {0.0f, 0.0f, 0.0f};
    int n = 3, incx = 1, incy = 1, incc = 1;

    slartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_FLT(x[0], 1.0f, TOL, "x[0] unchanged");
    ASSERT_EQ_FLT(x[1], 2.0f, TOL, "x[1] unchanged");
    ASSERT_EQ_FLT(x[2], 3.0f, TOL, "x[2] unchanged");
    ASSERT_EQ_FLT(y[0], 4.0f, TOL, "y[0] unchanged");
    ASSERT_EQ_FLT(y[1], 5.0f, TOL, "y[1] unchanged");
    ASSERT_EQ_FLT(y[2], 6.0f, TOL, "y[2] unchanged");
}

/* Test 2: Swap rotation (c=0, s=1) — x=y_old, y=-x_old */
static void test_swap(void) {
    TEST_SUITE("slartv_ swap (c=0, s=1)");
    float x[] = {1.0f, 2.0f};
    float y[] = {3.0f, 4.0f};
    float c[] = {0.0f, 0.0f};
    float s[] = {1.0f, 1.0f};
    int n = 2, incx = 1, incy = 1, incc = 1;

    slartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_FLT(x[0], 3.0f, TOL, "x[0] = y_old[0]");
    ASSERT_EQ_FLT(x[1], 4.0f, TOL, "x[1] = y_old[1]");
    ASSERT_EQ_FLT(y[0], -1.0f, TOL, "y[0] = -x_old[0]");
    ASSERT_EQ_FLT(y[1], -2.0f, TOL, "y[1] = -x_old[1]");
}

/* Test 3: Standard Givens rotation (c=0.6, s=0.8) */
static void test_givens(void) {
    TEST_SUITE("slartv_ Givens (c=0.6, s=0.8)");
    float x[] = {5.0f};
    float y[] = {10.0f};
    float c[] = {0.6f};
    float s[] = {0.8f};
    int n = 1, incx = 1, incy = 1, incc = 1;

    slartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* x_new = 0.6*5 + 0.8*10 = 3 + 8 = 11 */
    ASSERT_EQ_FLT(x[0], 11.0f, TOL, "x = c*x + s*y");
    /* y_new = 0.6*10 - 0.8*5 = 6 - 4 = 2 */
    ASSERT_EQ_FLT(y[0], 2.0f, TOL, "y = c*y - s*x");
}

/* Test 4: Different c/s per element — the key feature of LARTV */
static void test_varying_rotations(void) {
    TEST_SUITE("slartv_ varying c/s per element");
    float x[] = {1.0f, 2.0f, 3.0f};
    float y[] = {4.0f, 5.0f, 6.0f};
    float c[] = {1.0f, 0.0f, 0.6f};
    float s[] = {0.0f, 1.0f, 0.8f};
    int n = 3, incx = 1, incy = 1, incc = 1;

    slartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* Element 0: identity (c=1, s=0) */
    ASSERT_EQ_FLT(x[0], 1.0f, TOL, "x[0] identity");
    ASSERT_EQ_FLT(y[0], 4.0f, TOL, "y[0] identity");
    /* Element 1: swap (c=0, s=1) */
    ASSERT_EQ_FLT(x[1], 5.0f, TOL, "x[1] swap");
    ASSERT_EQ_FLT(y[1], -2.0f, TOL, "y[1] swap");
    /* Element 2: Givens (c=0.6, s=0.8): x=0.6*3+0.8*6=6.6, y=0.6*6-0.8*3=1.2 */
    ASSERT_EQ_FLT(x[2], 6.6f, TOL, "x[2] Givens");
    ASSERT_EQ_FLT(y[2], 1.2f, TOL, "y[2] Givens");
}

/* Test 5: Non-unit stride */
static void test_non_unit_stride(void) {
    TEST_SUITE("slartv_ non-unit stride");
    /* x uses stride 2, y uses stride 3, c/s use stride 2 */
    float x[] = {1.0f, 99.0f, 2.0f, 99.0f};
    float y[] = {3.0f, 99.0f, 99.0f, 4.0f, 99.0f, 99.0f};
    float c[] = {0.6f, 99.0f, 0.8f};
    float s[] = {0.8f, 99.0f, 0.6f};
    int n = 2, incx = 2, incy = 3, incc = 2;

    slartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* Element 0: c=0.6, s=0.8, x=1, y=3 → x=0.6+2.4=3.0, y=1.8-0.8=-1.0+1.8=1.0 */
    ASSERT_EQ_FLT(x[0], 0.6f * 1.0f + 0.8f * 3.0f, TOL, "x[0] strided");
    ASSERT_EQ_FLT(y[0], 0.6f * 3.0f - 0.8f * 1.0f, TOL, "y[0] strided");
    /* Element 1: c=0.8, s=0.6, x=2, y=4 → x=0.8*2+0.6*4=4.0, y=0.8*4-0.6*2=2.0 */
    ASSERT_EQ_FLT(x[2], 0.8f * 2.0f + 0.6f * 4.0f, TOL, "x[2] strided");
    ASSERT_EQ_FLT(y[3], 0.8f * 4.0f - 0.6f * 2.0f, TOL, "y[3] strided");
}

/* Test 6: n=0 quick return */
static void test_n_zero(void) {
    TEST_SUITE("slartv_ n=0 quick return");
    float x[] = {1.0f};
    float y[] = {2.0f};
    float c[] = {0.6f};
    float s[] = {0.8f};
    int n = 0, incx = 1, incy = 1, incc = 1;

    slartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_FLT(x[0], 1.0f, TOL, "x unchanged with n=0");
    ASSERT_EQ_FLT(y[0], 2.0f, TOL, "y unchanged with n=0");
}

/* Test 7: Negative values */
static void test_negative_values(void) {
    TEST_SUITE("slartv_ negative values");
    float x[] = {-3.0f, 7.0f};
    float y[] = {4.0f, -2.0f};
    float c[] = {0.8f, 0.5f};
    float s[] = {0.6f, -0.5f};
    int n = 2, incx = 1, incy = 1, incc = 1;

    slartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* Element 0: x=0.8*(-3)+0.6*4=0.0, y=0.8*4-0.6*(-3)=5.0 */
    ASSERT_EQ_FLT(x[0], 0.0f, TOL, "x[0] neg vals");
    ASSERT_EQ_FLT(y[0], 5.0f, TOL, "y[0] neg vals");
    /* Element 1: x=0.5*7+(-0.5)*(-2)=3.5+1.0=4.5, y=0.5*(-2)-(-0.5)*7=3.5-1.0=2.5 */
    ASSERT_EQ_FLT(x[1], 4.5f, TOL, "x[1] neg vals");
    ASSERT_EQ_FLT(y[1], 2.5f, TOL, "y[1] neg vals");
}

/* Test 8: Single element with exact rotation */
static void test_exact_rotation(void) {
    TEST_SUITE("slartv_ exact 45-degree rotation");
    float c45 = (float)cos(M_PI / 4.0);
    float s45 = (float)sin(M_PI / 4.0);
    float x[] = {1.0f};
    float y[] = {0.0f};
    float c[] = {c45};
    float s[] = {s45};
    int n = 1, incx = 1, incy = 1, incc = 1;

    slartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* x_new = c45*1 + s45*0 = c45 */
    ASSERT_EQ_FLT(x[0], c45, TOL, "x after 45-deg");
    /* y_new = c45*0 - s45*1 = -s45 */
    ASSERT_EQ_FLT(y[0], -s45, TOL, "y after 45-deg");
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
    print_test_summary("slartv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
