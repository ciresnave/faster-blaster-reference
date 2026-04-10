/* Test for clartv_ - apply a vector of complex plane rotations (single precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void clartv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
                    int *incc);

static const float TOL = 1e-5f;

static inline float _Complex mkc(float re, float im) {
    float _Complex z;
    __real__ z = re;
    __imag__ z = im;
    return z;
}

/* Test 1: Identity rotation (c=1, s=0) */
static void test_identity(void) {
    TEST_SUITE("clartv_ identity (c=1, s=0)");
    float _Complex x[] = {mkc(1, 2), mkc(3, 4)};
    float _Complex y[] = {mkc(5, 6), mkc(7, 8)};
    float c[] = {1.0f, 1.0f};
    float _Complex s[] = {mkc(0, 0), mkc(0, 0)};
    int n = 2, incx = 1, incy = 1, incc = 1;

    clartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_FLT(__real__ x[0], 1.0f, TOL, "Re(x[0]) unchanged");
    ASSERT_EQ_FLT(__imag__ x[0], 2.0f, TOL, "Im(x[0]) unchanged");
    ASSERT_EQ_FLT(__real__ y[0], 5.0f, TOL, "Re(y[0]) unchanged");
    ASSERT_EQ_FLT(__imag__ y[0], 6.0f, TOL, "Im(y[0]) unchanged");
    ASSERT_EQ_FLT(__real__ x[1], 3.0f, TOL, "Re(x[1]) unchanged");
    ASSERT_EQ_FLT(__imag__ x[1], 4.0f, TOL, "Im(x[1]) unchanged");
    ASSERT_EQ_FLT(__real__ y[1], 7.0f, TOL, "Re(y[1]) unchanged");
    ASSERT_EQ_FLT(__imag__ y[1], 8.0f, TOL, "Im(y[1]) unchanged");
}

/* Test 2: Swap rotation (c=0, s=1+0i) — x=y_old, y=-x_old */
static void test_swap(void) {
    TEST_SUITE("clartv_ swap (c=0, s=1)");
    float _Complex x[] = {mkc(1, 2)};
    float _Complex y[] = {mkc(3, 4)};
    float c[] = {0.0f};
    float _Complex s[] = {mkc(1, 0)};
    int n = 1, incx = 1, incy = 1, incc = 1;

    clartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* x_new = 0*x + 1*y = (3,4) */
    ASSERT_EQ_FLT(__real__ x[0], 3.0f, TOL, "Re(x) swap");
    ASSERT_EQ_FLT(__imag__ x[0], 4.0f, TOL, "Im(x) swap");
    /* y_new = 0*y - conj(1+0i)*x = -(1,2) = (-1,-2) */
    ASSERT_EQ_FLT(__real__ y[0], -1.0f, TOL, "Re(y) swap");
    ASSERT_EQ_FLT(__imag__ y[0], -2.0f, TOL, "Im(y) swap");
}

/* Test 3: Real s with Givens values (c=0.6, s=0.8+0i) */
static void test_real_givens(void) {
    TEST_SUITE("clartv_ real Givens (c=0.6, s=0.8)");
    float _Complex x[] = {mkc(5, 0)};
    float _Complex y[] = {mkc(10, 0)};
    float c[] = {0.6f};
    float _Complex s[] = {mkc(0.8f, 0)};
    int n = 1, incx = 1, incy = 1, incc = 1;

    clartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* x = 0.6*5 + 0.8*10 = 11 */
    ASSERT_EQ_FLT(__real__ x[0], 11.0f, TOL, "Re(x) Givens");
    ASSERT_EQ_FLT(__imag__ x[0], 0.0f, TOL, "Im(x) Givens");
    /* y = 0.6*10 - conj(0.8)*5 = 6 - 4 = 2 */
    ASSERT_EQ_FLT(__real__ y[0], 2.0f, TOL, "Re(y) Givens");
    ASSERT_EQ_FLT(__imag__ y[0], 0.0f, TOL, "Im(y) Givens");
}

/* Test 4: Complex s — verifies conjugate is applied in y update */
static void test_complex_s_conj(void) {
    TEST_SUITE("clartv_ complex s (conjugate test)");
    /* s = 0.6 + 0.8i, conj(s) = 0.6 - 0.8i */
    float _Complex x[] = {mkc(1, 0)};
    float _Complex y[] = {mkc(0, 1)};
    float c[] = {0.0f};
    float _Complex s[] = {mkc(0.6f, 0.8f)};
    int n = 1, incx = 1, incy = 1, incc = 1;

    clartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* x_new = 0*(1,0) + (0.6+0.8i)*(0,1) = (0.6+0.8i)*i = (-0.8+0.6i) */
    ASSERT_EQ_FLT(__real__ x[0], -0.8f, TOL, "Re(x) complex s");
    ASSERT_EQ_FLT(__imag__ x[0], 0.6f, TOL, "Im(x) complex s");
    /* y_new = 0*(0,1) - conj(0.6+0.8i)*(1,0) = -(0.6-0.8i) = (-0.6+0.8i) */
    ASSERT_EQ_FLT(__real__ y[0], -0.6f, TOL, "Re(y) conj(s)*x");
    ASSERT_EQ_FLT(__imag__ y[0], 0.8f, TOL, "Im(y) conj(s)*x");
}

/* Test 5: Purely imaginary s — strong conjugate test */
static void test_imaginary_s(void) {
    TEST_SUITE("clartv_ purely imaginary s");
    /* s = 0+i, conj(s) = 0-i = -i */
    float _Complex x[] = {mkc(2, 3)};
    float _Complex y[] = {mkc(4, 5)};
    float c[] = {1.0f};
    float _Complex s[] = {mkc(0, 1)};
    int n = 1, incx = 1, incy = 1, incc = 1;

    clartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* x_new = 1*(2,3) + i*(4,5) = (2,3) + (-5,4) = (-3,7) */
    ASSERT_EQ_FLT(__real__ x[0], -3.0f, TOL, "Re(x) imag s");
    ASSERT_EQ_FLT(__imag__ x[0], 7.0f, TOL, "Im(x) imag s");
    /* y_new = 1*(4,5) - conj(i)*(2,3) = (4,5) - (-i)*(2,3) = (4,5) + i*(2,3)
              = (4,5) + (-3,2) = (1,7) */
    ASSERT_EQ_FLT(__real__ y[0], 1.0f, TOL, "Re(y) imag s conj");
    ASSERT_EQ_FLT(__imag__ y[0], 7.0f, TOL, "Im(y) imag s conj");
}

/* Test 6: Varying c/s per element */
static void test_varying_rotations(void) {
    TEST_SUITE("clartv_ varying rotations per element");
    float _Complex x[] = {mkc(1, 0), mkc(0, 1)};
    float _Complex y[] = {mkc(0, 0), mkc(1, 0)};
    float c[] = {1.0f, 0.0f};
    float _Complex s[] = {mkc(0, 0), mkc(1, 0)};
    int n = 2, incx = 1, incy = 1, incc = 1;

    clartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* Element 0: identity */
    ASSERT_EQ_FLT(__real__ x[0], 1.0f, TOL, "Re(x[0]) identity");
    ASSERT_EQ_FLT(__imag__ x[0], 0.0f, TOL, "Im(x[0]) identity");
    ASSERT_EQ_FLT(__real__ y[0], 0.0f, TOL, "Re(y[0]) identity");
    ASSERT_EQ_FLT(__imag__ y[0], 0.0f, TOL, "Im(y[0]) identity");
    /* Element 1: c=0, s=1+0i: x_new=(1,0), y_new=-conj(1)*(0,1)=-(0,1)=(0,-1) */
    ASSERT_EQ_FLT(__real__ x[1], 1.0f, TOL, "Re(x[1]) swap");
    ASSERT_EQ_FLT(__imag__ x[1], 0.0f, TOL, "Im(x[1]) swap");
    ASSERT_EQ_FLT(__real__ y[1], 0.0f, TOL, "Re(y[1]) swap");
    ASSERT_EQ_FLT(__imag__ y[1], -1.0f, TOL, "Im(y[1]) swap");
}

/* Test 7: Non-unit stride */
static void test_non_unit_stride(void) {
    TEST_SUITE("clartv_ non-unit stride");
    float _Complex x[] = {mkc(1, 2), mkc(99, 99), mkc(3, 4)};
    float _Complex y[] = {mkc(5, 6), mkc(99, 99), mkc(7, 8)};
    float c[] = {1.0f, 99.0f, 0.0f};
    float _Complex s[] = {mkc(0, 0), mkc(99, 99), mkc(1, 0)};
    int n = 2, incx = 2, incy = 2, incc = 2;

    clartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* Element 0 at index 0: identity */
    ASSERT_EQ_FLT(__real__ x[0], 1.0f, TOL, "Re(x[0]) stride identity");
    ASSERT_EQ_FLT(__imag__ x[0], 2.0f, TOL, "Im(x[0]) stride identity");
    /* Element 1 at index 2: c=0, s=1 → x=(7,8), y=-conj(1)*(3,4)=(-3,-4) */
    ASSERT_EQ_FLT(__real__ x[2], 7.0f, TOL, "Re(x[2]) stride swap");
    ASSERT_EQ_FLT(__imag__ x[2], 8.0f, TOL, "Im(x[2]) stride swap");
    ASSERT_EQ_FLT(__real__ y[2], -3.0f, TOL, "Re(y[2]) stride swap");
    ASSERT_EQ_FLT(__imag__ y[2], -4.0f, TOL, "Im(y[2]) stride swap");
}

/* Test 8: n=0 quick return */
static void test_n_zero(void) {
    TEST_SUITE("clartv_ n=0 quick return");
    float _Complex x[] = {mkc(1, 2)};
    float _Complex y[] = {mkc(3, 4)};
    float c[] = {0.6f};
    float _Complex s[] = {mkc(0.8f, 0)};
    int n = 0, incx = 1, incy = 1, incc = 1;

    clartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_FLT(__real__ x[0], 1.0f, TOL, "Re(x) n=0");
    ASSERT_EQ_FLT(__imag__ x[0], 2.0f, TOL, "Im(x) n=0");
    ASSERT_EQ_FLT(__real__ y[0], 3.0f, TOL, "Re(y) n=0");
    ASSERT_EQ_FLT(__imag__ y[0], 4.0f, TOL, "Im(y) n=0");
}

int main(void) {
    srand(42);
    test_identity();
    test_swap();
    test_real_givens();
    test_complex_s_conj();
    test_imaginary_s();
    test_varying_rotations();
    test_non_unit_stride();
    test_n_zero();
    print_test_summary("clartv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
