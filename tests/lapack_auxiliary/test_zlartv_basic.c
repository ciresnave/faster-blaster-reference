/* Test for zlartv_ - apply a vector of complex plane rotations (double precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zlartv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c, double _Complex *s,
                    int *incc);

static const double TOL = 1e-14;

static inline double _Complex mkz(double re, double im) {
    double _Complex z;
    __real__ z = re;
    __imag__ z = im;
    return z;
}

/* Test 1: Identity rotation (c=1, s=0) */
static void test_identity(void) {
    TEST_SUITE("zlartv_ identity (c=1, s=0)");
    double _Complex x[] = {mkz(1, 2), mkz(3, 4)};
    double _Complex y[] = {mkz(5, 6), mkz(7, 8)};
    double c[] = {1.0, 1.0};
    double _Complex s[] = {mkz(0, 0), mkz(0, 0)};
    int n = 2, incx = 1, incy = 1, incc = 1;

    zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(__real__ x[0], 1.0, TOL, "Re(x[0]) unchanged");
    ASSERT_EQ_DBL(__imag__ x[0], 2.0, TOL, "Im(x[0]) unchanged");
    ASSERT_EQ_DBL(__real__ y[0], 5.0, TOL, "Re(y[0]) unchanged");
    ASSERT_EQ_DBL(__imag__ y[0], 6.0, TOL, "Im(y[0]) unchanged");
    ASSERT_EQ_DBL(__real__ x[1], 3.0, TOL, "Re(x[1]) unchanged");
    ASSERT_EQ_DBL(__imag__ x[1], 4.0, TOL, "Im(x[1]) unchanged");
    ASSERT_EQ_DBL(__real__ y[1], 7.0, TOL, "Re(y[1]) unchanged");
    ASSERT_EQ_DBL(__imag__ y[1], 8.0, TOL, "Im(y[1]) unchanged");
}

/* Test 2: Swap rotation (c=0, s=1+0i) */
static void test_swap(void) {
    TEST_SUITE("zlartv_ swap (c=0, s=1)");
    double _Complex x[] = {mkz(1, 2)};
    double _Complex y[] = {mkz(3, 4)};
    double c[] = {0.0};
    double _Complex s[] = {mkz(1, 0)};
    int n = 1, incx = 1, incy = 1, incc = 1;

    zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(__real__ x[0], 3.0, TOL, "Re(x) swap");
    ASSERT_EQ_DBL(__imag__ x[0], 4.0, TOL, "Im(x) swap");
    ASSERT_EQ_DBL(__real__ y[0], -1.0, TOL, "Re(y) swap");
    ASSERT_EQ_DBL(__imag__ y[0], -2.0, TOL, "Im(y) swap");
}

/* Test 3: Real s with Givens values (c=0.6, s=0.8+0i) */
static void test_real_givens(void) {
    TEST_SUITE("zlartv_ real Givens (c=0.6, s=0.8)");
    double _Complex x[] = {mkz(5, 0)};
    double _Complex y[] = {mkz(10, 0)};
    double c[] = {0.6};
    double _Complex s[] = {mkz(0.8, 0)};
    int n = 1, incx = 1, incy = 1, incc = 1;

    zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(__real__ x[0], 11.0, TOL, "Re(x) Givens");
    ASSERT_EQ_DBL(__imag__ x[0], 0.0, TOL, "Im(x) Givens");
    ASSERT_EQ_DBL(__real__ y[0], 2.0, TOL, "Re(y) Givens");
    ASSERT_EQ_DBL(__imag__ y[0], 0.0, TOL, "Im(y) Givens");
}

/* Test 4: Complex s — verifies conjugate is applied in y update */
static void test_complex_s_conj(void) {
    TEST_SUITE("zlartv_ complex s (conjugate test)");
    double _Complex x[] = {mkz(1, 0)};
    double _Complex y[] = {mkz(0, 1)};
    double c[] = {0.0};
    double _Complex s[] = {mkz(0.6, 0.8)};
    int n = 1, incx = 1, incy = 1, incc = 1;

    zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* x_new = 0*(1,0) + (0.6+0.8i)*(0,1) = (-0.8+0.6i) */
    ASSERT_EQ_DBL(__real__ x[0], -0.8, TOL, "Re(x) complex s");
    ASSERT_EQ_DBL(__imag__ x[0], 0.6, TOL, "Im(x) complex s");
    /* y_new = 0*(0,1) - conj(0.6+0.8i)*(1,0) = -(0.6-0.8i) = (-0.6+0.8i) */
    ASSERT_EQ_DBL(__real__ y[0], -0.6, TOL, "Re(y) conj(s)*x");
    ASSERT_EQ_DBL(__imag__ y[0], 0.8, TOL, "Im(y) conj(s)*x");
}

/* Test 5: Purely imaginary s — strong conjugate test */
static void test_imaginary_s(void) {
    TEST_SUITE("zlartv_ purely imaginary s");
    double _Complex x[] = {mkz(2, 3)};
    double _Complex y[] = {mkz(4, 5)};
    double c[] = {1.0};
    double _Complex s[] = {mkz(0, 1)};
    int n = 1, incx = 1, incy = 1, incc = 1;

    zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    /* x_new = 1*(2,3) + i*(4,5) = (2,3) + (-5,4) = (-3,7) */
    ASSERT_EQ_DBL(__real__ x[0], -3.0, TOL, "Re(x) imag s");
    ASSERT_EQ_DBL(__imag__ x[0], 7.0, TOL, "Im(x) imag s");
    /* y_new = 1*(4,5) - (-i)*(2,3) = (4,5) + i*(2,3) = (4,5)+(-3,2) = (1,7) */
    ASSERT_EQ_DBL(__real__ y[0], 1.0, TOL, "Re(y) imag s conj");
    ASSERT_EQ_DBL(__imag__ y[0], 7.0, TOL, "Im(y) imag s conj");
}

/* Test 6: Varying c/s per element */
static void test_varying_rotations(void) {
    TEST_SUITE("zlartv_ varying rotations per element");
    double _Complex x[] = {mkz(1, 0), mkz(0, 1)};
    double _Complex y[] = {mkz(0, 0), mkz(1, 0)};
    double c[] = {1.0, 0.0};
    double _Complex s[] = {mkz(0, 0), mkz(1, 0)};
    int n = 2, incx = 1, incy = 1, incc = 1;

    zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(__real__ x[0], 1.0, TOL, "Re(x[0]) identity");
    ASSERT_EQ_DBL(__imag__ x[0], 0.0, TOL, "Im(x[0]) identity");
    ASSERT_EQ_DBL(__real__ y[0], 0.0, TOL, "Re(y[0]) identity");
    ASSERT_EQ_DBL(__imag__ y[0], 0.0, TOL, "Im(y[0]) identity");
    ASSERT_EQ_DBL(__real__ x[1], 1.0, TOL, "Re(x[1]) swap");
    ASSERT_EQ_DBL(__imag__ x[1], 0.0, TOL, "Im(x[1]) swap");
    ASSERT_EQ_DBL(__real__ y[1], 0.0, TOL, "Re(y[1]) swap");
    ASSERT_EQ_DBL(__imag__ y[1], -1.0, TOL, "Im(y[1]) swap");
}

/* Test 7: Non-unit stride */
static void test_non_unit_stride(void) {
    TEST_SUITE("zlartv_ non-unit stride");
    double _Complex x[] = {mkz(1, 2), mkz(99, 99), mkz(3, 4)};
    double _Complex y[] = {mkz(5, 6), mkz(99, 99), mkz(7, 8)};
    double c[] = {1.0, 99.0, 0.0};
    double _Complex s[] = {mkz(0, 0), mkz(99, 99), mkz(1, 0)};
    int n = 2, incx = 2, incy = 2, incc = 2;

    zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(__real__ x[0], 1.0, TOL, "Re(x[0]) stride identity");
    ASSERT_EQ_DBL(__imag__ x[0], 2.0, TOL, "Im(x[0]) stride identity");
    ASSERT_EQ_DBL(__real__ x[2], 7.0, TOL, "Re(x[2]) stride swap");
    ASSERT_EQ_DBL(__imag__ x[2], 8.0, TOL, "Im(x[2]) stride swap");
    ASSERT_EQ_DBL(__real__ y[2], -3.0, TOL, "Re(y[2]) stride swap");
    ASSERT_EQ_DBL(__imag__ y[2], -4.0, TOL, "Im(y[2]) stride swap");
}

/* Test 8: n=0 quick return */
static void test_n_zero(void) {
    TEST_SUITE("zlartv_ n=0 quick return");
    double _Complex x[] = {mkz(1, 2)};
    double _Complex y[] = {mkz(3, 4)};
    double c[] = {0.6};
    double _Complex s[] = {mkz(0.8, 0)};
    int n = 0, incx = 1, incy = 1, incc = 1;

    zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

    ASSERT_EQ_DBL(__real__ x[0], 1.0, TOL, "Re(x) n=0");
    ASSERT_EQ_DBL(__imag__ x[0], 2.0, TOL, "Im(x) n=0");
    ASSERT_EQ_DBL(__real__ y[0], 3.0, TOL, "Re(y) n=0");
    ASSERT_EQ_DBL(__imag__ y[0], 4.0, TOL, "Im(y) n=0");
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
    print_test_summary("zlartv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
