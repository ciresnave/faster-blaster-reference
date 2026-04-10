#include "../test_common.h"

extern void zlagtf_(int *n, double _Complex *a, double _Complex *lambda, double _Complex *b, double _Complex *c, double _Complex *tol, double _Complex *d, int *in, int *info);

static void test_zlagtf_complex_no_pivot(void) {
    TEST_CASE("Complex double no-pivot factorization applies lambda shift");
    {
        int n = 2;
        double _Complex a[2] = {(4.0 + (1.0 * _Complex_I)), (5.0 + (1.0 * _Complex_I))};
        double _Complex lambda = (1.0 + (1.0 * _Complex_I));
        double _Complex b[1] = {(2.0 + (1.0 * _Complex_I))};
        double _Complex c[1] = {(1.0 + (0.0 * _Complex_I))};
        double _Complex tol = (0.0 + (0.0 * _Complex_I));
        double _Complex d[1] = {(99.0 + (0.0 * _Complex_I))};
        int in[2] = {-1, -1};
        int info = -1;

        zlagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "zlagtf info");
        ASSERT_EQ_DBL(creal(a[0]), 3.0, 1.0e-12, "zlagtf u11 real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zlagtf u11 imag");
        ASSERT_EQ_DBL(creal(a[1]), 10.0 / 3.0, 1.0e-12, "zlagtf u22 real");
        ASSERT_EQ_DBL(cimag(a[1]), -1.0 / 3.0, 1.0e-12, "zlagtf u22 imag");
        ASSERT_EQ_DBL(creal(c[0]), 1.0 / 3.0, 1.0e-12, "zlagtf c0 real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlagtf c0 imag");
        ASSERT_EQ_INT(in[0], 0, "zlagtf pivot flag");
        ASSERT_EQ_INT(in[1], 0, "zlagtf singular flag");
    }
}

static void test_zlagtf_pivot(void) {
    TEST_CASE("Complex double pivot path stores second superdiagonal and row interchange flag");
    {
        int n = 3;
        double _Complex a[3] = {1.0 + (0.0 * _Complex_I), 4.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        double _Complex lambda = 0.0 + (0.0 * _Complex_I);
        double _Complex b[2] = {2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I)};
        double _Complex c[2] = {4.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double _Complex tol = 0.0 + (0.0 * _Complex_I);
        double _Complex d[1] = {0.0 + (0.0 * _Complex_I)};
        int in[3] = {0, 0, 0};
        int info = -1;

        zlagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "zlagtf pivot info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zlagtf pivot u11");
        ASSERT_EQ_DBL(creal(a[1]), 1.0, 1.0e-12, "zlagtf pivot u22");
        ASSERT_EQ_DBL(creal(a[2]), 5.75, 1.0e-12, "zlagtf pivot u33");
        ASSERT_EQ_DBL(creal(d[0]), 3.0, 1.0e-12, "zlagtf pivot d0");
        ASSERT_EQ_INT(in[0], 1, "zlagtf pivot interchange");
        ASSERT_EQ_INT(in[2], 0, "zlagtf singular marker");
    }
}

static void test_zlagtf_singleton_singularity(void) {
    TEST_CASE("Single complex double entry shifted to zero marks near-singular location");
    {
        int n = 1;
        double _Complex a[1] = {(1.0 + (2.0 * _Complex_I))};
        double _Complex lambda = (1.0 + (2.0 * _Complex_I));
        double _Complex tol = 0.0 + (0.0 * _Complex_I);
        double _Complex d[1] = {0.0 + (0.0 * _Complex_I)};
        int in[1] = {0};
        int info = -1;

        zlagtf_(&n, a, &lambda, NULL, NULL, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "zlagtf singleton info");
        ASSERT_EQ_DBL(creal(a[0]), 0.0, 1.0e-12, "zlagtf singleton real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zlagtf singleton imag");
        ASSERT_EQ_INT(in[0], 1, "zlagtf singleton singular marker");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("zlagtf_ basic");
    test_zlagtf_complex_no_pivot();
    test_zlagtf_pivot();
    test_zlagtf_singleton_singularity();
    print_test_summary("zlagtf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
