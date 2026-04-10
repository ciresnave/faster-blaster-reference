#include "../test_common.h"

extern void dlagtf_(int *n, double *a, double *lambda, double *b, double *c, double *tol, double *d, int *in, int *info);

static void test_dlagtf_no_pivot(void) {
    TEST_CASE("No-pivot factorization applies lambda shift and computes multipliers");
    {
        int n = 2;
        double a[2] = {4.0, 5.0};
        double lambda = 1.0;
        double b[1] = {2.0};
        double c[1] = {1.0};
        double tol = 0.0;
        double d[1] = {99.0};
        int in[2] = {-1, -1};
        int info = -1;

        dlagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "dlagtf info");
        ASSERT_EQ_DBL(a[0], 3.0, 1.0e-12, "dlagtf u11");
        ASSERT_EQ_DBL(a[1], 10.0 / 3.0, 1.0e-12, "dlagtf u22");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "dlagtf superdiag");
        ASSERT_EQ_DBL(c[0], 1.0 / 3.0, 1.0e-12, "dlagtf multiplier");
        ASSERT_EQ_DBL(d[0], 99.0, 1.0e-12, "dlagtf second superdiag untouched");
        ASSERT_EQ_INT(in[0], 0, "dlagtf pivot flag");
        ASSERT_EQ_INT(in[1], 0, "dlagtf singular flag");
    }
}

static void test_dlagtf_pivot(void) {
    TEST_CASE("Pivot path stores second superdiagonal and row interchange flag");
    {
        int n = 3;
        double a[3] = {1.0, 4.0, 5.0};
        double lambda = 0.0;
        double b[2] = {2.0, 3.0};
        double c[2] = {4.0, 1.0};
        double tol = 0.0;
        double d[1] = {0.0};
        int in[3] = {0, 0, 0};
        int info = -1;

        dlagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "dlagtf pivot info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "dlagtf pivot u11");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0e-12, "dlagtf pivot u22");
        ASSERT_EQ_DBL(a[2], 5.75, 1.0e-12, "dlagtf pivot u33");
        ASSERT_EQ_DBL(b[0], 4.0, 1.0e-12, "dlagtf pivot b0");
        ASSERT_EQ_DBL(b[1], -0.75, 1.0e-12, "dlagtf pivot b1");
        ASSERT_EQ_DBL(c[0], 0.25, 1.0e-12, "dlagtf pivot c0");
        ASSERT_EQ_DBL(c[1], 1.0, 1.0e-12, "dlagtf pivot c1");
        ASSERT_EQ_DBL(d[0], 3.0, 1.0e-12, "dlagtf pivot d0");
        ASSERT_EQ_INT(in[0], 1, "dlagtf pivot interchange");
        ASSERT_EQ_INT(in[1], 0, "dlagtf later pivot flag");
        ASSERT_EQ_INT(in[2], 0, "dlagtf singular marker");
    }
}

static void test_dlagtf_singleton_singularity(void) {
    TEST_CASE("Single entry shifted to zero marks near-singular location");
    {
        int n = 1;
        double a[1] = {0.5};
        double lambda = 0.5;
        double tol = 0.0;
        double d[1] = {0.0};
        int in[1] = {0};
        int info = -1;

        dlagtf_(&n, a, &lambda, NULL, NULL, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "dlagtf singleton info");
        ASSERT_EQ_DBL(a[0], 0.0, 1.0e-12, "dlagtf singleton diagonal");
        ASSERT_EQ_INT(in[0], 1, "dlagtf singleton singular marker");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("dlagtf_ basic");
    test_dlagtf_no_pivot();
    test_dlagtf_pivot();
    test_dlagtf_singleton_singularity();
    print_test_summary("dlagtf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
