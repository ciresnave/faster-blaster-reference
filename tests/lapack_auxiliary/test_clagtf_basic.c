#include "../test_common.h"

extern void clagtf_(int *n, float _Complex *a, float _Complex *lambda, float _Complex *b, float _Complex *c, float _Complex *tol, float _Complex *d, int *in, int *info);

static void test_clagtf_complex_no_pivot(void) {
    TEST_CASE("Complex no-pivot factorization applies lambda shift");
    {
        int n = 2;
        float _Complex a[2] = {(4.0F + (1.0F * _Complex_I)), (5.0F + (1.0F * _Complex_I))};
        float _Complex lambda = (1.0F + (1.0F * _Complex_I));
        float _Complex b[1] = {(2.0F + (1.0F * _Complex_I))};
        float _Complex c[1] = {(1.0F + (0.0F * _Complex_I))};
        float _Complex tol = (0.0F + (0.0F * _Complex_I));
        float _Complex d[1] = {(99.0F + (0.0F * _Complex_I))};
        int in[2] = {-1, -1};
        int info = -1;

        clagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "clagtf info");
        ASSERT_EQ_FLT(crealf(a[0]), 3.0F, 1.0e-5F, "clagtf u11 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "clagtf u11 imag");
        ASSERT_EQ_FLT(crealf(a[1]), 10.0F / 3.0F, 1.0e-5F, "clagtf u22 real");
        ASSERT_EQ_FLT(cimagf(a[1]), -1.0F / 3.0F, 1.0e-5F, "clagtf u22 imag");
        ASSERT_EQ_FLT(crealf(c[0]), 1.0F / 3.0F, 1.0e-5F, "clagtf c0 real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "clagtf c0 imag");
        ASSERT_EQ_INT(in[0], 0, "clagtf pivot flag");
        ASSERT_EQ_INT(in[1], 0, "clagtf singular flag");
    }
}

static void test_clagtf_pivot(void) {
    TEST_CASE("Complex pivot path stores second superdiagonal and row interchange flag");
    {
        int n = 3;
        float _Complex a[3] = {1.0F + (0.0F * _Complex_I), 4.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        float _Complex lambda = 0.0F + (0.0F * _Complex_I);
        float _Complex b[2] = {2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I)};
        float _Complex c[2] = {4.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float _Complex tol = 0.0F + (0.0F * _Complex_I);
        float _Complex d[1] = {0.0F + (0.0F * _Complex_I)};
        int in[3] = {0, 0, 0};
        int info = -1;

        clagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "clagtf pivot info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "clagtf pivot u11");
        ASSERT_EQ_FLT(crealf(a[1]), 1.0F, 1.0e-5F, "clagtf pivot u22");
        ASSERT_EQ_FLT(crealf(a[2]), 5.75F, 1.0e-5F, "clagtf pivot u33");
        ASSERT_EQ_FLT(crealf(d[0]), 3.0F, 1.0e-5F, "clagtf pivot d0");
        ASSERT_EQ_INT(in[0], 1, "clagtf pivot interchange");
        ASSERT_EQ_INT(in[2], 0, "clagtf singular marker");
    }
}

static void test_clagtf_singleton_singularity(void) {
    TEST_CASE("Single complex entry shifted to zero marks near-singular location");
    {
        int n = 1;
        float _Complex a[1] = {(1.0F + (2.0F * _Complex_I))};
        float _Complex lambda = (1.0F + (2.0F * _Complex_I));
        float _Complex tol = 0.0F + (0.0F * _Complex_I);
        float _Complex d[1] = {0.0F + (0.0F * _Complex_I)};
        int in[1] = {0};
        int info = -1;

        clagtf_(&n, a, &lambda, NULL, NULL, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "clagtf singleton info");
        ASSERT_EQ_FLT(crealf(a[0]), 0.0F, 1.0e-5F, "clagtf singleton real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "clagtf singleton imag");
        ASSERT_EQ_INT(in[0], 1, "clagtf singleton singular marker");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("clagtf_ basic");
    test_clagtf_complex_no_pivot();
    test_clagtf_pivot();
    test_clagtf_singleton_singularity();
    print_test_summary("clagtf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
