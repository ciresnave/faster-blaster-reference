#include "../test_common.h"

extern void slagtf_(int *n, float *a, float *lambda, float *b, float *c, float *tol, float *d, int *in, int *info);

static void test_slagtf_no_pivot(void) {
    TEST_CASE("No-pivot factorization applies lambda shift and computes multipliers");
    {
        int n = 2;
        float a[2] = {4.0F, 5.0F};
        float lambda = 1.0F;
        float b[1] = {2.0F};
        float c[1] = {1.0F};
        float tol = 0.0F;
        float d[1] = {99.0F};
        int in[2] = {-1, -1};
        int info = -1;

        slagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "slagtf info");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "slagtf u11");
        ASSERT_EQ_FLT(a[1], 10.0F / 3.0F, 1.0e-6F, "slagtf u22");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-6F, "slagtf superdiag");
        ASSERT_EQ_FLT(c[0], 1.0F / 3.0F, 1.0e-6F, "slagtf multiplier");
        ASSERT_EQ_FLT(d[0], 99.0F, 1.0e-6F, "slagtf second superdiag untouched");
        ASSERT_EQ_INT(in[0], 0, "slagtf pivot flag");
        ASSERT_EQ_INT(in[1], 0, "slagtf singular flag");
    }
}

static void test_slagtf_pivot(void) {
    TEST_CASE("Pivot path stores second superdiagonal and row interchange flag");
    {
        int n = 3;
        float a[3] = {1.0F, 4.0F, 5.0F};
        float lambda = 0.0F;
        float b[2] = {2.0F, 3.0F};
        float c[2] = {4.0F, 1.0F};
        float tol = 0.0F;
        float d[1] = {0.0F};
        int in[3] = {0, 0, 0};
        int info = -1;

        slagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "slagtf pivot info");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-6F, "slagtf pivot u11");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0e-6F, "slagtf pivot u22");
        ASSERT_EQ_FLT(a[2], 5.75F, 1.0e-6F, "slagtf pivot u33");
        ASSERT_EQ_FLT(b[0], 4.0F, 1.0e-6F, "slagtf pivot b0");
        ASSERT_EQ_FLT(b[1], -0.75F, 1.0e-6F, "slagtf pivot b1");
        ASSERT_EQ_FLT(c[0], 0.25F, 1.0e-6F, "slagtf pivot c0");
        ASSERT_EQ_FLT(c[1], 1.0F, 1.0e-6F, "slagtf pivot c1");
        ASSERT_EQ_FLT(d[0], 3.0F, 1.0e-6F, "slagtf pivot d0");
        ASSERT_EQ_INT(in[0], 1, "slagtf pivot interchange");
        ASSERT_EQ_INT(in[1], 0, "slagtf later pivot flag");
        ASSERT_EQ_INT(in[2], 0, "slagtf singular marker");
    }
}

static void test_slagtf_singleton_singularity(void) {
    TEST_CASE("Single entry shifted to zero marks near-singular location");
    {
        int n = 1;
        float a[1] = {0.5F};
        float lambda = 0.5F;
        float tol = 0.0F;
        float d[1] = {0.0F};
        int in[1] = {0};
        int info = -1;

        slagtf_(&n, a, &lambda, NULL, NULL, &tol, d, in, &info);

        ASSERT_EQ_INT(info, 0, "slagtf singleton info");
        ASSERT_EQ_FLT(a[0], 0.0F, 1.0e-6F, "slagtf singleton diagonal");
        ASSERT_EQ_INT(in[0], 1, "slagtf singleton singular marker");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("slagtf_ basic");
    test_slagtf_no_pivot();
    test_slagtf_pivot();
    test_slagtf_singleton_singularity();
    print_test_summary("slagtf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
