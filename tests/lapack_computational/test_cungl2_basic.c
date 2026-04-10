/* Deterministic tests for cungl2_. */
#include "../test_common.h"

extern void cungl2_(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);

static void test_cungl2_basic(void) {
    TEST_SUITE("cungl2_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        float _Complex a[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int lda = 2;
        float _Complex tau[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex work[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int info = -1;

        cungl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "cungl2_ rejects n < m");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        float _Complex a[4] = {(5.0F + (0.0F * _Complex_I)), (6.0F + (0.0F * _Complex_I)), (7.0F + (0.0F * _Complex_I)),
                               (8.0F + (0.0F * _Complex_I))};
        int lda = 2;
        float _Complex tau[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex work[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int info = -1;

        cungl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "cungl2_ accepts k=0");
        ASSERT_EQ_FLT(crealf(a[0]), 1.0F, 1.0e-6F, "cungl2_ writes identity (0,0)");
        ASSERT_EQ_FLT(crealf(a[1]), 0.0F, 1.0e-6F, "cungl2_ writes identity (1,0)");
        ASSERT_EQ_FLT(crealf(a[2]), 0.0F, 1.0e-6F, "cungl2_ writes identity (0,1)");
        ASSERT_EQ_FLT(crealf(a[3]), 1.0F, 1.0e-6F, "cungl2_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector flips first row sign");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        float _Complex a[2] = {(7.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int lda = 1;
        float _Complex tau[1] = {(2.0F + (0.0F * _Complex_I))};
        float _Complex work[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int info = -1;

        cungl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "cungl2_ builds a unitary row");
        ASSERT_EQ_FLT(crealf(a[0]), -1.0F, 1.0e-6F, "cungl2_ flips the first row entry");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "cungl2_ keeps the first row entry real");
        ASSERT_EQ_FLT(crealf(a[1]), 0.0F, 1.0e-6F, "cungl2_ keeps the tail zero");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 1.0e-6F, "cungl2_ keeps the tail imaginary part zero");
    }
}

int main(void) {
    srand(42);
    test_cungl2_basic();
    print_test_summary("cungl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
