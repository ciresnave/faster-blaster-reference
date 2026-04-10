/* Deterministic tests for sorgl2_. */
#include "../test_common.h"

extern void sorgl2_(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info);

static void test_sorgl2_basic(void) {
    TEST_SUITE("sorgl2_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        float a[2] = {0.0F, 0.0F};
        int lda = 2;
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        sorgl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "sorgl2_ rejects n < m");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        float a[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        int lda = 2;
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        sorgl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sorgl2_ accepts k=0");
        ASSERT_EQ_FLT(a[0], 1.0F, 1.0e-6F, "sorgl2_ writes identity (0,0)");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-6F, "sorgl2_ writes identity (1,0)");
        ASSERT_EQ_FLT(a[2], 0.0F, 1.0e-6F, "sorgl2_ writes identity (0,1)");
        ASSERT_EQ_FLT(a[3], 1.0F, 1.0e-6F, "sorgl2_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector flips first row sign");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        float a[2] = {9.0F, 0.0F};
        int lda = 1;
        float tau[1] = {2.0F};
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        sorgl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sorgl2_ builds Q from a reflector");
        ASSERT_EQ_FLT(a[0], -1.0F, 1.0e-6F, "sorgl2_ applies reflector to first entry");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-6F, "sorgl2_ keeps orthogonal tail zero");
    }
}

int main(void) {
    srand(42);
    test_sorgl2_basic();
    print_test_summary("sorgl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
