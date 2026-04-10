/* Deterministic tests for dorgl2_. */
#include "../test_common.h"

extern void dorgl2_(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);

static void test_dorgl2_basic(void) {
    TEST_SUITE("dorgl2_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        double a[2] = {0.0, 0.0};
        int lda = 2;
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int info = -1;

        dorgl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "dorgl2_ rejects n < m");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        double a[4] = {5.0, 6.0, 7.0, 8.0};
        int lda = 2;
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int info = -1;

        dorgl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dorgl2_ accepts k=0");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0e-12, "dorgl2_ writes identity (0,0)");
        ASSERT_EQ_DBL(a[1], 0.0, 1.0e-12, "dorgl2_ writes identity (1,0)");
        ASSERT_EQ_DBL(a[2], 0.0, 1.0e-12, "dorgl2_ writes identity (0,1)");
        ASSERT_EQ_DBL(a[3], 1.0, 1.0e-12, "dorgl2_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector flips first row sign");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        double a[2] = {9.0, 0.0};
        int lda = 1;
        double tau[1] = {2.0};
        double work[2] = {0.0, 0.0};
        int info = -1;

        dorgl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dorgl2_ builds Q from a reflector");
        ASSERT_EQ_DBL(a[0], -1.0, 1.0e-12, "dorgl2_ applies reflector to first entry");
        ASSERT_EQ_DBL(a[1], 0.0, 1.0e-12, "dorgl2_ keeps orthogonal tail zero");
    }
}

int main(void) {
    srand(42);
    test_dorgl2_basic();
    print_test_summary("dorgl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
