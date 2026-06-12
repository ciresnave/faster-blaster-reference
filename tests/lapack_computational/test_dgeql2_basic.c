/* Deterministic tests for dgeql2_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dgeql2_basic(void) {
    TEST_SUITE("dgeql2_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};

        dgeql2_(&m, &n, a, &lda, tau, NULL, &info);
        ASSERT_EQ_INT(info, -1, "dgeql2_ rejects negative m");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};

        dgeql2_(&m, &n, a, &lda, tau, NULL, &info);
        ASSERT_EQ_INT(info, -2, "dgeql2_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int info = 0;
        double a[2] = {0.0, 0.0};
        double tau[1] = {0.0};

        dgeql2_(&m, &n, a, &lda, tau, NULL, &info);
        ASSERT_EQ_INT(info, -4, "dgeql2_ rejects lda < m");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
        int m = 0;
        int n = 2;
        int lda = 1;
        double A[1] = {NAN};
        double tau[1] = {-0.0};
        double work[1] = {INFINITY};
        int info = -123;
        const double expected_A[1] = {NAN};
        const double expected_tau[1] = {-0.0};
        const double expected_work[1] = {INFINITY};

        dgeql2_(&m, &n, A, &lda, tau, work, &info);

        ASSERT_TRUE(info == 0, "dgeql2_ info for m=0");
        ASSERT_TRUE(compare_double_array_ieee(A, expected_A, 1, 0.0), "dgeql2_ preserves A");
        ASSERT_TRUE(compare_double_array_ieee(tau, expected_tau, 1, 0.0), "dgeql2_ preserves tau");
        ASSERT_TRUE(compare_double_array_ieee(work, expected_work, 1, 0.0), "dgeql2_ preserves work");
    }

    TEST_CASE("Single column stores a deterministic reflector");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int info = -1;
        double a[2] = {1.0, 0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeql2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dgeql2_ accepts a simple 2x1 column");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0e-12, "dgeql2_ stores reflector tail");
        ASSERT_EQ_DBL(a[1], -1.0, 1.0e-12, "dgeql2_ stores transformed diagonal");
        ASSERT_EQ_DBL(tau[0], 1.0, 1.0e-12, "dgeql2_ returns reflector scalar");
    }
}

int main(void) {
    srand(42);
    test_dgeql2_basic();
    print_test_summary("dgeql2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
