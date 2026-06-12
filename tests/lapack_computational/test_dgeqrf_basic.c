/* Deterministic tests for dgeqrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dgeqrf_basic(void) {
    TEST_SUITE("dgeqrf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "dgeqrf_ rejects negative m");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dgeqrf_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double a[2] = {0.0, 0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "dgeqrf_ rejects lda < m");
    }

    TEST_CASE("Rejects insufficient lwork");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = 0;
        double a[4] = {0.0, 0.0, 0.0, 0.0};
        double tau[2] = {0.0, 0.0};
        double work[1] = {0.0};

        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -7, "dgeqrf_ rejects short workspace");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        double a[4] = {0.0, 0.0, 0.0, 0.0};
        double tau[2] = {0.0, 0.0};
        double work[1] = {0.0};

        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgeqrf_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dgeqrf_ workspace query returns positive size");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
        int m = 0;
        int n = 0;
        double a[1] = {NAN};
        int lda = 1;
        double tau[1] = {-0.0};
        double work[1] = {INFINITY};
        int lwork = 1;
        int info = -123;
        const double expected_a[1] = {NAN};
        const double expected_tau[1] = {-0.0};
        const double expected_work[1] = {INFINITY};
        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dgeqrf_ info for m=0");
        ASSERT_TRUE(compare_double_array_ieee(a, expected_a, 1, 0.0), "dgeqrf_ preserves A");
        ASSERT_TRUE(compare_double_array_ieee(tau, expected_tau, 1, 0.0), "dgeqrf_ preserves tau");
        ASSERT_TRUE(compare_double_array_ieee(work, expected_work, 1, 0.0), "dgeqrf_ preserves work");
    }

    TEST_CASE("Single column stores deterministic reflector");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        double a[2] = {0.0, 1.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgeqrf_ accepts a simple 2x1 column");
        ASSERT_EQ_DBL(a[0], -1.0, 1.0e-12, "dgeqrf_ stores transformed diagonal");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0e-12, "dgeqrf_ stores reflector tail");
        ASSERT_EQ_DBL(tau[0], 1.0, 1.0e-12, "dgeqrf_ returns reflector scalar");
    }
}

int main(void) {
    srand(42);
    test_dgeqrf_basic();
    print_test_summary("dgeqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
