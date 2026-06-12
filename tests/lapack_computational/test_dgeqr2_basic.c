/* Deterministic tests for dgeqr2_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dgeqr2_basic(void) {
    TEST_SUITE("dgeqr2_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -1, "dgeqr2_ rejects negative m");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "dgeqr2_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than max(1,m)");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int info = 0;
        double a[2] = {0.0, 0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -4, "dgeqr2_ rejects lda < max(1,m)");
    }

    TEST_CASE("Quick return preserves guards");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        int info = -123;
        double a[1] = {NAN};
        double tau[1] = {-0.0};
        double work[1] = {INFINITY};
        const double expected_a[1] = {NAN};
        const double expected_tau[1] = {-0.0};
        const double expected_work[1] = {INFINITY};

        dgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dgeqr2_ quick return succeeds");
        ASSERT_TRUE(compare_double_array_ieee(a, expected_a, 1, 0.0), "dgeqr2_ preserves A on quick return");
        ASSERT_TRUE(compare_double_array_ieee(tau, expected_tau, 1, 0.0), "dgeqr2_ preserves tau on quick return");
        ASSERT_TRUE(compare_double_array_ieee(work, expected_work, 1, 0.0), "dgeqr2_ preserves work on quick return");
    }

    TEST_CASE("Stores Householder scalar in tau");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int info = -1;
        double a[2] = {3.0, 4.0};
        double tau[1] = {0.0};
        double work[1] = {123.0};

        dgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dgeqr2_ factors a 2x1 column");
        ASSERT_EQ_DBL(a[0], -5.0, 1.0e-12, "dgeqr2_ stores reflector beta in A(1,1)");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0e-12, "dgeqr2_ stores reflector tail below diagonal");
        ASSERT_EQ_DBL(tau[0], 1.6, 1.0e-12, "dgeqr2_ stores tau output");
        ASSERT_EQ_DBL(work[0], 123.0, 0.0, "dgeqr2_ does not overwrite work scratch");
    }
}

int main(void) {
    test_dgeqr2_basic();
    print_test_summary("dgeqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
