/* Deterministic tests for sgeqr2_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sgeqr2_basic(void) {
    TEST_SUITE("sgeqr2_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int info = 0;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -1, "sgeqr2_ rejects negative m");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int info = 0;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "sgeqr2_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than max(1,m)");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -4, "sgeqr2_ rejects lda < max(1,m)");
    }

    TEST_CASE("Quick return preserves guards");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        int info = -123;
        float a[1] = {NAN};
        float tau[1] = {-0.0F};
        float work[1] = {INFINITY};
        const float expected_a[1] = {NAN};
        const float expected_tau[1] = {-0.0F};
        const float expected_work[1] = {INFINITY};

        sgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sgeqr2_ quick return succeeds");
        ASSERT_TRUE(compare_float_array_ieee(a, expected_a, 1, 0.0F), "sgeqr2_ preserves A on quick return");
        ASSERT_TRUE(compare_float_array_ieee(tau, expected_tau, 1, 0.0F), "sgeqr2_ preserves tau on quick return");
        ASSERT_TRUE(compare_float_array_ieee(work, expected_work, 1, 0.0F), "sgeqr2_ preserves work on quick return");
    }

    TEST_CASE("Stores Householder scalar in tau");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int info = -1;
        float a[2] = {3.0F, 4.0F};
        float tau[1] = {0.0F};
        float work[1] = {123.0F};

        sgeqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sgeqr2_ factors a 2x1 column");
        ASSERT_EQ_FLT(a[0], -5.0F, 1.0e-5F, "sgeqr2_ stores reflector beta in A(1,1)");
        ASSERT_EQ_FLT(a[1], 0.5F, 1.0e-5F, "sgeqr2_ stores reflector tail below diagonal");
        ASSERT_EQ_FLT(tau[0], 1.6F, 1.0e-5F, "sgeqr2_ stores tau output");
        ASSERT_EQ_FLT(work[0], 123.0F, 0.0F, "sgeqr2_ does not overwrite work scratch");
    }
}

int main(void) {
    test_sgeqr2_basic();
    print_test_summary("sgeqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
