/* Deterministic tests for sgeqrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sgeqrf_basic(void) {
    TEST_SUITE("sgeqrf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sgeqrf_ rejects negative m");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "sgeqrf_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "sgeqrf_ rejects lda < m");
    }

    TEST_CASE("Rejects insufficient lwork");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = 0;
        float a[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float tau[2] = {0.0F, 0.0F};
        float work[1] = {0.0F};

        sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -7, "sgeqrf_ rejects short workspace");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        float a[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float tau[2] = {0.0F, 0.0F};
        float work[1] = {0.0F};

        sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgeqrf_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sgeqrf_ workspace query returns positive size");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
    int m = 0;
    int n = 0;
    float a[1] = {NAN};
    int lda = 1;
    float tau[1] = {-0.0F};
    float work[1] = {INFINITY};
    int lwork = 1;
    int info = -123;
    const float expected_a[1] = {NAN};
    const float expected_tau[1] = {-0.0F};
    const float expected_work[1] = {INFINITY};
    sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "sgeqrf_ info for m=0");
    ASSERT_TRUE(compare_float_array_ieee(a, expected_a, 1, 0.0F), "sgeqrf_ preserves A");
    ASSERT_TRUE(compare_float_array_ieee(tau, expected_tau, 1, 0.0F), "sgeqrf_ preserves tau");
    ASSERT_TRUE(compare_float_array_ieee(work, expected_work, 1, 0.0F), "sgeqrf_ preserves work");
    }

    TEST_CASE("Single column stores deterministic reflector");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        float a[2] = {0.0F, 1.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgeqrf_ accepts a simple 2x1 column");
        ASSERT_EQ_FLT(a[0], -1.0F, 1.0e-6F, "sgeqrf_ stores transformed diagonal");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0e-6F, "sgeqrf_ stores reflector tail");
        ASSERT_EQ_FLT(tau[0], 1.0F, 1.0e-6F, "sgeqrf_ returns reflector scalar");
    }
}

int main(void) {
    srand(42);
    test_sgeqrf_basic();
    print_test_summary("sgeqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
