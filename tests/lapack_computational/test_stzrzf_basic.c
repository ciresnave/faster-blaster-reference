/* Deterministic tests for stzrzf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_stzrzf_basic(void) {
    TEST_SUITE("stzrzf_ basic");

    TEST_CASE("Reports workspace size during query without modifying inputs");
    {
        int m = 2;
        int n = 4;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        float a[8] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
        float tau[2] = {-1.0F, -2.0F};
        float work[1] = {-3.0F};
        const float expected_a[8] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
        const float expected_tau[2] = {-1.0F, -2.0F};

        stzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "stzrzf_ query returns success");
        ASSERT_EQ_FLT(work[0], 2.0F, 0.0F, "stzrzf_ query reports minimum workspace");
        ASSERT_TRUE(compare_float_array(a, expected_a, 8, 0.0F), "stzrzf_ query preserves A");
        ASSERT_TRUE(compare_float_array(tau, expected_tau, 2, 0.0F), "stzrzf_ query preserves tau");
    }

    TEST_CASE("Reduces a 1x2 real row to triangular form");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        float a[2] = {3.0F, 4.0F};
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        stzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "stzrzf_ returns success");
        ASSERT_EQ_FLT(a[0], -5.0F, 1.0e-5F, "stzrzf_ stores the R entry");
        ASSERT_EQ_FLT(a[1], 0.5F, 1.0e-5F, "stzrzf_ stores the reflector tail");
        ASSERT_EQ_FLT(tau[0], 1.6F, 1.0e-5F, "stzrzf_ stores tau");
    }

    TEST_CASE("Leaves a row unchanged when the trailing block is already zero");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        float a[2] = {3.0F, 0.0F};
        float tau[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        stzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "stzrzf_ returns success for a zero tail");
        ASSERT_EQ_FLT(a[0], 3.0F, 0.0F, "stzrzf_ preserves the diagonal entry");
        ASSERT_EQ_FLT(a[1], 0.0F, 0.0F, "stzrzf_ preserves the zero tail");
        ASSERT_EQ_FLT(tau[0], 0.0F, 0.0F, "stzrzf_ sets tau to zero when no reflector is needed");
    }

    TEST_CASE("Leaves a square matrix unchanged and zeros tau");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float tau[2] = {-1.0F, -2.0F};
        float work[2] = {0.0F, 0.0F};
        const float expected_a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        stzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "stzrzf_ square case returns success");
        ASSERT_TRUE(compare_float_array(a, expected_a, 4, 0.0F), "stzrzf_ square case preserves A");
        ASSERT_EQ_FLT(tau[0], 0.0F, 0.0F, "stzrzf_ square case zeros first tau");
        ASSERT_EQ_FLT(tau[1], 0.0F, 0.0F, "stzrzf_ square case zeros second tau");
    }
}

int main(void) {
    srand(42);
    test_stzrzf_basic();
    print_test_summary("stzrzf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
