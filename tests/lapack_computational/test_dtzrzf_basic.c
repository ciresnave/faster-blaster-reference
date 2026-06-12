/* Deterministic tests for dtzrzf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dtzrzf_basic(void) {
    TEST_SUITE("dtzrzf_ basic");

    TEST_CASE("Reports workspace size during query without modifying inputs");
    {
        int m = 2;
        int n = 4;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        double a[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        double tau[2] = {-1.0, -2.0};
        double work[1] = {-3.0};
        const double expected_a[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        const double expected_tau[2] = {-1.0, -2.0};

        dtzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dtzrzf_ query returns success");
        ASSERT_EQ_DBL(work[0], 2.0, 0.0, "dtzrzf_ query reports minimum workspace");
        ASSERT_TRUE(compare_double_array(a, expected_a, 8, 0.0), "dtzrzf_ query preserves A");
        ASSERT_TRUE(compare_double_array(tau, expected_tau, 2, 0.0), "dtzrzf_ query preserves tau");
    }

    TEST_CASE("Reduces a 1x2 real row to triangular form");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        double a[2] = {3.0, 4.0};
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dtzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dtzrzf_ returns success");
        ASSERT_EQ_DBL(a[0], -5.0, 1.0e-12, "dtzrzf_ stores the R entry");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0e-12, "dtzrzf_ stores the reflector tail");
        ASSERT_EQ_DBL(tau[0], 1.6, 1.0e-12, "dtzrzf_ stores tau");
    }

    TEST_CASE("Leaves a row unchanged when the trailing block is already zero");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        double a[2] = {3.0, 0.0};
        double tau[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dtzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dtzrzf_ returns success for a zero tail");
        ASSERT_EQ_DBL(a[0], 3.0, 0.0, "dtzrzf_ preserves the diagonal entry");
        ASSERT_EQ_DBL(a[1], 0.0, 0.0, "dtzrzf_ preserves the zero tail");
        ASSERT_EQ_DBL(tau[0], 0.0, 0.0, "dtzrzf_ sets tau to zero when no reflector is needed");
    }

    TEST_CASE("Leaves a square matrix unchanged and zeros tau");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double tau[2] = {-1.0, -2.0};
        double work[2] = {0.0, 0.0};
        const double expected_a[4] = {1.0, 2.0, 3.0, 4.0};

        dtzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dtzrzf_ square case returns success");
        ASSERT_TRUE(compare_double_array(a, expected_a, 4, 0.0), "dtzrzf_ square case preserves A");
        ASSERT_EQ_DBL(tau[0], 0.0, 0.0, "dtzrzf_ square case zeros first tau");
        ASSERT_EQ_DBL(tau[1], 0.0, 0.0, "dtzrzf_ square case zeros second tau");
    }
}

int main(void) {
    srand(42);
    test_dtzrzf_basic();
    print_test_summary("dtzrzf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
