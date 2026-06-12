/* Test for zgrow_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zgrow_(const int *n, const double *a, const int *lda, const double *afb, const int *ldafb, const int *ipiv,
                   double *grow);

static void test_zgrow_basic(void) {
    TEST_SUITE("zgrow_ basic");

    TEST_CASE("computes the ratio of original to factored max complex magnitudes");
    {
        int n = 2;
        int lda = 2;
        int ldafb = 2;
        int ipiv = 0;
        double a[8] = {9.0, 12.0, 1.0, 0.0, 13.0, 0.0, 3.0, 4.0};
        double afb[8] = {12.0, 16.0, 2.0, 0.0, 14.0, 0.0, 6.0, 8.0};
        const double expected_a[8] = {9.0, 12.0, 1.0, 0.0, 13.0, 0.0, 3.0, 4.0};
        const double expected_afb[8] = {12.0, 16.0, 2.0, 0.0, 14.0, 0.0, 6.0, 8.0};
        double grow = 0.0;

        zgrow_(&n, a, &lda, afb, &ldafb, &ipiv, &grow);

        ASSERT_EQ_DBL(grow, 0.75, 1.0e-12, "complex-magnitude growth ratio");
        ASSERT_TRUE(compare_double_array(a, expected_a, 8, 0.0), "input A unchanged");
        ASSERT_TRUE(compare_double_array(afb, expected_afb, 8, 0.0), "input AFB unchanged");
    }

    TEST_CASE("uses only the active n-by-n window with padded leading dimensions");
    {
        int n = 2;
        int lda = 3;
        int ldafb = 3;
        int ipiv = 17;
        double a[12] = {9.0, 12.0, 1.0, 0.0, 700.0, 700.0, 4.0, 3.0, 13.0, 0.0, 600.0, 600.0};
        double afb[12] = {18.0, 24.0, 2.0, 0.0, 500.0, 500.0, 8.0, 6.0, 26.0, 0.0, 400.0, 400.0};
        const double expected_a[12] = {9.0, 12.0, 1.0, 0.0, 700.0, 700.0, 4.0, 3.0, 13.0, 0.0, 600.0, 600.0};
        const double expected_afb[12] = {18.0, 24.0, 2.0, 0.0, 500.0, 500.0, 8.0, 6.0, 26.0, 0.0, 400.0, 400.0};
        double grow = 0.0;

        zgrow_(&n, a, &lda, afb, &ldafb, &ipiv, &grow);

        ASSERT_EQ_DBL(grow, 0.5, 1.0e-12, "padded-window growth ratio");
        ASSERT_TRUE(compare_double_array(a, expected_a, 12, 0.0), "padded A unchanged");
        ASSERT_TRUE(compare_double_array(afb, expected_afb, 12, 0.0), "padded AFB unchanged");
    }

    TEST_CASE("negative n leaves the output unchanged");
    {
        int n = -1;
        int lda = 1;
        int ldafb = 1;
        int ipiv = 0;
        double a[2] = {1.0, 0.0};
        double afb[2] = {0.0, 0.0};
        double grow = 7.0;

        zgrow_(&n, a, &lda, afb, &ldafb, &ipiv, &grow);

        ASSERT_EQ_DBL(grow, 7.0, 0.0, "negative n preserves grow");
    }

    TEST_CASE("zero n returns one without dereferencing inputs");
    {
        int n = 0;
        int lda = 4;
        int ldafb = 5;
        int ipiv = 0;
        double grow = 0.0;

        zgrow_(&n, NULL, &lda, NULL, &ldafb, &ipiv, &grow);

        ASSERT_EQ_DBL(grow, 1.0, 0.0, "zero n quick return");
    }

    TEST_CASE("zero factored max returns one");
    {
        int n = 2;
        int lda = 2;
        int ldafb = 2;
        int ipiv = 0;
        double a[8] = {9.0, 12.0, 1.0, 0.0, 13.0, 0.0, 3.0, 4.0};
        double afb[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        const double expected_a[8] = {9.0, 12.0, 1.0, 0.0, 13.0, 0.0, 3.0, 4.0};
        const double expected_afb[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double grow = 0.0;

        zgrow_(&n, a, &lda, afb, &ldafb, &ipiv, &grow);

        ASSERT_EQ_DBL(grow, 1.0, 0.0, "zero factored max");
        ASSERT_TRUE(compare_double_array(a, expected_a, 8, 0.0), "zero-factored A unchanged");
        ASSERT_TRUE(compare_double_array(afb, expected_afb, 8, 0.0), "zero-factored AFB unchanged");
    }
}

int main(void) {
    srand(42);
    test_zgrow_basic();
    print_test_summary("zgrow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
