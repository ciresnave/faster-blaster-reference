/* Test for cgrow_ */
#include "../test_common.h"
#include <stdlib.h>

extern void cgrow_(const int *n, const float *a, const int *lda, const float *afb, const int *ldafb, const int *ipiv,
                   float *grow);

static void test_cgrow_basic(void) {
    TEST_SUITE("cgrow_ basic");

    TEST_CASE("computes the ratio of original to factored max complex magnitudes");
    {
        int n = 2;
        int lda = 2;
        int ldafb = 2;
        int ipiv = 0;
        float a[8] = {9.0F, 12.0F, 1.0F, 0.0F, 13.0F, 0.0F, 3.0F, 4.0F};
        float afb[8] = {12.0F, 16.0F, 2.0F, 0.0F, 14.0F, 0.0F, 6.0F, 8.0F};
        const float expected_a[8] = {9.0F, 12.0F, 1.0F, 0.0F, 13.0F, 0.0F, 3.0F, 4.0F};
        const float expected_afb[8] = {12.0F, 16.0F, 2.0F, 0.0F, 14.0F, 0.0F, 6.0F, 8.0F};
        float grow = 0.0F;

        cgrow_(&n, a, &lda, afb, &ldafb, &ipiv, &grow);

        ASSERT_EQ_FLT(grow, 0.75F, 1.0e-6F, "complex-magnitude growth ratio");
        ASSERT_TRUE(compare_float_array(a, expected_a, 8, 0.0F), "input A unchanged");
        ASSERT_TRUE(compare_float_array(afb, expected_afb, 8, 0.0F), "input AFB unchanged");
    }

    TEST_CASE("uses only the active n-by-n window with padded leading dimensions");
    {
        int n = 2;
        int lda = 3;
        int ldafb = 3;
        int ipiv = 17;
        float a[12] = {9.0F, 12.0F, 1.0F, 0.0F, 700.0F, 700.0F, 4.0F, 3.0F, 13.0F, 0.0F, 600.0F, 600.0F};
        float afb[12] = {18.0F, 24.0F, 2.0F, 0.0F, 500.0F, 500.0F, 8.0F, 6.0F, 26.0F, 0.0F, 400.0F, 400.0F};
        const float expected_a[12] = {9.0F, 12.0F, 1.0F, 0.0F, 700.0F, 700.0F, 4.0F, 3.0F, 13.0F, 0.0F, 600.0F, 600.0F};
        const float expected_afb[12] = {18.0F, 24.0F, 2.0F,  0.0F, 500.0F, 500.0F,
                                        8.0F,  6.0F,  26.0F, 0.0F, 400.0F, 400.0F};
        float grow = 0.0F;

        cgrow_(&n, a, &lda, afb, &ldafb, &ipiv, &grow);

        ASSERT_EQ_FLT(grow, 0.5F, 1.0e-6F, "padded-window growth ratio");
        ASSERT_TRUE(compare_float_array(a, expected_a, 12, 0.0F), "padded A unchanged");
        ASSERT_TRUE(compare_float_array(afb, expected_afb, 12, 0.0F), "padded AFB unchanged");
    }

    TEST_CASE("negative n leaves the output unchanged");
    {
        int n = -1;
        int lda = 1;
        int ldafb = 1;
        int ipiv = 0;
        float a[2] = {1.0F, 0.0F};
        float afb[2] = {0.0F, 0.0F};
        float grow = 7.0F;

        cgrow_(&n, a, &lda, afb, &ldafb, &ipiv, &grow);

        ASSERT_EQ_FLT(grow, 7.0F, 0.0F, "negative n preserves grow");
    }

    TEST_CASE("zero n returns one without dereferencing inputs");
    {
        int n = 0;
        int lda = 4;
        int ldafb = 5;
        int ipiv = 0;
        float grow = 0.0F;

        cgrow_(&n, NULL, &lda, NULL, &ldafb, &ipiv, &grow);

        ASSERT_EQ_FLT(grow, 1.0F, 0.0F, "zero n quick return");
    }

    TEST_CASE("zero factored max returns one");
    {
        int n = 2;
        int lda = 2;
        int ldafb = 2;
        int ipiv = 0;
        float a[8] = {9.0F, 12.0F, 1.0F, 0.0F, 13.0F, 0.0F, 3.0F, 4.0F};
        float afb[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        const float expected_a[8] = {9.0F, 12.0F, 1.0F, 0.0F, 13.0F, 0.0F, 3.0F, 4.0F};
        const float expected_afb[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float grow = 0.0F;

        cgrow_(&n, a, &lda, afb, &ldafb, &ipiv, &grow);

        ASSERT_EQ_FLT(grow, 1.0F, 0.0F, "zero factored max");
        ASSERT_TRUE(compare_float_array(a, expected_a, 8, 0.0F), "zero-factored A unchanged");
        ASSERT_TRUE(compare_float_array(afb, expected_afb, 8, 0.0F), "zero-factored AFB unchanged");
    }
}

int main(void) {
    srand(42);
    test_cgrow_basic();
    print_test_summary("cgrow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
