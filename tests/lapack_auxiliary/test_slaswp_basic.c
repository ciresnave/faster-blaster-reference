#include "../test_common.h"
#include <stdio.h>

extern void slaswp_(const int *n, float *A, const int *lda, const int *k1, const int *k2, const int *ipiv,
                    const int *incx);

static void assert_slaswp_matrix(const float *actual, const float *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_FLT(actual[index], expected[index], 1.0e-6F, message);
    }
}

static void assert_slaswp_ipiv(const int *actual, const int *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_slaswp_forward_subset(void) {
    TEST_CASE("Forward pivots swap selected rows and preserve padding");
    {
        int n = 3;
        int lda = 5;
        int k1 = 2;
        int k2 = 3;
        int incx = 1;
        float a[15] = {1.0F, 2.0F,   3.0F, 4.0F,  101.0F, 5.0F,  6.0F,  7.0F,
                       8.0F, 102.0F, 9.0F, 10.0F, 11.0F,  12.0F, 103.0F};
        int ipiv[3] = {1, 4, 3};
        const float expected[15] = {1.0F, 4.0F,   3.0F, 2.0F,  101.0F, 5.0F,  8.0F,  7.0F,
                                    6.0F, 102.0F, 9.0F, 12.0F, 11.0F,  10.0F, 103.0F};
        const int expected_ipiv[3] = {1, 4, 3};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_slaswp_matrix(a, expected, 15, "slaswp_ forward");
        assert_slaswp_ipiv(ipiv, expected_ipiv, 3, "slaswp_ forward ipiv");
    }
}

static void test_slaswp_reverse_nonunit_incx(void) {
    TEST_CASE("Negative non-unit INCX applies pivots in reverse order");
    {
        int n = 2;
        int lda = 4;
        int k1 = 1;
        int k2 = 2;
        int incx = -2;
        float a[8] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
        int ipiv[3] = {3, 1, 4};
        const float expected[8] = {3.0F, 4.0F, 1.0F, 2.0F, 7.0F, 8.0F, 5.0F, 6.0F};
        const int expected_ipiv[3] = {3, 1, 4};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_slaswp_matrix(a, expected, 8, "slaswp_ reverse");
        assert_slaswp_ipiv(ipiv, expected_ipiv, 3, "slaswp_ reverse ipiv");
    }
}

static void test_slaswp_incx_zero(void) {
    TEST_CASE("INCX equals zero leaves matrix unchanged");
    {
        int n = 2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 0;
        float a[6] = {1.0F, 2.0F, 101.0F, 3.0F, 4.0F, 102.0F};
        int ipiv[2] = {2, 1};
        const float expected[6] = {1.0F, 2.0F, 101.0F, 3.0F, 4.0F, 102.0F};
        const int expected_ipiv[2] = {2, 1};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_slaswp_matrix(a, expected, 6, "slaswp_ incx zero");
        assert_slaswp_ipiv(ipiv, expected_ipiv, 2, "slaswp_ incx zero ipiv");
    }
}

static void test_slaswp_n_zero(void) {
    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int lda = 1;
        int k1 = 1;
        int k2 = 1;
        int incx = 1;
        float a[1] = {9.0F};
        int ipiv[1] = {1};
        const float expected[1] = {9.0F};
        const int expected_ipiv[1] = {1};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_slaswp_matrix(a, expected, 1, "slaswp_ n zero");
        assert_slaswp_ipiv(ipiv, expected_ipiv, 1, "slaswp_ n zero ipiv");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("slaswp_ basic");
    test_slaswp_forward_subset();
    test_slaswp_reverse_nonunit_incx();
    test_slaswp_incx_zero();
    test_slaswp_n_zero();
    print_test_summary("slaswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
