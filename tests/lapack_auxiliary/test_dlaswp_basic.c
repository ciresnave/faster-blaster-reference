#include "../test_common.h"
#include <stdio.h>

extern void dlaswp_(const int *n, double *A, const int *lda, const int *k1, const int *k2, const int *ipiv,
                    const int *incx);

static void assert_dlaswp_matrix(const double *actual, const double *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_DBL(actual[index], expected[index], 1.0e-12, message);
    }
}

static void assert_dlaswp_ipiv(const int *actual, const int *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_dlaswp_forward_subset(void) {
    TEST_CASE("Forward pivots swap selected rows and preserve padding");
    {
        int n = 3;
        int lda = 5;
        int k1 = 2;
        int k2 = 3;
        int incx = 1;
        double a[15] = {1.0, 2.0, 3.0, 4.0, 101.0, 5.0, 6.0, 7.0, 8.0, 102.0, 9.0, 10.0, 11.0, 12.0, 103.0};
        int ipiv[3] = {1, 4, 3};
        const double expected[15] = {1.0, 4.0,   3.0, 2.0,  101.0, 5.0,  8.0,  7.0,
                                     6.0, 102.0, 9.0, 12.0, 11.0,  10.0, 103.0};
        const int expected_ipiv[3] = {1, 4, 3};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_dlaswp_matrix(a, expected, 15, "dlaswp_ forward");
        assert_dlaswp_ipiv(ipiv, expected_ipiv, 3, "dlaswp_ forward ipiv");
    }
}

static void test_dlaswp_reverse_nonunit_incx(void) {
    TEST_CASE("Negative non-unit INCX applies pivots in reverse order");
    {
        int n = 2;
        int lda = 4;
        int k1 = 1;
        int k2 = 2;
        int incx = -2;
        double a[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        int ipiv[3] = {3, 1, 4};
        const double expected[8] = {3.0, 4.0, 1.0, 2.0, 7.0, 8.0, 5.0, 6.0};
        const int expected_ipiv[3] = {3, 1, 4};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_dlaswp_matrix(a, expected, 8, "dlaswp_ reverse");
        assert_dlaswp_ipiv(ipiv, expected_ipiv, 3, "dlaswp_ reverse ipiv");
    }
}

static void test_dlaswp_incx_zero(void) {
    TEST_CASE("INCX equals zero leaves matrix unchanged");
    {
        int n = 2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 0;
        double a[6] = {1.0, 2.0, 101.0, 3.0, 4.0, 102.0};
        int ipiv[2] = {2, 1};
        const double expected[6] = {1.0, 2.0, 101.0, 3.0, 4.0, 102.0};
        const int expected_ipiv[2] = {2, 1};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_dlaswp_matrix(a, expected, 6, "dlaswp_ incx zero");
        assert_dlaswp_ipiv(ipiv, expected_ipiv, 2, "dlaswp_ incx zero ipiv");
    }
}

static void test_dlaswp_n_zero(void) {
    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int lda = 1;
        int k1 = 1;
        int k2 = 1;
        int incx = 1;
        double a[1] = {9.0};
        int ipiv[1] = {1};
        const double expected[1] = {9.0};
        const int expected_ipiv[1] = {1};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_dlaswp_matrix(a, expected, 1, "dlaswp_ n zero");
        assert_dlaswp_ipiv(ipiv, expected_ipiv, 1, "dlaswp_ n zero ipiv");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("dlaswp_ basic");
    test_dlaswp_forward_subset();
    test_dlaswp_reverse_nonunit_incx();
    test_dlaswp_incx_zero();
    test_dlaswp_n_zero();
    print_test_summary("dlaswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
