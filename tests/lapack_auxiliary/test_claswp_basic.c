#include "../test_common.h"
#include <stdio.h>

extern void claswp_(int *n, float _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);

static void assert_claswp_matrix(const float _Complex *actual, const float _Complex *expected, int count,
                                 const char *label) {
    for (int index = 0; index < count; ++index) {
        char real_message[64];
        char imag_message[64];
        snprintf(real_message, sizeof(real_message), "%s[%d].real", label, index);
        snprintf(imag_message, sizeof(imag_message), "%s[%d].imag", label, index);
        ASSERT_EQ_FLT(crealf(actual[index]), crealf(expected[index]), 1.0e-6F, real_message);
        ASSERT_EQ_FLT(cimagf(actual[index]), cimagf(expected[index]), 1.0e-6F, imag_message);
    }
}

static void assert_claswp_ipiv(const int *actual, const int *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_claswp_forward_subset(void) {
    TEST_CASE("Forward pivots reorder complex rows and preserve padding");
    {
        int n = 3;
        int lda = 5;
        int k1 = 2;
        int k2 = 3;
        int incx = 1;
        float _Complex a[15] = {
            __builtin_complex(1.0F, 10.0F),     __builtin_complex(2.0F, 20.0F),     __builtin_complex(3.0F, 30.0F),
            __builtin_complex(4.0F, 40.0F),     __builtin_complex(101.0F, 1001.0F), __builtin_complex(5.0F, 50.0F),
            __builtin_complex(6.0F, 60.0F),     __builtin_complex(7.0F, 70.0F),     __builtin_complex(8.0F, 80.0F),
            __builtin_complex(102.0F, 1002.0F), __builtin_complex(9.0F, 90.0F),     __builtin_complex(10.0F, 100.0F),
            __builtin_complex(11.0F, 110.0F),   __builtin_complex(12.0F, 120.0F),   __builtin_complex(103.0F, 1003.0F)};
        int ipiv[3] = {1, 4, 3};
        const float _Complex expected[15] = {
            __builtin_complex(1.0F, 10.0F),     __builtin_complex(4.0F, 40.0F),     __builtin_complex(3.0F, 30.0F),
            __builtin_complex(2.0F, 20.0F),     __builtin_complex(101.0F, 1001.0F), __builtin_complex(5.0F, 50.0F),
            __builtin_complex(8.0F, 80.0F),     __builtin_complex(7.0F, 70.0F),     __builtin_complex(6.0F, 60.0F),
            __builtin_complex(102.0F, 1002.0F), __builtin_complex(9.0F, 90.0F),     __builtin_complex(12.0F, 120.0F),
            __builtin_complex(11.0F, 110.0F),   __builtin_complex(10.0F, 100.0F),   __builtin_complex(103.0F, 1003.0F)};
        const int expected_ipiv[3] = {1, 4, 3};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_claswp_matrix(a, expected, 15, "claswp_ forward");
        assert_claswp_ipiv(ipiv, expected_ipiv, 3, "claswp_ forward ipiv");
    }
}

static void test_claswp_reverse_nonunit_incx(void) {
    TEST_CASE("Negative non-unit INCX applies complex pivots in reverse order");
    {
        int n = 2;
        int lda = 4;
        int k1 = 1;
        int k2 = 2;
        int incx = -2;
        float _Complex a[8] = {__builtin_complex(1.0F, 10.0F), __builtin_complex(2.0F, 20.0F),
                               __builtin_complex(3.0F, 30.0F), __builtin_complex(4.0F, 40.0F),
                               __builtin_complex(5.0F, 50.0F), __builtin_complex(6.0F, 60.0F),
                               __builtin_complex(7.0F, 70.0F), __builtin_complex(8.0F, 80.0F)};
        int ipiv[3] = {3, 1, 4};
        const float _Complex expected[8] = {__builtin_complex(3.0F, 30.0F), __builtin_complex(4.0F, 40.0F),
                                            __builtin_complex(1.0F, 10.0F), __builtin_complex(2.0F, 20.0F),
                                            __builtin_complex(7.0F, 70.0F), __builtin_complex(8.0F, 80.0F),
                                            __builtin_complex(5.0F, 50.0F), __builtin_complex(6.0F, 60.0F)};
        const int expected_ipiv[3] = {3, 1, 4};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_claswp_matrix(a, expected, 8, "claswp_ reverse");
        assert_claswp_ipiv(ipiv, expected_ipiv, 3, "claswp_ reverse ipiv");
    }
}

static void test_claswp_incx_zero(void) {
    TEST_CASE("INCX equals zero leaves complex matrix unchanged");
    {
        int n = 2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 0;
        float _Complex a[6] = {__builtin_complex(1.0F, 10.0F),     __builtin_complex(2.0F, 20.0F),
                               __builtin_complex(101.0F, 1001.0F), __builtin_complex(3.0F, 30.0F),
                               __builtin_complex(4.0F, 40.0F),     __builtin_complex(102.0F, 1002.0F)};
        int ipiv[2] = {2, 1};
        const float _Complex expected[6] = {__builtin_complex(1.0F, 10.0F),     __builtin_complex(2.0F, 20.0F),
                                            __builtin_complex(101.0F, 1001.0F), __builtin_complex(3.0F, 30.0F),
                                            __builtin_complex(4.0F, 40.0F),     __builtin_complex(102.0F, 1002.0F)};
        const int expected_ipiv[2] = {2, 1};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_claswp_matrix(a, expected, 6, "claswp_ incx zero");
        assert_claswp_ipiv(ipiv, expected_ipiv, 2, "claswp_ incx zero ipiv");
    }
}

static void test_claswp_n_zero(void) {
    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int lda = 1;
        int k1 = 1;
        int k2 = 1;
        int incx = 1;
        float _Complex a[1] = {__builtin_complex(9.0F, 90.0F)};
        int ipiv[1] = {1};
        const float _Complex expected[1] = {__builtin_complex(9.0F, 90.0F)};
        const int expected_ipiv[1] = {1};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_claswp_matrix(a, expected, 1, "claswp_ n zero");
        assert_claswp_ipiv(ipiv, expected_ipiv, 1, "claswp_ n zero ipiv");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("claswp_ basic");
    test_claswp_forward_subset();
    test_claswp_reverse_nonunit_incx();
    test_claswp_incx_zero();
    test_claswp_n_zero();
    print_test_summary("claswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
