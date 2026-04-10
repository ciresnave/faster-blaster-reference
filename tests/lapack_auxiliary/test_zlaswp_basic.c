#include "../test_common.h"
#include <stdio.h>

extern void zlaswp_(int *n, double _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);

static void assert_zlaswp_matrix(const double _Complex *actual, const double _Complex *expected, int count,
                                 const char *label) {
    for (int index = 0; index < count; ++index) {
        char real_message[64];
        char imag_message[64];
        snprintf(real_message, sizeof(real_message), "%s[%d].real", label, index);
        snprintf(imag_message, sizeof(imag_message), "%s[%d].imag", label, index);
        ASSERT_EQ_DBL(creal(actual[index]), creal(expected[index]), 1.0e-12, real_message);
        ASSERT_EQ_DBL(cimag(actual[index]), cimag(expected[index]), 1.0e-12, imag_message);
    }
}

static void assert_zlaswp_ipiv(const int *actual, const int *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_zlaswp_forward_subset(void) {
    TEST_CASE("Forward pivots reorder complex double rows and preserve padding");
    {
        int n = 3;
        int lda = 5;
        int k1 = 2;
        int k2 = 3;
        int incx = 1;
        double _Complex a[15] = {
            __builtin_complex(1.0, 10.0),     __builtin_complex(2.0, 20.0),     __builtin_complex(3.0, 30.0),
            __builtin_complex(4.0, 40.0),     __builtin_complex(101.0, 1001.0), __builtin_complex(5.0, 50.0),
            __builtin_complex(6.0, 60.0),     __builtin_complex(7.0, 70.0),     __builtin_complex(8.0, 80.0),
            __builtin_complex(102.0, 1002.0), __builtin_complex(9.0, 90.0),     __builtin_complex(10.0, 100.0),
            __builtin_complex(11.0, 110.0),   __builtin_complex(12.0, 120.0),   __builtin_complex(103.0, 1003.0)};
        int ipiv[3] = {1, 4, 3};
        const double _Complex expected[15] = {
            __builtin_complex(1.0, 10.0),     __builtin_complex(4.0, 40.0),     __builtin_complex(3.0, 30.0),
            __builtin_complex(2.0, 20.0),     __builtin_complex(101.0, 1001.0), __builtin_complex(5.0, 50.0),
            __builtin_complex(8.0, 80.0),     __builtin_complex(7.0, 70.0),     __builtin_complex(6.0, 60.0),
            __builtin_complex(102.0, 1002.0), __builtin_complex(9.0, 90.0),     __builtin_complex(12.0, 120.0),
            __builtin_complex(11.0, 110.0),   __builtin_complex(10.0, 100.0),   __builtin_complex(103.0, 1003.0)};
        const int expected_ipiv[3] = {1, 4, 3};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_zlaswp_matrix(a, expected, 15, "zlaswp_ forward");
        assert_zlaswp_ipiv(ipiv, expected_ipiv, 3, "zlaswp_ forward ipiv");
    }
}

static void test_zlaswp_reverse_nonunit_incx(void) {
    TEST_CASE("Negative non-unit INCX applies complex double pivots in reverse order");
    {
        int n = 2;
        int lda = 4;
        int k1 = 1;
        int k2 = 2;
        int incx = -2;
        double _Complex a[8] = {__builtin_complex(1.0, 10.0), __builtin_complex(2.0, 20.0),
                                __builtin_complex(3.0, 30.0), __builtin_complex(4.0, 40.0),
                                __builtin_complex(5.0, 50.0), __builtin_complex(6.0, 60.0),
                                __builtin_complex(7.0, 70.0), __builtin_complex(8.0, 80.0)};
        int ipiv[3] = {3, 1, 4};
        const double _Complex expected[8] = {__builtin_complex(3.0, 30.0), __builtin_complex(4.0, 40.0),
                                             __builtin_complex(1.0, 10.0), __builtin_complex(2.0, 20.0),
                                             __builtin_complex(7.0, 70.0), __builtin_complex(8.0, 80.0),
                                             __builtin_complex(5.0, 50.0), __builtin_complex(6.0, 60.0)};
        const int expected_ipiv[3] = {3, 1, 4};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_zlaswp_matrix(a, expected, 8, "zlaswp_ reverse");
        assert_zlaswp_ipiv(ipiv, expected_ipiv, 3, "zlaswp_ reverse ipiv");
    }
}

static void test_zlaswp_incx_zero(void) {
    TEST_CASE("INCX equals zero leaves complex double matrix unchanged");
    {
        int n = 2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 0;
        double _Complex a[6] = {__builtin_complex(1.0, 10.0),     __builtin_complex(2.0, 20.0),
                                __builtin_complex(101.0, 1001.0), __builtin_complex(3.0, 30.0),
                                __builtin_complex(4.0, 40.0),     __builtin_complex(102.0, 1002.0)};
        int ipiv[2] = {2, 1};
        const double _Complex expected[6] = {__builtin_complex(1.0, 10.0),     __builtin_complex(2.0, 20.0),
                                             __builtin_complex(101.0, 1001.0), __builtin_complex(3.0, 30.0),
                                             __builtin_complex(4.0, 40.0),     __builtin_complex(102.0, 1002.0)};
        const int expected_ipiv[2] = {2, 1};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_zlaswp_matrix(a, expected, 6, "zlaswp_ incx zero");
        assert_zlaswp_ipiv(ipiv, expected_ipiv, 2, "zlaswp_ incx zero ipiv");
    }
}

static void test_zlaswp_n_zero(void) {
    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int lda = 1;
        int k1 = 1;
        int k2 = 1;
        int incx = 1;
        double _Complex a[1] = {__builtin_complex(9.0, 90.0)};
        int ipiv[1] = {1};
        const double _Complex expected[1] = {__builtin_complex(9.0, 90.0)};
        const int expected_ipiv[1] = {1};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        assert_zlaswp_matrix(a, expected, 1, "zlaswp_ n zero");
        assert_zlaswp_ipiv(ipiv, expected_ipiv, 1, "zlaswp_ n zero ipiv");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("zlaswp_ basic");
    test_zlaswp_forward_subset();
    test_zlaswp_reverse_nonunit_incx();
    test_zlaswp_incx_zero();
    test_zlaswp_n_zero();
    print_test_summary("zlaswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
