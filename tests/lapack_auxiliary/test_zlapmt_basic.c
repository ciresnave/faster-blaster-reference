#include "../test_common.h"
#include <stdio.h>

extern void zlapmt_(int *forwrd, int *m, int *n, double _Complex *x, int *ldx, int *k);

static void assert_zlapmt_matrix(const double _Complex *actual, const double _Complex *expected, int count,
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

static void assert_zlapmt_perm(const int *actual, const int *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_zlapmt_forward_cycle(void) {
    TEST_CASE("Forward permutation reorders complex double columns");
    {
        int forwrd = 1;
        int m = 2;
        int n = 3;
        int ldx = 4;
        double _Complex x[12] = {
            __builtin_complex(1.0, 10.0),     __builtin_complex(2.0, 20.0),     __builtin_complex(101.0, 1001.0),
            __builtin_complex(102.0, 1002.0), __builtin_complex(3.0, 30.0),     __builtin_complex(4.0, 40.0),
            __builtin_complex(201.0, 2001.0), __builtin_complex(202.0, 2002.0), __builtin_complex(5.0, 50.0),
            __builtin_complex(6.0, 60.0),     __builtin_complex(301.0, 3001.0), __builtin_complex(302.0, 3002.0)};
        int k[3] = {3, 1, 2};
        const double _Complex expected[12] = {
            __builtin_complex(5.0, 50.0),     __builtin_complex(6.0, 60.0),     __builtin_complex(101.0, 1001.0),
            __builtin_complex(102.0, 1002.0), __builtin_complex(1.0, 10.0),     __builtin_complex(2.0, 20.0),
            __builtin_complex(201.0, 2001.0), __builtin_complex(202.0, 2002.0), __builtin_complex(3.0, 30.0),
            __builtin_complex(4.0, 40.0),     __builtin_complex(301.0, 3001.0), __builtin_complex(302.0, 3002.0)};
        const int expected_k[3] = {3, 1, 2};

        zlapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_zlapmt_matrix(x, expected, 12, "zlapmt_ forward");
        assert_zlapmt_perm(k, expected_k, 3, "zlapmt_ forward k");
    }
}

static void test_zlapmt_backward_cycle(void) {
    TEST_CASE("Backward permutation applies inverse complex double mapping");
    {
        int forwrd = 0;
        int m = 2;
        int n = 3;
        int ldx = 4;
        double _Complex x[12] = {
            __builtin_complex(1.0, 10.0),     __builtin_complex(2.0, 20.0),     __builtin_complex(101.0, 1001.0),
            __builtin_complex(102.0, 1002.0), __builtin_complex(3.0, 30.0),     __builtin_complex(4.0, 40.0),
            __builtin_complex(201.0, 2001.0), __builtin_complex(202.0, 2002.0), __builtin_complex(5.0, 50.0),
            __builtin_complex(6.0, 60.0),     __builtin_complex(301.0, 3001.0), __builtin_complex(302.0, 3002.0)};
        int k[3] = {3, 1, 2};
        const double _Complex expected[12] = {
            __builtin_complex(3.0, 30.0),     __builtin_complex(4.0, 40.0),     __builtin_complex(101.0, 1001.0),
            __builtin_complex(102.0, 1002.0), __builtin_complex(5.0, 50.0),     __builtin_complex(6.0, 60.0),
            __builtin_complex(201.0, 2001.0), __builtin_complex(202.0, 2002.0), __builtin_complex(1.0, 10.0),
            __builtin_complex(2.0, 20.0),     __builtin_complex(301.0, 3001.0), __builtin_complex(302.0, 3002.0)};
        const int expected_k[3] = {3, 1, 2};

        zlapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_zlapmt_matrix(x, expected, 12, "zlapmt_ backward");
        assert_zlapmt_perm(k, expected_k, 3, "zlapmt_ backward k");
    }
}

static void test_zlapmt_quick_return(void) {
    TEST_CASE("n equals one leaves complex double matrix unchanged");
    {
        int forwrd = 1;
        int m = 2;
        int n = 1;
        int ldx = 3;
        double _Complex x[3] = {__builtin_complex(7.0, 70.0), __builtin_complex(8.0, 80.0),
                                __builtin_complex(9.0, 90.0)};
        int k[1] = {1};
        const double _Complex expected[3] = {__builtin_complex(7.0, 70.0), __builtin_complex(8.0, 80.0),
                                             __builtin_complex(9.0, 90.0)};
        const int expected_k[1] = {1};

        zlapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_zlapmt_matrix(x, expected, 3, "zlapmt_ quick return");
        assert_zlapmt_perm(k, expected_k, 1, "zlapmt_ quick return k");
    }
}

static void test_zlapmt_round_trip_with_padding(void) {
    TEST_CASE("Forward and backward permutations round-trip a padded complex double four-column matrix");
    {
        int forward = 1;
        int backward = 0;
        int m = 3;
        int n = 4;
        int ldx = 5;
        double _Complex x[20] = {
            __builtin_complex(1.0, 10.0),   __builtin_complex(2.0, 20.0),   __builtin_complex(3.0, 30.0),
            __builtin_complex(-11.0, 0.5),  __builtin_complex(-12.0, 0.75), __builtin_complex(4.0, 40.0),
            __builtin_complex(5.0, 50.0),   __builtin_complex(6.0, 60.0),   __builtin_complex(-21.0, 1.5),
            __builtin_complex(-22.0, 1.75), __builtin_complex(7.0, 70.0),   __builtin_complex(8.0, 80.0),
            __builtin_complex(9.0, 90.0),   __builtin_complex(-31.0, 2.5),  __builtin_complex(-32.0, 2.75),
            __builtin_complex(10.0, 100.0), __builtin_complex(11.0, 110.0), __builtin_complex(12.0, 120.0),
            __builtin_complex(-41.0, 3.5),  __builtin_complex(-42.0, 3.75)};
        const double _Complex expected[20] = {
            __builtin_complex(1.0, 10.0),   __builtin_complex(2.0, 20.0),   __builtin_complex(3.0, 30.0),
            __builtin_complex(-11.0, 0.5),  __builtin_complex(-12.0, 0.75), __builtin_complex(4.0, 40.0),
            __builtin_complex(5.0, 50.0),   __builtin_complex(6.0, 60.0),   __builtin_complex(-21.0, 1.5),
            __builtin_complex(-22.0, 1.75), __builtin_complex(7.0, 70.0),   __builtin_complex(8.0, 80.0),
            __builtin_complex(9.0, 90.0),   __builtin_complex(-31.0, 2.5),  __builtin_complex(-32.0, 2.75),
            __builtin_complex(10.0, 100.0), __builtin_complex(11.0, 110.0), __builtin_complex(12.0, 120.0),
            __builtin_complex(-41.0, 3.5),  __builtin_complex(-42.0, 3.75)};
        int k_forward[4] = {2, 4, 1, 3};
        int k_backward[4] = {2, 4, 1, 3};
        const int expected_k[4] = {2, 4, 1, 3};

        zlapmt_(&forward, &m, &n, x, &ldx, k_forward);
        zlapmt_(&backward, &m, &n, x, &ldx, k_backward);

        assert_zlapmt_matrix(x, expected, 20, "zlapmt_ round trip");
        assert_zlapmt_perm(k_forward, expected_k, 4, "zlapmt_ round trip forward k");
        assert_zlapmt_perm(k_backward, expected_k, 4, "zlapmt_ round trip backward k");
    }
}

static void test_zlapmt_zero_rows_preserve_storage(void) {
    TEST_CASE("Zero-row input leaves padded complex double storage and permutation unchanged");
    {
        int forwrd = 1;
        int m = 0;
        int n = 4;
        int ldx = 2;
        double _Complex x[8] = {__builtin_complex(101.0, 1.0), __builtin_complex(102.0, 2.0),
                                __builtin_complex(201.0, 3.0), __builtin_complex(202.0, 4.0),
                                __builtin_complex(301.0, 5.0), __builtin_complex(302.0, 6.0),
                                __builtin_complex(401.0, 7.0), __builtin_complex(402.0, 8.0)};
        int k[4] = {2, 4, 1, 3};
        const double _Complex expected[8] = {__builtin_complex(101.0, 1.0), __builtin_complex(102.0, 2.0),
                                             __builtin_complex(201.0, 3.0), __builtin_complex(202.0, 4.0),
                                             __builtin_complex(301.0, 5.0), __builtin_complex(302.0, 6.0),
                                             __builtin_complex(401.0, 7.0), __builtin_complex(402.0, 8.0)};
        const int expected_k[4] = {2, 4, 1, 3};

        zlapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_zlapmt_matrix(x, expected, 8, "zlapmt_ zero rows");
        assert_zlapmt_perm(k, expected_k, 4, "zlapmt_ zero rows k");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("zlapmt_ basic");
    test_zlapmt_forward_cycle();
    test_zlapmt_backward_cycle();
    test_zlapmt_quick_return();
    test_zlapmt_round_trip_with_padding();
    test_zlapmt_zero_rows_preserve_storage();
    print_test_summary("zlapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
