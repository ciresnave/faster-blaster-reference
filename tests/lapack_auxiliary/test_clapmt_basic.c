#include "../test_common.h"
#include <stdio.h>

extern void clapmt_(int *forwrd, int *m, int *n, float _Complex *x, int *ldx, int *k);

static void assert_clapmt_matrix(const float _Complex *actual, const float _Complex *expected, int count,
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

static void assert_clapmt_perm(const int *actual, const int *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_clapmt_forward_cycle(void) {
    TEST_CASE("Forward permutation reorders complex columns");
    {
        int forwrd = 1;
        int m = 2;
        int n = 3;
        int ldx = 4;
        float _Complex x[12] = {
            __builtin_complex(1.0F, 10.0F),     __builtin_complex(2.0F, 20.0F),     __builtin_complex(101.0F, 1001.0F),
            __builtin_complex(102.0F, 1002.0F), __builtin_complex(3.0F, 30.0F),     __builtin_complex(4.0F, 40.0F),
            __builtin_complex(201.0F, 2001.0F), __builtin_complex(202.0F, 2002.0F), __builtin_complex(5.0F, 50.0F),
            __builtin_complex(6.0F, 60.0F),     __builtin_complex(301.0F, 3001.0F), __builtin_complex(302.0F, 3002.0F)};
        int k[3] = {3, 1, 2};
        const float _Complex expected[12] = {
            __builtin_complex(5.0F, 50.0F),     __builtin_complex(6.0F, 60.0F),     __builtin_complex(101.0F, 1001.0F),
            __builtin_complex(102.0F, 1002.0F), __builtin_complex(1.0F, 10.0F),     __builtin_complex(2.0F, 20.0F),
            __builtin_complex(201.0F, 2001.0F), __builtin_complex(202.0F, 2002.0F), __builtin_complex(3.0F, 30.0F),
            __builtin_complex(4.0F, 40.0F),     __builtin_complex(301.0F, 3001.0F), __builtin_complex(302.0F, 3002.0F)};
        const int expected_k[3] = {3, 1, 2};

        clapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_clapmt_matrix(x, expected, 12, "clapmt_ forward");
        assert_clapmt_perm(k, expected_k, 3, "clapmt_ forward k");
    }
}

static void test_clapmt_backward_cycle(void) {
    TEST_CASE("Backward permutation applies inverse complex mapping");
    {
        int forwrd = 0;
        int m = 2;
        int n = 3;
        int ldx = 4;
        float _Complex x[12] = {
            __builtin_complex(1.0F, 10.0F),     __builtin_complex(2.0F, 20.0F),     __builtin_complex(101.0F, 1001.0F),
            __builtin_complex(102.0F, 1002.0F), __builtin_complex(3.0F, 30.0F),     __builtin_complex(4.0F, 40.0F),
            __builtin_complex(201.0F, 2001.0F), __builtin_complex(202.0F, 2002.0F), __builtin_complex(5.0F, 50.0F),
            __builtin_complex(6.0F, 60.0F),     __builtin_complex(301.0F, 3001.0F), __builtin_complex(302.0F, 3002.0F)};
        int k[3] = {3, 1, 2};
        const float _Complex expected[12] = {
            __builtin_complex(3.0F, 30.0F),     __builtin_complex(4.0F, 40.0F),     __builtin_complex(101.0F, 1001.0F),
            __builtin_complex(102.0F, 1002.0F), __builtin_complex(5.0F, 50.0F),     __builtin_complex(6.0F, 60.0F),
            __builtin_complex(201.0F, 2001.0F), __builtin_complex(202.0F, 2002.0F), __builtin_complex(1.0F, 10.0F),
            __builtin_complex(2.0F, 20.0F),     __builtin_complex(301.0F, 3001.0F), __builtin_complex(302.0F, 3002.0F)};
        const int expected_k[3] = {3, 1, 2};

        clapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_clapmt_matrix(x, expected, 12, "clapmt_ backward");
        assert_clapmt_perm(k, expected_k, 3, "clapmt_ backward k");
    }
}

static void test_clapmt_quick_return(void) {
    TEST_CASE("n equals one leaves complex matrix unchanged");
    {
        int forwrd = 1;
        int m = 2;
        int n = 1;
        int ldx = 3;
        float _Complex x[3] = {__builtin_complex(7.0F, 70.0F), __builtin_complex(8.0F, 80.0F),
                               __builtin_complex(9.0F, 90.0F)};
        int k[1] = {1};
        const float _Complex expected[3] = {__builtin_complex(7.0F, 70.0F), __builtin_complex(8.0F, 80.0F),
                                            __builtin_complex(9.0F, 90.0F)};
        const int expected_k[1] = {1};

        clapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_clapmt_matrix(x, expected, 3, "clapmt_ quick return");
        assert_clapmt_perm(k, expected_k, 1, "clapmt_ quick return k");
    }
}

static void test_clapmt_round_trip_with_padding(void) {
    TEST_CASE("Forward and backward permutations round-trip a padded complex four-column matrix");
    {
        int forward = 1;
        int backward = 0;
        int m = 3;
        int n = 4;
        int ldx = 5;
        float _Complex x[20] = {
            __builtin_complex(1.0F, 10.0F),   __builtin_complex(2.0F, 20.0F),   __builtin_complex(3.0F, 30.0F),
            __builtin_complex(-11.0F, 0.5F),  __builtin_complex(-12.0F, 0.75F), __builtin_complex(4.0F, 40.0F),
            __builtin_complex(5.0F, 50.0F),   __builtin_complex(6.0F, 60.0F),   __builtin_complex(-21.0F, 1.5F),
            __builtin_complex(-22.0F, 1.75F), __builtin_complex(7.0F, 70.0F),   __builtin_complex(8.0F, 80.0F),
            __builtin_complex(9.0F, 90.0F),   __builtin_complex(-31.0F, 2.5F),  __builtin_complex(-32.0F, 2.75F),
            __builtin_complex(10.0F, 100.0F), __builtin_complex(11.0F, 110.0F), __builtin_complex(12.0F, 120.0F),
            __builtin_complex(-41.0F, 3.5F),  __builtin_complex(-42.0F, 3.75F)};
        const float _Complex expected[20] = {
            __builtin_complex(1.0F, 10.0F),   __builtin_complex(2.0F, 20.0F),   __builtin_complex(3.0F, 30.0F),
            __builtin_complex(-11.0F, 0.5F),  __builtin_complex(-12.0F, 0.75F), __builtin_complex(4.0F, 40.0F),
            __builtin_complex(5.0F, 50.0F),   __builtin_complex(6.0F, 60.0F),   __builtin_complex(-21.0F, 1.5F),
            __builtin_complex(-22.0F, 1.75F), __builtin_complex(7.0F, 70.0F),   __builtin_complex(8.0F, 80.0F),
            __builtin_complex(9.0F, 90.0F),   __builtin_complex(-31.0F, 2.5F),  __builtin_complex(-32.0F, 2.75F),
            __builtin_complex(10.0F, 100.0F), __builtin_complex(11.0F, 110.0F), __builtin_complex(12.0F, 120.0F),
            __builtin_complex(-41.0F, 3.5F),  __builtin_complex(-42.0F, 3.75F)};
        int k_forward[4] = {2, 4, 1, 3};
        int k_backward[4] = {2, 4, 1, 3};
        const int expected_k[4] = {2, 4, 1, 3};

        clapmt_(&forward, &m, &n, x, &ldx, k_forward);
        clapmt_(&backward, &m, &n, x, &ldx, k_backward);

        assert_clapmt_matrix(x, expected, 20, "clapmt_ round trip");
        assert_clapmt_perm(k_forward, expected_k, 4, "clapmt_ round trip forward k");
        assert_clapmt_perm(k_backward, expected_k, 4, "clapmt_ round trip backward k");
    }
}

static void test_clapmt_zero_rows_preserve_storage(void) {
    TEST_CASE("Zero-row input leaves padded complex storage and permutation unchanged");
    {
        int forwrd = 1;
        int m = 0;
        int n = 4;
        int ldx = 2;
        float _Complex x[8] = {__builtin_complex(101.0F, 1.0F), __builtin_complex(102.0F, 2.0F),
                               __builtin_complex(201.0F, 3.0F), __builtin_complex(202.0F, 4.0F),
                               __builtin_complex(301.0F, 5.0F), __builtin_complex(302.0F, 6.0F),
                               __builtin_complex(401.0F, 7.0F), __builtin_complex(402.0F, 8.0F)};
        int k[4] = {2, 4, 1, 3};
        const float _Complex expected[8] = {__builtin_complex(101.0F, 1.0F), __builtin_complex(102.0F, 2.0F),
                                            __builtin_complex(201.0F, 3.0F), __builtin_complex(202.0F, 4.0F),
                                            __builtin_complex(301.0F, 5.0F), __builtin_complex(302.0F, 6.0F),
                                            __builtin_complex(401.0F, 7.0F), __builtin_complex(402.0F, 8.0F)};
        const int expected_k[4] = {2, 4, 1, 3};

        clapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_clapmt_matrix(x, expected, 8, "clapmt_ zero rows");
        assert_clapmt_perm(k, expected_k, 4, "clapmt_ zero rows k");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("clapmt_ basic");
    test_clapmt_forward_cycle();
    test_clapmt_backward_cycle();
    test_clapmt_quick_return();
    test_clapmt_round_trip_with_padding();
    test_clapmt_zero_rows_preserve_storage();
    print_test_summary("clapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
