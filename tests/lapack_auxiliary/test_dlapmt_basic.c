#include "../test_common.h"
#include <stdio.h>

extern void dlapmt_(int *forwrd, int *m, int *n, double *x, int *ldx, int *k);

static void assert_dlapmt_matrix(const double *actual, const double *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_DBL(actual[index], expected[index], 1.0e-12, message);
    }
}

static void assert_dlapmt_perm(const int *actual, const int *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_dlapmt_forward_cycle(void) {
    TEST_CASE("Forward permutation follows K and restores K");
    {
        int forwrd = 1;
        int m = 2;
        int n = 3;
        int ldx = 4;
        double x[12] = {1.0, 2.0, 101.0, 102.0, 3.0, 4.0, 201.0, 202.0, 5.0, 6.0, 301.0, 302.0};
        int k[3] = {3, 1, 2};
        const double expected[12] = {5.0, 6.0, 101.0, 102.0, 1.0, 2.0, 201.0, 202.0, 3.0, 4.0, 301.0, 302.0};
        const int expected_k[3] = {3, 1, 2};

        dlapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_dlapmt_matrix(x, expected, 12, "dlapmt_ forward");
        assert_dlapmt_perm(k, expected_k, 3, "dlapmt_ forward k");
    }
}

static void test_dlapmt_backward_cycle(void) {
    TEST_CASE("Backward permutation applies inverse mapping");
    {
        int forwrd = 0;
        int m = 2;
        int n = 3;
        int ldx = 4;
        double x[12] = {1.0, 2.0, 101.0, 102.0, 3.0, 4.0, 201.0, 202.0, 5.0, 6.0, 301.0, 302.0};
        int k[3] = {3, 1, 2};
        const double expected[12] = {3.0, 4.0, 101.0, 102.0, 5.0, 6.0, 201.0, 202.0, 1.0, 2.0, 301.0, 302.0};
        const int expected_k[3] = {3, 1, 2};

        dlapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_dlapmt_matrix(x, expected, 12, "dlapmt_ backward");
        assert_dlapmt_perm(k, expected_k, 3, "dlapmt_ backward k");
    }
}

static void test_dlapmt_quick_return(void) {
    TEST_CASE("n equals one leaves matrix and permutation unchanged");
    {
        int forwrd = 1;
        int m = 2;
        int n = 1;
        int ldx = 3;
        double x[3] = {7.0, 8.0, 9.0};
        int k[1] = {1};
        const double expected[3] = {7.0, 8.0, 9.0};
        const int expected_k[1] = {1};

        dlapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_dlapmt_matrix(x, expected, 3, "dlapmt_ quick return");
        assert_dlapmt_perm(k, expected_k, 1, "dlapmt_ quick return k");
    }
}

static void test_dlapmt_round_trip_with_padding(void) {
    TEST_CASE("Forward and backward permutations round-trip a padded four-column matrix");
    {
        int forward = 1;
        int backward = 0;
        int m = 3;
        int n = 4;
        int ldx = 5;
        double x[20] = {1.0, 2.0, 3.0, -11.0, -12.0, 4.0,  5.0,  6.0,  -21.0, -22.0,
                        7.0, 8.0, 9.0, -31.0, -32.0, 10.0, 11.0, 12.0, -41.0, -42.0};
        const double expected[20] = {1.0, 2.0, 3.0, -11.0, -12.0, 4.0,  5.0,  6.0,  -21.0, -22.0,
                                     7.0, 8.0, 9.0, -31.0, -32.0, 10.0, 11.0, 12.0, -41.0, -42.0};
        int k_forward[4] = {2, 4, 1, 3};
        int k_backward[4] = {2, 4, 1, 3};
        const int expected_k[4] = {2, 4, 1, 3};

        dlapmt_(&forward, &m, &n, x, &ldx, k_forward);
        dlapmt_(&backward, &m, &n, x, &ldx, k_backward);

        assert_dlapmt_matrix(x, expected, 20, "dlapmt_ round trip");
        assert_dlapmt_perm(k_forward, expected_k, 4, "dlapmt_ round trip forward k");
        assert_dlapmt_perm(k_backward, expected_k, 4, "dlapmt_ round trip backward k");
    }
}

static void test_dlapmt_zero_rows_preserve_storage(void) {
    TEST_CASE("Zero-row input leaves padded storage and permutation unchanged");
    {
        int forwrd = 1;
        int m = 0;
        int n = 4;
        int ldx = 2;
        double x[8] = {101.0, 102.0, 201.0, 202.0, 301.0, 302.0, 401.0, 402.0};
        int k[4] = {2, 4, 1, 3};
        const double expected[8] = {101.0, 102.0, 201.0, 202.0, 301.0, 302.0, 401.0, 402.0};
        const int expected_k[4] = {2, 4, 1, 3};

        dlapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_dlapmt_matrix(x, expected, 8, "dlapmt_ zero rows");
        assert_dlapmt_perm(k, expected_k, 4, "dlapmt_ zero rows k");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("dlapmt_ basic");
    test_dlapmt_forward_cycle();
    test_dlapmt_backward_cycle();
    test_dlapmt_quick_return();
    test_dlapmt_round_trip_with_padding();
    test_dlapmt_zero_rows_preserve_storage();
    print_test_summary("dlapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
