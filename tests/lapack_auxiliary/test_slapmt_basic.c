#include "../test_common.h"
#include <stdio.h>

extern void slapmt_(int *forwrd, int *m, int *n, float *x, int *ldx, int *k);

static void assert_slapmt_matrix(const float *actual, const float *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_FLT(actual[index], expected[index], 1.0e-6F, message);
    }
}

static void assert_slapmt_perm(const int *actual, const int *expected, int count, const char *label) {
    for (int index = 0; index < count; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_slapmt_forward_cycle(void) {
    TEST_CASE("Forward permutation follows K and restores K");
    {
        int forwrd = 1;
        int m = 2;
        int n = 3;
        int ldx = 4;
        float x[12] = {1.0F, 2.0F, 101.0F, 102.0F, 3.0F, 4.0F, 201.0F, 202.0F, 5.0F, 6.0F, 301.0F, 302.0F};
        int k[3] = {3, 1, 2};
        const float expected[12] = {5.0F, 6.0F, 101.0F, 102.0F, 1.0F, 2.0F, 201.0F, 202.0F, 3.0F, 4.0F, 301.0F, 302.0F};
        const int expected_k[3] = {3, 1, 2};

        slapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_slapmt_matrix(x, expected, 12, "slapmt_ forward");
        assert_slapmt_perm(k, expected_k, 3, "slapmt_ forward k");
    }
}

static void test_slapmt_backward_cycle(void) {
    TEST_CASE("Backward permutation applies inverse mapping");
    {
        int forwrd = 0;
        int m = 2;
        int n = 3;
        int ldx = 4;
        float x[12] = {1.0F, 2.0F, 101.0F, 102.0F, 3.0F, 4.0F, 201.0F, 202.0F, 5.0F, 6.0F, 301.0F, 302.0F};
        int k[3] = {3, 1, 2};
        const float expected[12] = {3.0F, 4.0F, 101.0F, 102.0F, 5.0F, 6.0F, 201.0F, 202.0F, 1.0F, 2.0F, 301.0F, 302.0F};
        const int expected_k[3] = {3, 1, 2};

        slapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_slapmt_matrix(x, expected, 12, "slapmt_ backward");
        assert_slapmt_perm(k, expected_k, 3, "slapmt_ backward k");
    }
}

static void test_slapmt_quick_return(void) {
    TEST_CASE("n equals one leaves matrix and permutation unchanged");
    {
        int forwrd = 1;
        int m = 2;
        int n = 1;
        int ldx = 3;
        float x[3] = {7.0F, 8.0F, 9.0F};
        int k[1] = {1};
        const float expected[3] = {7.0F, 8.0F, 9.0F};
        const int expected_k[1] = {1};

        slapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_slapmt_matrix(x, expected, 3, "slapmt_ quick return");
        assert_slapmt_perm(k, expected_k, 1, "slapmt_ quick return k");
    }
}

static void test_slapmt_round_trip_with_padding(void) {
    TEST_CASE("Forward and backward permutations round-trip a padded four-column matrix");
    {
        int forward = 1;
        int backward = 0;
        int m = 3;
        int n = 4;
        int ldx = 5;
        float x[20] = {1.0F, 2.0F, 3.0F, -11.0F, -12.0F, 4.0F,  5.0F,  6.0F,  -21.0F, -22.0F,
                       7.0F, 8.0F, 9.0F, -31.0F, -32.0F, 10.0F, 11.0F, 12.0F, -41.0F, -42.0F};
        const float expected[20] = {1.0F, 2.0F, 3.0F, -11.0F, -12.0F, 4.0F,  5.0F,  6.0F,  -21.0F, -22.0F,
                                    7.0F, 8.0F, 9.0F, -31.0F, -32.0F, 10.0F, 11.0F, 12.0F, -41.0F, -42.0F};
        int k_forward[4] = {2, 4, 1, 3};
        int k_backward[4] = {2, 4, 1, 3};
        const int expected_k[4] = {2, 4, 1, 3};

        slapmt_(&forward, &m, &n, x, &ldx, k_forward);
        slapmt_(&backward, &m, &n, x, &ldx, k_backward);

        assert_slapmt_matrix(x, expected, 20, "slapmt_ round trip");
        assert_slapmt_perm(k_forward, expected_k, 4, "slapmt_ round trip forward k");
        assert_slapmt_perm(k_backward, expected_k, 4, "slapmt_ round trip backward k");
    }
}

static void test_slapmt_zero_rows_preserve_storage(void) {
    TEST_CASE("Zero-row input leaves padded storage and permutation unchanged");
    {
        int forwrd = 1;
        int m = 0;
        int n = 4;
        int ldx = 2;
        float x[8] = {101.0F, 102.0F, 201.0F, 202.0F, 301.0F, 302.0F, 401.0F, 402.0F};
        int k[4] = {2, 4, 1, 3};
        const float expected[8] = {101.0F, 102.0F, 201.0F, 202.0F, 301.0F, 302.0F, 401.0F, 402.0F};
        const int expected_k[4] = {2, 4, 1, 3};

        slapmt_(&forwrd, &m, &n, x, &ldx, k);

        assert_slapmt_matrix(x, expected, 8, "slapmt_ zero rows");
        assert_slapmt_perm(k, expected_k, 4, "slapmt_ zero rows k");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("slapmt_ basic");
    test_slapmt_forward_cycle();
    test_slapmt_backward_cycle();
    test_slapmt_quick_return();
    test_slapmt_round_trip_with_padding();
    test_slapmt_zero_rows_preserve_storage();
    print_test_summary("slapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
