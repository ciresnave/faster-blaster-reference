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

int main(void) {
    srand(42);
    TEST_SUITE("dlapmt_ basic");
    test_dlapmt_forward_cycle();
    test_dlapmt_backward_cycle();
    test_dlapmt_quick_return();
    print_test_summary("dlapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
