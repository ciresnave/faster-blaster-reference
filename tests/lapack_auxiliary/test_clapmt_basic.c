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

int main(void) {
    srand(42);
    TEST_SUITE("clapmt_ basic");
    test_clapmt_forward_cycle();
    test_clapmt_backward_cycle();
    test_clapmt_quick_return();
    print_test_summary("clapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
