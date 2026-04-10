/* Deterministic tests for zgerqf_. */
#include "../test_common.h"

extern void zgerqf_(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);

static void test_zgerqf_basic(void) {
    TEST_SUITE("zgerqf_ basic");

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "zgerqf_ rejects negative n");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = -1;
        int info = -1;
        double _Complex a[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgerqf_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zgerqf_ workspace query returns positive size");
    }

    TEST_CASE("Single row stores deterministic reflector");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[2] = {1.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgerqf_ accepts a simple 1x2 row");
        ASSERT_EQ_DBL(creal(a[0]), 1.0, 1.0e-12, "zgerqf_ stores reflector tail real part");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgerqf_ stores reflector tail imaginary part");
        ASSERT_EQ_DBL(creal(a[1]), -1.0, 1.0e-12, "zgerqf_ stores transformed diagonal real part");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 1.0e-12, "zgerqf_ stores transformed diagonal imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 1.0, 1.0e-12, "zgerqf_ returns reflector scalar real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgerqf_ returns reflector scalar imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zgerqf_basic();
    print_test_summary("zgerqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
