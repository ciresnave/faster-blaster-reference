/* Deterministic tests for zgelq2_. */
#include "../test_common.h"

extern void zgelq2_(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);

static void test_zgelq2_basic(void) {
    TEST_SUITE("zgelq2_ basic");

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        double _Complex a[2] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I)};
        int lda = 1;
        double _Complex tau[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        int info = -1;

        zgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -4, "zgelq2_ reports invalid lda");
    }

    TEST_CASE("Quick return keeps info zero");
    {
        int m = 0;
        int n = 2;
        double _Complex a[1] = {7.0 + (0.0 * _Complex_I)};
        int lda = 1;
        double _Complex tau[1] = {3.0 + (1.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        int info = -1;

        zgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "zgelq2_ quick return succeeds");
    }

    TEST_CASE("Negative scalar generates a reflector");
    {
        int m = 1;
        int n = 1;
        double _Complex a[1] = {-2.0 + (0.0 * _Complex_I)};
        int lda = 1;
        double _Complex tau[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        int info = -1;

        zgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "zgelq2_ handles 1x1 negative input");
        ASSERT_EQ_DBL(creal(a[0]), 2.0, 1.0e-12, "zgelq2_ stores beta on the diagonal");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgelq2_ keeps diagonal imaginary part zero");
        ASSERT_EQ_DBL(creal(tau[0]), 2.0, 1.0e-12, "zgelq2_ computes expected real tau");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgelq2_ computes zero imaginary tau");
    }
}

int main(void) {
    srand(42);
    test_zgelq2_basic();
    print_test_summary("zgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
