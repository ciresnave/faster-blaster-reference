/* Deterministic tests for zungr2_. */
#include "../test_common.h"

extern void zungr2_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *info);

static void test_zungr2_basic(void) {
    TEST_SUITE("zungr2_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int info = 0;
        double _Complex a[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zungr2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "zungr2_ rejects n < m");
    }

    TEST_CASE("Single reflector generates expected row");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int info = -1;
        double _Complex a[2] = {1.0 + 0.0 * _Complex_I, -1.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zungr2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "zungr2_ builds Q from one reflector");
        ASSERT_EQ_DBL(creal(a[0]), -1.0, 1.0e-12, "zungr2_ updates first entry real part");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zungr2_ updates first entry imaginary part");
        ASSERT_EQ_DBL(creal(a[1]), 0.0, 1.0e-12, "zungr2_ zeroes final entry real part");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 1.0e-12, "zungr2_ zeroes final entry imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zungr2_basic();
    print_test_summary("zungr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
