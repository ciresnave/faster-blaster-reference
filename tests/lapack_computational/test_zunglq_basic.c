/* Deterministic tests for zunglq_. */
#include "../test_common.h"
#include <stdio.h>

extern void zunglq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

static void test_zunglq_basic(void) {
    TEST_SUITE("zunglq_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        double _Complex a[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lda = 2;
        double _Complex tau[1] = {(0.0 + 0.0 * _Complex_I)};
        double _Complex work[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lwork = 2;
        int info = -1;

        zunglq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "zunglq_ rejects n < m");
    }

    TEST_CASE("Single reflector flips first row sign");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        double _Complex a[2] = {(7.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lda = 1;
        double _Complex tau[1] = {(2.0 + 0.0 * _Complex_I)};
        double _Complex work[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lwork = 2;
        int info = -1;

        zunglq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunglq_ builds a unitary row");
        ASSERT_EQ_DBL(creal(a[0]), -1.0, 1.0e-12, "zunglq_ flips the first row entry");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zunglq_ keeps the first row entry real");
        ASSERT_EQ_DBL(creal(a[1]), 0.0, 1.0e-12, "zunglq_ keeps the tail zero");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 1.0e-12, "zunglq_ keeps the tail imaginary part zero");
    }
}

int main(void) {
    srand(42);
    test_zunglq_basic();
    print_test_summary("zunglq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
