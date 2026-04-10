/* Deterministic tests for zgelqf_. */
#include "../test_common.h"
#include <stdio.h>

extern void zgelqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                    int *lwork, int *info);

static void test_zgelqf_basic(void) {
    TEST_SUITE("zgelqf_ basic");

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        double _Complex a[2] = {1.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        int lda = 1;
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int lwork = 1;
        int info = -1;

        zgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "zgelqf_ reports invalid lda");
    }

    TEST_CASE("Positive scalar leaves tau zero");
    {
        int m = 1;
        int n = 1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        int lda = 1;
        double _Complex tau[1] = {9.0 + 3.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int lwork = 1;
        int info = -1;

        zgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgelqf_ handles 1x1 input");
        ASSERT_EQ_DBL(creal(a[0]), 2.0, 1.0e-12, "zgelqf_ keeps positive scalar diagonal");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgelqf_ keeps positive scalar imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgelqf_ sets tau real part to zero");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgelqf_ sets tau imaginary part to zero");
    }
}

int main(void) {
    srand(42);
    test_zgelqf_basic();
    print_test_summary("zgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
