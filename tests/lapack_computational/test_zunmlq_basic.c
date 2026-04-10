/* Deterministic tests for zunmlq_. */
#include "../test_common.h"
#include <stdio.h>

extern void zunmlq_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                    int *info);

static void test_zunmlq_basic(void) {
    TEST_SUITE("zunmlq_ basic");

    TEST_CASE("Zero tau leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lda = 1;
        double _Complex tau[1] = {(0.0 + 0.0 * _Complex_I)};
        double _Complex c[4] = {(1.0 + 1.0 * _Complex_I), (3.0 + 0.0 * _Complex_I), (2.0 - 2.0 * _Complex_I),
                                (4.0 + 1.0 * _Complex_I)};
        int ldc = 2;
        double _Complex work[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lwork = 2;
        int info = -1;

        zunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmlq_ accepts zero tau");
        ASSERT_EQ_DBL(creal(c[0]), 1.0, 1.0e-12, "zunmlq_ leaves c(0,0) real part unchanged");
        ASSERT_EQ_DBL(cimag(c[0]), 1.0, 1.0e-12, "zunmlq_ leaves c(0,0) imaginary part unchanged");
        ASSERT_EQ_DBL(creal(c[2]), 2.0, 1.0e-12, "zunmlq_ leaves c(0,1) real part unchanged");
        ASSERT_EQ_DBL(cimag(c[2]), -2.0, 1.0e-12, "zunmlq_ leaves c(0,1) imaginary part unchanged");
    }

    TEST_CASE("Single reflector flips first row");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lda = 1;
        double _Complex tau[1] = {(2.0 + 0.0 * _Complex_I)};
        double _Complex c[4] = {(1.0 + 1.0 * _Complex_I), (3.0 + 0.0 * _Complex_I), (2.0 - 2.0 * _Complex_I),
                                (4.0 + 1.0 * _Complex_I)};
        int ldc = 2;
        double _Complex work[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lwork = 2;
        int info = -1;

        zunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmlq_ applies a reflector from the left");
        ASSERT_EQ_DBL(creal(c[0]), -1.0, 1.0e-12, "zunmlq_ flips c(0,0) real part");
        ASSERT_EQ_DBL(cimag(c[0]), -1.0, 1.0e-12, "zunmlq_ flips c(0,0) imaginary part");
        ASSERT_EQ_DBL(creal(c[2]), -2.0, 1.0e-12, "zunmlq_ flips c(0,1) real part");
        ASSERT_EQ_DBL(cimag(c[2]), 2.0, 1.0e-12, "zunmlq_ flips c(0,1) imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zunmlq_basic();
    print_test_summary("zunmlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
