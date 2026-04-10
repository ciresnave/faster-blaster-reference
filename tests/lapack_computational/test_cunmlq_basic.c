/* Deterministic tests for cunmlq_. */
#include "../test_common.h"
#include <stdio.h>

extern void cunmlq_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                    int *info);

static void test_cunmlq_basic(void) {
    TEST_SUITE("cunmlq_ basic");

    TEST_CASE("Zero tau leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float _Complex a[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lda = 1;
        float _Complex tau[1] = {(0.0F + 0.0F * _Complex_I)};
        float _Complex c[4] = {(1.0F + 1.0F * _Complex_I), (3.0F + 0.0F * _Complex_I), (2.0F - 2.0F * _Complex_I),
                               (4.0F + 1.0F * _Complex_I)};
        int ldc = 2;
        float _Complex work[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lwork = 2;
        int info = -1;

        cunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmlq_ accepts zero tau");
        ASSERT_EQ_FLT(crealf(c[0]), 1.0F, 1.0e-6F, "cunmlq_ leaves c(0,0) real part unchanged");
        ASSERT_EQ_FLT(cimagf(c[0]), 1.0F, 1.0e-6F, "cunmlq_ leaves c(0,0) imaginary part unchanged");
        ASSERT_EQ_FLT(crealf(c[2]), 2.0F, 1.0e-6F, "cunmlq_ leaves c(0,1) real part unchanged");
        ASSERT_EQ_FLT(cimagf(c[2]), -2.0F, 1.0e-6F, "cunmlq_ leaves c(0,1) imaginary part unchanged");
    }

    TEST_CASE("Single reflector flips first row");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float _Complex a[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lda = 1;
        float _Complex tau[1] = {(2.0F + 0.0F * _Complex_I)};
        float _Complex c[4] = {(1.0F + 1.0F * _Complex_I), (3.0F + 0.0F * _Complex_I), (2.0F - 2.0F * _Complex_I),
                               (4.0F + 1.0F * _Complex_I)};
        int ldc = 2;
        float _Complex work[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lwork = 2;
        int info = -1;

        cunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmlq_ applies a reflector from the left");
        ASSERT_EQ_FLT(crealf(c[0]), -1.0F, 1.0e-6F, "cunmlq_ flips c(0,0) real part");
        ASSERT_EQ_FLT(cimagf(c[0]), -1.0F, 1.0e-6F, "cunmlq_ flips c(0,0) imaginary part");
        ASSERT_EQ_FLT(crealf(c[2]), -2.0F, 1.0e-6F, "cunmlq_ flips c(0,1) real part");
        ASSERT_EQ_FLT(cimagf(c[2]), 2.0F, 1.0e-6F, "cunmlq_ flips c(0,1) imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cunmlq_basic();
    print_test_summary("cunmlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
