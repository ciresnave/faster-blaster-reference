/* Deterministic tests for cgelqf_. */
#include "../test_common.h"
#include <stdio.h>

extern void cgelqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
                    int *info);

static void test_cgelqf_basic(void) {
    TEST_SUITE("cgelqf_ basic");

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        float _Complex a[2] = {1.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I};
        int lda = 1;
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int lwork = 1;
        int info = -1;

        cgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "cgelqf_ reports invalid lda");
    }

    TEST_CASE("Positive scalar leaves tau zero");
    {
        int m = 1;
        int n = 1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        int lda = 1;
        float _Complex tau[1] = {9.0F + 3.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int lwork = 1;
        int info = -1;

        cgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgelqf_ handles 1x1 input");
        ASSERT_EQ_FLT(crealf(a[0]), 2.0F, 1.0e-6F, "cgelqf_ keeps positive scalar diagonal");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "cgelqf_ keeps positive scalar imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-6F, "cgelqf_ sets tau real part to zero");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-6F, "cgelqf_ sets tau imaginary part to zero");
    }
}

int main(void) {
    srand(42);
    test_cgelqf_basic();
    print_test_summary("cgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
