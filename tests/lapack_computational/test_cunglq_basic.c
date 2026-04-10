/* Deterministic tests for cunglq_. */
#include "../test_common.h"
#include <stdio.h>

extern void cunglq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);

static void test_cunglq_basic(void) {
    TEST_SUITE("cunglq_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        float _Complex a[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lda = 2;
        float _Complex tau[1] = {(0.0F + 0.0F * _Complex_I)};
        float _Complex work[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lwork = 2;
        int info = -1;

        cunglq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "cunglq_ rejects n < m");
    }

    TEST_CASE("Single reflector flips first row sign");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        float _Complex a[2] = {(7.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lda = 1;
        float _Complex tau[1] = {(2.0F + 0.0F * _Complex_I)};
        float _Complex work[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lwork = 2;
        int info = -1;

        cunglq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunglq_ builds a unitary row");
        ASSERT_EQ_FLT(crealf(a[0]), -1.0F, 1.0e-6F, "cunglq_ flips the first row entry");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "cunglq_ keeps the first row entry real");
        ASSERT_EQ_FLT(crealf(a[1]), 0.0F, 1.0e-6F, "cunglq_ keeps the tail zero");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 1.0e-6F, "cunglq_ keeps the tail imaginary part zero");
    }
}

int main(void) {
    srand(42);
    test_cunglq_basic();
    print_test_summary("cunglq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
