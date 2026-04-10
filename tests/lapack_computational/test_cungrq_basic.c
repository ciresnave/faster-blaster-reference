/* Deterministic tests for cungrq_. */
#include "../test_common.h"

extern void cungrq_(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);

static void test_cungrq_basic(void) {
    TEST_SUITE("cungrq_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int lwork = 1;
        int info = 0;
        float _Complex a[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        cungrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "cungrq_ rejects n < m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = -1;
        int info = -1;
        float _Complex a[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        cungrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cungrq_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cungrq_ workspace query returns positive size");
    }

    TEST_CASE("Single reflector generates expected row");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[2] = {1.0F + 0.0F * _Complex_I, -1.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        cungrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cungrq_ builds Q from one reflector");
        ASSERT_EQ_FLT(crealf(a[0]), -1.0F, 1.0e-6F, "cungrq_ updates first entry real part");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "cungrq_ updates first entry imaginary part");
        ASSERT_EQ_FLT(crealf(a[1]), 0.0F, 1.0e-6F, "cungrq_ zeroes final entry real part");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 1.0e-6F, "cungrq_ zeroes final entry imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cungrq_basic();
    print_test_summary("cungrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
