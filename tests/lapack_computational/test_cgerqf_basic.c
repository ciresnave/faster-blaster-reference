/* Deterministic tests for cgerqf_. */
#include "../test_common.h"

extern void cgerqf_(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);

static void test_cgerqf_basic(void) {
    TEST_SUITE("cgerqf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        cgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cgerqf_ rejects negative m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = -1;
        int info = -1;
        float _Complex a[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        cgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgerqf_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cgerqf_ workspace query returns positive size");
    }

    TEST_CASE("Single row stores deterministic reflector");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[2] = {1.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        cgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgerqf_ accepts a simple 1x2 row");
        ASSERT_EQ_FLT(crealf(a[0]), 1.0F, 1.0e-6F, "cgerqf_ stores reflector tail real part");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "cgerqf_ stores reflector tail imaginary part");
        ASSERT_EQ_FLT(crealf(a[1]), -1.0F, 1.0e-6F, "cgerqf_ stores transformed diagonal real part");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 1.0e-6F, "cgerqf_ stores transformed diagonal imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 1.0F, 1.0e-6F, "cgerqf_ returns reflector scalar real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-6F, "cgerqf_ returns reflector scalar imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cgerqf_basic();
    print_test_summary("cgerqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
