/* Deterministic tests for cgelq2_. */
#include "../test_common.h"

extern void cgelq2_(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);

static void test_cgelq2_basic(void) {
    TEST_SUITE("cgelq2_ basic");

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        float _Complex a[2] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I)};
        int lda = 1;
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        int info = -1;

        cgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -4, "cgelq2_ reports invalid lda");
    }

    TEST_CASE("Quick return keeps info zero");
    {
        int m = 0;
        int n = 2;
        float _Complex a[1] = {7.0F + (0.0F * _Complex_I)};
        int lda = 1;
        float _Complex tau[1] = {3.0F + (1.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        int info = -1;

        cgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "cgelq2_ quick return succeeds");
    }

    TEST_CASE("Negative scalar generates a reflector");
    {
        int m = 1;
        int n = 1;
        float _Complex a[1] = {-2.0F + (0.0F * _Complex_I)};
        int lda = 1;
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        int info = -1;

        cgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "cgelq2_ handles 1x1 negative input");
        ASSERT_EQ_FLT(crealf(a[0]), 2.0F, 1.0e-6F, "cgelq2_ stores beta on the diagonal");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "cgelq2_ keeps diagonal imaginary part zero");
        ASSERT_EQ_FLT(crealf(tau[0]), 2.0F, 1.0e-6F, "cgelq2_ computes expected real tau");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-6F, "cgelq2_ computes zero imaginary tau");
    }
}

int main(void) {
    srand(42);
    test_cgelq2_basic();
    print_test_summary("cgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
