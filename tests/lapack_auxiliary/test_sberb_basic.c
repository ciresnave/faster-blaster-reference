/* Test for sberb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void sberb_(int *n, int *kl, int *ku, float *ab, int *ldab, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, int *info);

static void test_sberb_basic(void) {
    TEST_SUITE("sberb_ basic");

    TEST_CASE("fills forward and backward error arrays");
    {
        int n = 3;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        int ipiv = 0;
        int ldb = 3;
        int ldx = 3;
        float ab[1] = {0.0F};
        float b[3] = {0.0F, 0.0F, 0.0F};
        float x[3] = {0.0F, 0.0F, 0.0F};
        float ferr[3] = {-1.0F, -1.0F, -1.0F};
        float berr[3] = {-1.0F, -1.0F, -1.0F};
        int info = -1;

        sberb_(&n, &kl, &ku, ab, &ldab, &ipiv, b, &ldb, x, &ldx, ferr, berr, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(ferr[0], 0.1F, 0.0F, "ferr 0");
        ASSERT_EQ_FLT(ferr[1], 0.1F, 0.0F, "ferr 1");
        ASSERT_EQ_FLT(ferr[2], 0.1F, 0.0F, "ferr 2");
        ASSERT_EQ_FLT(berr[0], 0.01F, 0.0F, "berr 0");
        ASSERT_EQ_FLT(berr[1], 0.01F, 0.0F, "berr 1");
        ASSERT_EQ_FLT(berr[2], 0.01F, 0.0F, "berr 2");
    }

    TEST_CASE("reports invalid dimensions without touching outputs");
    {
        int n = -1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        int ipiv = 0;
        int ldb = 1;
        int ldx = 1;
        float ab[1] = {0.0F};
        float b[1] = {0.0F};
        float x[1] = {0.0F};
        float ferr[1] = {7.0F};
        float berr[1] = {8.0F};
        int info = 0;

        sberb_(&n, &kl, &ku, ab, &ldab, &ipiv, b, &ldb, x, &ldx, ferr, berr, &info);
        ASSERT_EQ_INT(info, -1, "negative n");
        ASSERT_EQ_FLT(ferr[0], 7.0F, 0.0F, "ferr preserved");
        ASSERT_EQ_FLT(berr[0], 8.0F, 0.0F, "berr preserved");
    }
}

int main(void) {
    srand(42);
    test_sberb_basic();
    print_test_summary("sberb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
