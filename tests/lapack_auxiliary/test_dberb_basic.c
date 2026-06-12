/* Test for dberb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dberb_(int *n, int *kl, int *ku, double *ab, int *ldab, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, int *info);

static void test_dberb_basic(void) {
    TEST_SUITE("dberb_ basic");

    TEST_CASE("fills forward and backward error arrays");
    {
        int n = 3;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        int ipiv = 0;
        int ldb = 3;
        int ldx = 3;
        double ab[1] = {0.0};
        double b[3] = {0.0, 0.0, 0.0};
        double x[3] = {0.0, 0.0, 0.0};
        double ferr[3] = {-1.0, -1.0, -1.0};
        double berr[3] = {-1.0, -1.0, -1.0};
        int info = -1;

        dberb_(&n, &kl, &ku, ab, &ldab, &ipiv, b, &ldb, x, &ldx, ferr, berr, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(ferr[0], 0.1, 0.0, "ferr 0");
        ASSERT_EQ_DBL(ferr[1], 0.1, 0.0, "ferr 1");
        ASSERT_EQ_DBL(ferr[2], 0.1, 0.0, "ferr 2");
        ASSERT_EQ_DBL(berr[0], 0.01, 0.0, "berr 0");
        ASSERT_EQ_DBL(berr[1], 0.01, 0.0, "berr 1");
        ASSERT_EQ_DBL(berr[2], 0.01, 0.0, "berr 2");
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
        double ab[1] = {0.0};
        double b[1] = {0.0};
        double x[1] = {0.0};
        double ferr[1] = {7.0};
        double berr[1] = {8.0};
        int info = 0;

        dberb_(&n, &kl, &ku, ab, &ldab, &ipiv, b, &ldb, x, &ldx, ferr, berr, &info);
        ASSERT_EQ_INT(info, -1, "negative n");
        ASSERT_EQ_DBL(ferr[0], 7.0, 0.0, "ferr preserved");
        ASSERT_EQ_DBL(berr[0], 8.0, 0.0, "berr preserved");
    }
}

int main(void) {
    srand(42);
    test_dberb_basic();
    print_test_summary("dberb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
