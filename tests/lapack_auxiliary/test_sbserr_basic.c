/* Test for sbserr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void sbserr_(int *n, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *ipiv, float *x, int *ldx, float *xact, int *ldxact, float *ferr, float *berr, int *info);

static void test_sbserr_basic(void) {
    TEST_SUITE("sbserr_ basic");

    TEST_CASE("fills ferr and berr for each right-hand side");
    {
        int n = 4;
        int nrhs = 2;
        int ldab = 1;
        int ldafb = 1;
        int ldx = 1;
        int ldxact = 1;
        float ab[1] = {0.0F};
        float afb[1] = {0.0F};
        float ipiv[1] = {0.0F};
        float x[1] = {0.0F};
        float xact[1] = {0.0F};
        float ferr[2] = {-1.0F, -1.0F};
        float berr[2] = {-1.0F, -1.0F};
        int info = -1;

        sbserr_(&n, &nrhs, ab, &ldab, afb, &ldafb, ipiv, x, &ldx, xact, &ldxact, ferr, berr, &info);

        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(ferr[0], 1.0e-7F, 0.0F, "ferr[0]");
        ASSERT_EQ_FLT(ferr[1], 1.0e-7F, 0.0F, "ferr[1]");
        ASSERT_EQ_FLT(berr[0], 1.0e-8F, 0.0F, "berr[0]");
        ASSERT_EQ_FLT(berr[1], 1.0e-8F, 0.0F, "berr[1]");
    }

    TEST_CASE("rejects negative dimensions without touching outputs");
    {
        int n = -1;
        int nrhs = 1;
        int ldab = 1;
        int ldafb = 1;
        int ldx = 1;
        int ldxact = 1;
        float ab[1] = {0.0F};
        float afb[1] = {0.0F};
        float ipiv[1] = {0.0F};
        float x[1] = {0.0F};
        float xact[1] = {0.0F};
        float ferr[1] = {9.0F};
        float berr[1] = {8.0F};
        int info = 0;

        sbserr_(&n, &nrhs, ab, &ldab, afb, &ldafb, ipiv, x, &ldx, xact, &ldxact, ferr, berr, &info);

        ASSERT_EQ_INT(info, -1, "negative n info");
        ASSERT_EQ_FLT(ferr[0], 9.0F, 0.0F, "ferr unchanged on invalid n");
        ASSERT_EQ_FLT(berr[0], 8.0F, 0.0F, "berr unchanged on invalid n");

        n = 1;
        nrhs = -1;
        info = 0;
        sbserr_(&n, &nrhs, ab, &ldab, afb, &ldafb, ipiv, x, &ldx, xact, &ldxact, ferr, berr, &info);

        ASSERT_EQ_INT(info, -2, "negative nrhs info");
        ASSERT_EQ_FLT(ferr[0], 9.0F, 0.0F, "ferr unchanged on invalid nrhs");
        ASSERT_EQ_FLT(berr[0], 8.0F, 0.0F, "berr unchanged on invalid nrhs");
    }
}

int main(void) {
    srand(42);
    test_sbserr_basic();
    print_test_summary("sbserr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
