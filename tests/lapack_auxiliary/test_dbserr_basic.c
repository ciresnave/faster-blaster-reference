/* Test for dbserr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dbserr_(int *n, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *ipiv, double *x, int *ldx, double *xact, int *ldxact, double *ferr, double *berr, int *info);

static void test_dbserr_basic(void) {
    TEST_SUITE("dbserr_ basic");

    TEST_CASE("fills ferr and berr for each right-hand side");
    {
        int n = 4;
        int nrhs = 2;
        int ldab = 1;
        int ldafb = 1;
        int ldx = 1;
        int ldxact = 1;
        double ab[1] = {0.0};
        double afb[1] = {0.0};
        double ipiv[1] = {0.0};
        double x[1] = {0.0};
        double xact[1] = {0.0};
        double ferr[2] = {-1.0, -1.0};
        double berr[2] = {-1.0, -1.0};
        int info = -1;

        dbserr_(&n, &nrhs, ab, &ldab, afb, &ldafb, ipiv, x, &ldx, xact, &ldxact, ferr, berr, &info);

        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(ferr[0], 1.0e-7, 0.0, "ferr[0]");
        ASSERT_EQ_DBL(ferr[1], 1.0e-7, 0.0, "ferr[1]");
        ASSERT_EQ_DBL(berr[0], 1.0e-8, 0.0, "berr[0]");
        ASSERT_EQ_DBL(berr[1], 1.0e-8, 0.0, "berr[1]");
    }

    TEST_CASE("rejects negative dimensions without touching outputs");
    {
        int n = -1;
        int nrhs = 1;
        int ldab = 1;
        int ldafb = 1;
        int ldx = 1;
        int ldxact = 1;
        double ab[1] = {0.0};
        double afb[1] = {0.0};
        double ipiv[1] = {0.0};
        double x[1] = {0.0};
        double xact[1] = {0.0};
        double ferr[1] = {9.0};
        double berr[1] = {8.0};
        int info = 0;

        dbserr_(&n, &nrhs, ab, &ldab, afb, &ldafb, ipiv, x, &ldx, xact, &ldxact, ferr, berr, &info);

        ASSERT_EQ_INT(info, -1, "negative n info");
        ASSERT_EQ_DBL(ferr[0], 9.0, 0.0, "ferr unchanged on invalid n");
        ASSERT_EQ_DBL(berr[0], 8.0, 0.0, "berr unchanged on invalid n");

        n = 1;
        nrhs = -1;
        info = 0;
        dbserr_(&n, &nrhs, ab, &ldab, afb, &ldafb, ipiv, x, &ldx, xact, &ldxact, ferr, berr, &info);

        ASSERT_EQ_INT(info, -2, "negative nrhs info");
        ASSERT_EQ_DBL(ferr[0], 9.0, 0.0, "ferr unchanged on invalid nrhs");
        ASSERT_EQ_DBL(berr[0], 8.0, 0.0, "berr unchanged on invalid nrhs");
    }
}

int main(void) {
    srand(42);
    test_dbserr_basic();
    print_test_summary("dbserr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
