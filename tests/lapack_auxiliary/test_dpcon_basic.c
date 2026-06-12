/* Test for dpcon_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dpcon_(char *uplo, int *n, double *ap, int *ipiv, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dpcon_basic(void) {
    TEST_SUITE("dpcon_ basic");

    TEST_CASE("computes the current reciprocal condition estimate");
    {
        char uplo = 'U';
        int n = 2;
        double ap[3] = {2.0, 0.0, 4.0};
        int ipiv[2] = {1, 2};
        double anorm = 6.0;
        double rcond = 0.0;
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(rcond, 2.0 / 9.0, 1.0e-12, "rcond");
    }

    TEST_CASE("reports invalid inputs and handles zero or non-positive norms");
    {
        char uplo = 'L';
        int n = -1;
        double ap[1] = {1.0};
        int ipiv[1] = {1};
        double anorm = 3.0;
        double rcond = 7.0;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "negative n info");

        n = 1;
        info = 0;
        dpcon_(&uplo, &n, NULL, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -1, "null ap info");

        n = 0;
        info = -1;
        rcond = 0.0;
        dpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
        ASSERT_EQ_DBL(rcond, 1.0, 0.0, "zero size rcond");

        n = 1;
        anorm = 0.0;
        rcond = -1.0;
        dpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_dpcon_basic();
    print_test_summary("dpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
