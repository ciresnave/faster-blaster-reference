/* Test for dgycon_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dgycon_(char *norm, int *n, double *a, int *lda, int *ipiv, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dgycon_basic(void) {
    TEST_SUITE("dgycon_ basic");

    TEST_CASE("computes the current reciprocal condition estimate from anorm");
    {
        char norm = '1';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {1, 2};
        double a[4] = {1.0, 0.0, 0.0, 1.0};
        double anorm = 4.0;
        double rcond = -1.0;
        double work[4] = {0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(rcond, 0.2, 1.0e-12, "rcond formula");
    }

    TEST_CASE("reports invalid size and norm inputs");
    {
        char norm = '1';
        int n = -1;
        int lda = 1;
        int ipiv[1] = {1};
        double a[1] = {1.0};
        double anorm = 1.0;
        double rcond = 7.0;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "negative n");

        n = 1;
        lda = 0;
        info = 0;
        dgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -4, "invalid lda");

        lda = 1;
        anorm = -1.0;
        info = 0;
        dgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -6, "negative anorm");
    }

    TEST_CASE("zero anorm returns zero reciprocal condition");
    {
        char norm = '1';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        double a[1] = {1.0};
        double anorm = 0.0;
        double rcond = -1.0;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = -1;

        dgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "zero anorm info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_dgycon_basic();
    print_test_summary("dgycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
