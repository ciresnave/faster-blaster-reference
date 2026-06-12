/* Test for zpcon_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_zpcon_basic(void) {
    TEST_SUITE("zpcon_ basic");

    TEST_CASE("computes the current reciprocal condition estimate");
    {
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {2.0, 0.0, 4.0};
        int ipiv[2] = {1, 2};
        double anorm = 8.0;
        double rcond = 0.0;
        double _Complex work[2] = {0};
        double rwork[2] = {0.0, 0.0};
        int info = -1;

        zpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(rcond, 0.25, 1.0e-12, "rcond");
    }

    TEST_CASE("reports invalid inputs and handles zero size, zero norm, and zero diagonal");
    {
        char uplo = 'X';
        int n = 1;
        double _Complex ap[3] = {2.0, 0.0, 0.0};
        int ipiv[1] = {1};
        double anorm = 2.0;
        double rcond = -1.0;
        double _Complex work[2] = {0};
        double rwork[2] = {0.0, 0.0};
        int info = 0;

        zpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, -1, "invalid uplo info");

        uplo = 'L';
        n = -1;
        info = 0;
        zpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, -2, "negative n info");

        n = 1;
        anorm = -1.0;
        info = 0;
        zpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, -5, "negative anorm info");

        n = 0;
        anorm = 1.0;
        rcond = 0.0;
        info = -1;
        zpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
        ASSERT_EQ_DBL(rcond, 1.0, 0.0, "zero size rcond");

        n = 1;
        anorm = 0.0;
        rcond = -1.0;
        info = 0;
        zpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zero anorm info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zero anorm rcond");

        anorm = 2.0;
        ap[0] = 0.0;
        rcond = -1.0;
        info = 0;
        zpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zero diagonal info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zero diagonal rcond");
    }
}

int main(void) {
    srand(42);
    test_zpcon_basic();
    print_test_summary("zpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
