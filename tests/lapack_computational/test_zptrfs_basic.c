#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_zptrfs_basic(void) {
    TEST_SUITE("zptrfs_ basic");
    TEST_CASE("1x1 diagonal refinement estimates");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double d[1] = {9.0};
        double _Complex e[1] = {0.0};
        double df[1] = {9.0};
        double _Complex ef[1] = {0.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zptrfs_(&uplo, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zptrfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zptrfs forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zptrfs backward error");
    }

    TEST_CASE("2x2 coupled system reports nonzero residual-based estimates");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {cset(1.0, 1.0)};
        double df[2] = {4.0, 5.0};
        double _Complex ef[1] = {cset(1.0, 1.0)};
        double _Complex b[2] = {cset(5.0, 1.0), cset(10.0, -3.0)};
        double _Complex x[2] = {0.0, 0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};
        const double anorm = 5.0 + sqrt(2.0);
        const double expected_ferr = (anorm * anorm) / 18.0;

        zpttrf_(&n, df, ef, &info);
        ASSERT_EQ_INT(0, info, "zpttrf factorization info");

        info = -1;
        zptrfs_(&uplo, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zptrfs coupled info");
        ASSERT_EQ_DBL(berr[0], 1.0, 1.0E-12, "zptrfs coupled backward error");
        ASSERT_EQ_DBL(ferr[0], expected_ferr, 1.0E-12, "zptrfs coupled forward error");
    }
}

int main(void) {
    srand(42);
    test_zptrfs_basic();
    print_test_summary("zptrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
