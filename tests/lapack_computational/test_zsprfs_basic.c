#include "../test_common.h"
#include <blas_reference.h>

static void test_zsprfs_basic(void) {
    TEST_SUITE("zsprfs_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {4.0};
        double _Complex afp[1] = {4.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-1, info, "zsprfs invalid uplo info");

        uplo = 'U';
        n = -1;
        info = 0;
        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-2, info, "zsprfs negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-3, info, "zsprfs negative nrhs info");

        nrhs = 1;
        ldb = 0;
        info = 0;
        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-8, info, "zsprfs short ldb info");

        ldb = 1;
        ldx = 0;
        info = 0;
        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-10, info, "zsprfs short ldx info");
    }

    TEST_CASE("n=0 clears active ferr and berr entries");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 2;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {1.0};
        double _Complex afp[1] = {1.0};
        double _Complex b[2] = {2.0, 3.0};
        double _Complex x[2] = {4.0, 5.0};
        double ferr[2] = {-1.0, -1.0};
        double berr[2] = {-2.0, -2.0};
        double _Complex work[1] = {6.0};
        double rwork[1] = {7.0};

        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zsprfs zero-size info");
        ASSERT_EQ_DBL(0.0, ferr[0], 0.0, "zsprfs zero-size ferr[0]");
        ASSERT_EQ_DBL(0.0, ferr[1], 0.0, "zsprfs zero-size ferr[1]");
        ASSERT_EQ_DBL(0.0, berr[0], 0.0, "zsprfs zero-size berr[0]");
        ASSERT_EQ_DBL(0.0, berr[1], 0.0, "zsprfs zero-size berr[1]");
        ASSERT_EQ_DBL(4.0, creal(x[0]), 0.0, "zsprfs zero-size preserves x[0]");
    }

    TEST_CASE("1x1 packed complex symmetric refinement estimates");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {4.0};
        double _Complex afp[1] = {4.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zsprfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zsprfs forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zsprfs backward error");
    }

    TEST_CASE("2x2 upper packed refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {4.0, 1.0, 3.0};
        double _Complex afp[3] = {11.0 / 3.0, 1.0 / 3.0, 3.0};
        double _Complex b[2] = {5.0, 4.0};
        double _Complex x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zsprfs upper info");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zsprfs upper x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0E-12, "zsprfs upper x1 real");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "zsprfs upper ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 9.0, 1.0E-12, "zsprfs upper berr");
    }

    TEST_CASE("2x2 lower packed refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {4.0, 1.0, 3.0};
        double _Complex afp[3] = {4.0, 0.25, 2.75};
        double _Complex b[2] = {5.0, 4.0};
        double _Complex x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zsprfs lower info");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zsprfs lower x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0E-12, "zsprfs lower x1 real");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "zsprfs lower ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 9.0, 1.0E-12, "zsprfs lower berr");
    }

    TEST_CASE("singular packed symmetric correction solve is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {4.0};
        double _Complex afp[1] = {0.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(1, info, "zsprfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_zsprfs_basic();
    print_test_summary("zsprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
