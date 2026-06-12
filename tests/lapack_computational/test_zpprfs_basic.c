#include "../test_common.h"
#include <blas_reference.h>

static double make_zpprfs_expected_berr(void) {
    return 1.0 / (sqrt(26.0) + 3.0 + sqrt(2.0));
}

static void test_zpprfs_basic(void) {
    TEST_SUITE("zpprfs_ basic");

    TEST_CASE("n=0 quick return preserves error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double _Complex ap[1] = {9.0};
        double _Complex afp[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zpprfs n=0 info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zpprfs n=0 forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zpprfs n=0 backward error");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double _Complex ap[1] = {9.0};
        double _Complex afp[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "zpprfs invalid uplo info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double _Complex ap[1] = {9.0};
        double _Complex afp[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-3, info, "zpprfs negative nrhs info");
    }

    TEST_CASE("short ldx reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        double _Complex ap[3] = {9.0, 1.0, 8.0};
        double _Complex afp[3] = {9.0, 1.0, 8.0};
        double _Complex b[2] = {1.0, 1.0};
        double _Complex x[2] = {1.0, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-9, info, "zpprfs short ldx info");
    }

    TEST_CASE("1x1 diagonal refinement estimates");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double _Complex ap[1] = {9.0};
        double _Complex afp[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zpprfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zpprfs forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zpprfs backward error");
    }

    TEST_CASE("2x2 lower packed Hermitian refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        double _Complex ap[3] = {4.0, 1.0 - (1.0 * _Complex_I), 3.0};
        double _Complex afp[3] = {4.0, 1.0 - (1.0 * _Complex_I), 3.0};
        double _Complex b[2] = {5.0 + (1.0 * _Complex_I), 4.0 - (1.0 * _Complex_I)};
        double _Complex x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zpptrf_(&uplo, &n, afp, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "zpprfs lower factorization info");

        zpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zpprfs lower refinement info");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zpprfs lower x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0E-12, "zpprfs lower x1 real");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "zpprfs lower ferr");
        ASSERT_EQ_DBL(berr[0], make_zpprfs_expected_berr(), 1.0E-12, "zpprfs lower berr");
    }

    TEST_CASE("2x2 upper packed Hermitian refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        double _Complex ap[3] = {4.0, 1.0 + (1.0 * _Complex_I), 3.0};
        double _Complex afp[3] = {4.0, 1.0 + (1.0 * _Complex_I), 3.0};
        double _Complex b[2] = {5.0 + (1.0 * _Complex_I), 4.0 - (1.0 * _Complex_I)};
        double _Complex x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zpptrf_(&uplo, &n, afp, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "zpprfs upper factorization info");

        zpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zpprfs upper refinement info");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zpprfs upper x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0E-12, "zpprfs upper x1 real");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "zpprfs upper ferr");
        ASSERT_EQ_DBL(berr[0], make_zpprfs_expected_berr(), 1.0E-12, "zpprfs upper berr");
    }

    TEST_CASE("singular packed Hermitian positive-definite correction solve is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double _Complex ap[1] = {4.0};
        double _Complex afp[1] = {0.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(1, info, "zpprfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_zpprfs_basic();
    print_test_summary("zpprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
