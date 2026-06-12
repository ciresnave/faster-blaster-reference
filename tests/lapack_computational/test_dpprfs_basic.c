#include "../test_common.h"
#include <blas_reference.h>

static void test_dpprfs_basic(void) {
    TEST_SUITE("dpprfs_ basic");

    TEST_CASE("n=0 quick return preserves error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        double ap[1] = {NAN};
        double afp[1] = {NAN};
        double b[1] = {NAN};
        double x[1] = {NAN};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpprfs n=0 info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dpprfs n=0 forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dpprfs n=0 backward error");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        double ap[1] = {4.0};
        double afp[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "dpprfs invalid uplo info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        double ap[1] = {4.0};
        double afp[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-3, info, "dpprfs negative nrhs info");
    }

    TEST_CASE("short ldx reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        int iwork[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {4.0, 1.0, 3.0};
        double b[2] = {1.0, 1.0};
        double x[2] = {1.0, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[6] = {0};

        dpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-9, info, "dpprfs short ldx info");
    }

    TEST_CASE("1x1 diagonal refinement estimates");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        double ap[1] = {4.0};
        double afp[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpprfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dpprfs forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dpprfs backward error");
    }

    TEST_CASE("2x2 lower packed refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {4.0, 1.0, 3.0};
        double b[2] = {5.0, 4.0};
        double x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dpptrf_(&uplo, &n, afp, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "dpprfs lower factorization info");

        dpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpprfs lower info");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0E-12, "dpprfs lower x0");
        ASSERT_EQ_DBL(x[1], 1.0, 1.0E-12, "dpprfs lower x1");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "dpprfs lower ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 9.0, 1.0E-12, "dpprfs lower berr");
    }

    TEST_CASE("2x2 upper packed refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {4.0, 1.0, 3.0};
        double b[2] = {5.0, 4.0};
        double x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dpptrf_(&uplo, &n, afp, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "dpprfs upper factorization info");

        dpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpprfs upper info");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0E-12, "dpprfs upper x0");
        ASSERT_EQ_DBL(x[1], 1.0, 1.0E-12, "dpprfs upper x1");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "dpprfs upper ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 9.0, 1.0E-12, "dpprfs upper berr");
    }

    TEST_CASE("singular packed positive-definite correction solve is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        double ap[1] = {4.0};
        double afp[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(1, info, "dpprfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_dpprfs_basic();
    print_test_summary("dpprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
