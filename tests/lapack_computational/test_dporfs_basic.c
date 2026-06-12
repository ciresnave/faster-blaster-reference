#include "../test_common.h"
#include <blas_reference.h>

static void test_dporfs_basic(void) {
    TEST_SUITE("dporfs_ basic");

    TEST_CASE("n=0 quick return preserves error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 2;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {NAN};
        double af[1] = {NAN};
        double b[1] = {NAN};
        double x[1] = {NAN};
        double ferr[2] = {-1.0, -2.0};
        double berr[2] = {-1.0, -2.0};
        double work[1] = {0.0};

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dporfs n=0 info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dporfs n=0 forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dporfs n=0 backward error");
        ASSERT_EQ_DBL(ferr[1], 0.0, 1.0E-12, "dporfs n=0 forward error rhs1");
        ASSERT_EQ_DBL(berr[1], 0.0, 1.0E-12, "dporfs n=0 backward error rhs1");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        double a[1] = {4.0};
        double af[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "dporfs invalid uplo info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        double a[1] = {4.0};
        double af[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-3, info, "dporfs negative nrhs info");
    }

    TEST_CASE("negative n and short lda report argument errors");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        double a[4] = {4.0, 1.0, 1.0, 3.0};
        double af[4] = {4.0, 1.0, 1.0, 3.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-2, info, "dporfs negative n info");

        n = 2;
        lda = 1;
        info = 0;
        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-5, info, "dporfs short lda info");
    }

    TEST_CASE("short ldx reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        int iwork[2] = {0, 0};
        double a[4] = {4.0, 1.0, 1.0, 3.0};
        double af[4] = {2.0, 0.5, 0.0, 1.6583123951777};
        double b[2] = {1.0, 1.0};
        double x[2] = {1.0, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[6] = {0};

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-12, info, "dporfs short ldx info");
    }

    TEST_CASE("short ldaf and ldb report argument errors");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 1;
        int ldb = 2;
        int ldx = 2;
        int info = 0;
        int iwork[2] = {0, 0};
        double a[4] = {4.0, 1.0, 1.0, 3.0};
        double af[4] = {2.0, 0.5, 0.0, 1.6583123951777};
        double b[2] = {1.0, 1.0};
        double x[2] = {1.0, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[6] = {0.0};

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-7, info, "dporfs short ldaf info");

        ldaf = 2;
        ldb = 1;
        info = 0;
        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-10, info, "dporfs short ldb info");
    }

    TEST_CASE("1x1 diagonal refinement estimates");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {4.0};
        double af[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dporfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "dporfs forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "dporfs backward error");
    }

    TEST_CASE("2x2 lower refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        double a[4] = {4.0, 1.0, 1.0, 3.0};
        double af[4] = {4.0, 1.0, 1.0, 3.0};
        double b[2] = {5.0, 4.0};
        double x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dpotrf_(&uplo, &n, af, &ldaf, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "dporfs lower factorization info");

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dporfs lower info");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0E-12, "dporfs lower x0");
        ASSERT_EQ_DBL(x[1], 1.0, 1.0E-12, "dporfs lower x1");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "dporfs lower ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 9.0, 1.0E-12, "dporfs lower berr");
    }

    TEST_CASE("2x2 upper refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        double a[4] = {4.0, 1.0, 1.0, 3.0};
        double af[4] = {4.0, 1.0, 1.0, 3.0};
        double b[2] = {5.0, 4.0};
        double x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dpotrf_(&uplo, &n, af, &ldaf, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "dporfs upper factorization info");

        dporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dporfs upper info");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0E-12, "dporfs upper x0");
        ASSERT_EQ_DBL(x[1], 1.0, 1.0E-12, "dporfs upper x1");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "dporfs upper ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 9.0, 1.0E-12, "dporfs upper berr");
    }
}

int main(void) {
    srand(42);
    test_dporfs_basic();
    print_test_summary("dporfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
