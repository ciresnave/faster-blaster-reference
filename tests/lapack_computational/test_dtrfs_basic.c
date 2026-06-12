/* Deterministic edge-case tests for dtrfs_. */
#include "../test_common.h"

extern void dtrfs_(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs,
                   const double *a, const int *lda, const double *b, const int *ldb, double *x, const int *ldx,
                   double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dtrfs_basic(void) {
    TEST_SUITE("dtrfs_ basic");

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double a[1] = {2.0};
        double b[1] = {4.0};
        double x[1] = {2.0};
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[1] = {0.0};
        int iwork[1] = {0};

        dtrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "dtrfs invalid uplo info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = -1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double a[1] = {2.0};
        double b[1] = {4.0};
        double x[1] = {2.0};
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[1] = {0.0};
        int iwork[1] = {0};

        dtrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-5, info, "dtrfs negative nrhs info");
    }

    TEST_CASE("short lda reports argument error");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldb = 2;
        int ldx = 2;
        int info = 0;
        double a[2] = {2.0, 0.0};
        double b[2] = {4.0, 3.0};
        double x[2] = {2.0, 1.5};
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};

        dtrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-7, info, "dtrfs short lda info");
    }

    TEST_CASE("n=0 quick return zeros error estimates");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {4.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};
        int iwork[1] = {0};

        dtrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtrfs n=0 info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "dtrfs n=0 forward error");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "dtrfs n=0 backward error");
    }

    TEST_CASE("1x1 exact triangular solve has zero refinement estimates");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {4.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};
        int iwork[1] = {0};

        dtrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtrfs info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "dtrfs forward error");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "dtrfs backward error");
    }

    TEST_CASE("1x1 inexact triangular solve reports nonzero bounds without mutating x");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double a[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};
        int iwork[1] = {0};

        dtrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtrfs inexact info");
        ASSERT_EQ_DBL(0.0, x[0], 1.0E-12, "dtrfs leaves x unchanged");
        ASSERT_EQ_DBL(2.0, ferr[0], 1.0E-12, "dtrfs forward bound");
        ASSERT_EQ_DBL(1.0, berr[0], 1.0E-12, "dtrfs backward bound");
    }
}

int main(void) {
    srand(42);
    test_dtrfs_basic();
    print_test_summary("dtrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
