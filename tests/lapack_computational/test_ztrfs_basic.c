/* Deterministic edge-case tests for ztrfs_. */
#include "../test_common.h"

extern void ztrfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
                   double _Complex *work, double *rwork, int *info);

static void test_ztrfs_basic(void) {
    TEST_SUITE("ztrfs_ basic");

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
        double _Complex a[1] = {2.0};
        double _Complex b[1] = {4.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        ztrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztrfs n=0 info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "ztrfs n=0 forward error");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "ztrfs n=0 backward error");
    }

    TEST_CASE("invalid trans reports argument error");
    {
        char uplo = 'U';
        char trans = 'X';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double _Complex a[1] = {2.0};
        double _Complex b[1] = {4.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        ztrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-2, info, "ztrfs invalid trans info");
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
        double _Complex a[1] = {2.0};
        double _Complex b[1] = {4.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        ztrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-5, info, "ztrfs negative nrhs info");
    }

    TEST_CASE("short ldx reports argument error");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        double _Complex a[4] = {2.0, 0.0, 1.0, 3.0};
        double _Complex b[2] = {4.0, 3.0};
        double _Complex x[2] = {1.5, 1.0};
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        ztrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-11, info, "ztrfs short ldx info");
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
        double _Complex a[1] = {2.0};
        double _Complex b[1] = {4.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        ztrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztrfs info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "ztrfs forward error");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "ztrfs backward error");
    }
}

int main(void) {
    test_ztrfs_basic();
    print_test_summary("ztrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
