/* Deterministic edge-case tests for ctrfs_. */
#include "../test_common.h"

extern void ctrfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                   float _Complex *work, float *rwork, int *info);

static void test_ctrfs_basic(void) {
    TEST_SUITE("ctrfs_ basic");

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
        float _Complex a[1] = {2.0F};
        float _Complex b[1] = {4.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        ctrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctrfs n=0 info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "ctrfs n=0 forward error");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "ctrfs n=0 backward error");
    }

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
        float _Complex a[1] = {2.0F};
        float _Complex b[1] = {4.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        ctrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "ctrfs invalid uplo info");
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
        float _Complex a[1] = {2.0F};
        float _Complex b[1] = {4.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        ctrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-5, info, "ctrfs negative nrhs info");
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
        float _Complex a[2] = {2.0F, 0.0F};
        float _Complex b[2] = {4.0F, 3.0F};
        float _Complex x[2] = {2.0F, 1.5F};
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        ctrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-7, info, "ctrfs short lda info");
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
        float _Complex a[1] = {2.0F};
        float _Complex b[1] = {4.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        ctrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctrfs info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "ctrfs forward error");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "ctrfs backward error");
    }
}

int main(void) {
    test_ctrfs_basic();
    print_test_summary("ctrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
