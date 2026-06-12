/* Deterministic edge-case tests for strfs_. */
#include "../test_common.h"

extern void strfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, float *a, int *lda,
                   float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork,
                   int *info);

static void test_strfs_basic(void) {
    TEST_SUITE("strfs_ basic");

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
        float a[1] = {2.0F};
        float b[1] = {4.0F};
        float x[1] = {2.0F};
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};

        strfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "strfs invalid uplo info");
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
        float a[1] = {2.0F};
        float b[1] = {4.0F};
        float x[1] = {2.0F};
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};

        strfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-5, info, "strfs negative nrhs info");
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
        float a[2] = {2.0F, 0.0F};
        float b[2] = {4.0F, 3.0F};
        float x[2] = {2.0F, 1.5F};
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};

        strfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-7, info, "strfs short lda info");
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
        float a[1] = {2.0F};
        float b[1] = {4.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};

        strfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "strfs n=0 info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "strfs n=0 forward error");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "strfs n=0 backward error");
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
        float a[1] = {2.0F};
        float b[1] = {4.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};

        strfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "strfs info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "strfs forward error");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "strfs backward error");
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
        float a[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};

        strfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "strfs inexact info");
        ASSERT_EQ_FLT(0.0F, x[0], 1.0E-6F, "strfs leaves x unchanged");
        ASSERT_EQ_FLT(2.0F, ferr[0], 1.0E-6F, "strfs forward bound");
        ASSERT_EQ_FLT(1.0F, berr[0], 1.0E-6F, "strfs backward bound");
    }
}

int main(void) {
    srand(42);
    test_strfs_basic();
    print_test_summary("strfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
