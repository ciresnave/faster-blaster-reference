#include "../test_common.h"
#include <blas_reference.h>

static void test_sgerfs_basic(void) {
    TEST_SUITE("sgerfs_ basic");

    TEST_CASE("Rejects invalid TRANS");
    {
        char trans = 'Q';
        int n = 1;
        int nrhs = 1;
        float A[1] = {1.0F};
        int lda = 1;
        float AF[1] = {1.0F};
        int ldaf = 1;
        int ipiv[1] = {1};
        float B[1] = {1.0F};
        int ldb = 1;
        float X[1] = {1.0F};
        int ldx = 1;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        sgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-1, info, "sgerfs invalid TRANS info");
    }

    TEST_CASE("Rejects negative dimensions");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        float A[1] = {1.0F};
        int lda = 1;
        float AF[1] = {1.0F};
        int ldaf = 1;
        int ipiv[1] = {1};
        float B[1] = {1.0F};
        int ldb = 1;
        float X[1] = {1.0F};
        int ldx = 1;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        sgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-2, info, "sgerfs negative n info");
    }

    TEST_CASE("Rejects invalid leading dimensions");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        float A[2] = {1.0F, 0.0F};
        int lda = 1;
        float AF[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        float B[2] = {1.0F, 1.0F};
        int ldb = 2;
        float X[2] = {1.0F, 1.0F};
        int ldx = 2;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = 0;

        sgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-5, info, "sgerfs invalid lda info");
    }

    TEST_CASE("Quick return leaves error estimates untouched");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        float A[1] = {0.0F};
        int lda = 1;
        float AF[1] = {0.0F};
        int ldaf = 1;
        int ipiv[1] = {0};
        float B[1] = {0.0F};
        int ldb = 1;
        float X[1] = {0.0F};
        int ldx = 1;
        float ferr[1] = {1.25F};
        float berr[1] = {2.5F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -1;

        sgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "sgerfs n=0 info");
        ASSERT_EQ_FLT(ferr[0], 1.25F, 0.0F, "sgerfs n=0 ferr unchanged");
        ASSERT_EQ_FLT(berr[0], 2.5F, 0.0F, "sgerfs n=0 berr unchanged");
    }

    TEST_CASE("Exact residual gives zero error estimates");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        float A[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int lda = 2;
        float AF[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        float B[2] = {2.0F, 4.0F};
        int ldb = 2;
        float X[2] = {1.0F, 1.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        sgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "sgerfs exact solve info");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-6F, "sgerfs exact berr");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-6F, "sgerfs exact ferr");
    }

    TEST_CASE("Transpose path gives zero residual for exact solution");
    {
        char trans = 'T';
        int n = 2;
        int nrhs = 1;
        float A[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float AF[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        float B[2] = {4.0F, 6.0F};
        int ldb = 2;
        float X[2] = {1.0F, 1.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        sgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "sgerfs transpose solve info");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-6F, "sgerfs transpose berr");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-6F, "sgerfs transpose ferr");
    }

    TEST_CASE("Inexact solution produces positive error estimates");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        float A[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int lda = 2;
        float AF[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        float B[2] = {2.0F, 4.0F};
        int ldb = 2;
        float X[2] = {0.0F, 0.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        sgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "sgerfs inexact solve info");
        ASSERT_EQ_FLT(berr[0], 1.0F, 1.0E-6F, "sgerfs inexact berr");
        ASSERT_EQ_FLT(ferr[0], 1.0F, 1.0E-6F, "sgerfs inexact ferr");
    }
}

int main(void) {
    srand(42);
    test_sgerfs_basic();
    print_test_summary("sgerfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
