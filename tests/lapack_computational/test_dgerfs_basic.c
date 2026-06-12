#include "../test_common.h"
#include <blas_reference.h>

static void test_dgerfs_basic(void) {
    TEST_SUITE("dgerfs_ basic");

    TEST_CASE("Rejects invalid TRANS");
    {
        char trans = 'Q';
        int n = 1;
        int nrhs = 1;
        double A[1] = {1.0};
        int lda = 1;
        double AF[1] = {1.0};
        int ldaf = 1;
        int ipiv[1] = {1};
        double B[1] = {1.0};
        int ldb = 1;
        double X[1] = {1.0};
        int ldx = 1;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-1, info, "dgerfs invalid TRANS info");
    }

    TEST_CASE("Rejects negative dimensions");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        double A[1] = {1.0};
        int lda = 1;
        double AF[1] = {1.0};
        int ldaf = 1;
        int ipiv[1] = {1};
        double B[1] = {1.0};
        int ldb = 1;
        double X[1] = {1.0};
        int ldx = 1;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-2, info, "dgerfs negative n info");
    }

    TEST_CASE("Rejects invalid leading dimensions");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        double A[2] = {1.0, 0.0};
        int lda = 1;
        double AF[4] = {1.0, 0.0, 0.0, 1.0};
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        double B[2] = {1.0, 1.0};
        int ldb = 2;
        double X[2] = {1.0, 1.0};
        int ldx = 2;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = 0;

        dgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-5, info, "dgerfs invalid lda info");
    }

    TEST_CASE("Quick return leaves error estimates untouched");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        double A[1] = {0.0};
        int lda = 1;
        double AF[1] = {0.0};
        int ldaf = 1;
        int ipiv[1] = {0};
        double B[1] = {0.0};
        int ldb = 1;
        double X[1] = {0.0};
        int ldx = 1;
        double ferr[1] = {1.25};
        double berr[1] = {2.5};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = -1;

        dgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "dgerfs n=0 info");
        ASSERT_EQ_DBL(ferr[0], 1.25, 0.0, "dgerfs n=0 ferr unchanged");
        ASSERT_EQ_DBL(berr[0], 2.5, 0.0, "dgerfs n=0 berr unchanged");
    }

    TEST_CASE("Exact residual gives zero error estimates");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        double A[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double AF[4] = {2.0, 0.0, 0.0, 4.0};
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        double B[2] = {2.0, 4.0};
        int ldb = 2;
        double X[2] = {1.0, 1.0};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "dgerfs exact solve info");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dgerfs exact berr");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dgerfs exact ferr");
    }

    TEST_CASE("Transpose path gives zero residual for exact solution");
    {
        char trans = 'T';
        int n = 2;
        int nrhs = 1;
        double A[4] = {1.0, 3.0, 2.0, 4.0};
        int lda = 2;
        double AF[4] = {1.0, 3.0, 2.0, 4.0};
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        double B[2] = {4.0, 6.0};
        int ldb = 2;
        double X[2] = {1.0, 1.0};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "dgerfs transpose solve info");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dgerfs transpose berr");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dgerfs transpose ferr");
    }

    TEST_CASE("Inexact solution produces positive error estimates");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        double A[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double AF[4] = {2.0, 0.0, 0.0, 4.0};
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        double B[2] = {2.0, 4.0};
        int ldb = 2;
        double X[2] = {0.0, 0.0};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, ipiv, B, &ldb, X, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "dgerfs inexact solve info");
        ASSERT_EQ_DBL(berr[0], 1.0, 1.0E-12, "dgerfs inexact berr");
        ASSERT_EQ_DBL(ferr[0], 1.0, 1.0E-12, "dgerfs inexact ferr");
    }
}

int main(void) {
    srand(42);
    test_dgerfs_basic();
    print_test_summary("dgerfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
