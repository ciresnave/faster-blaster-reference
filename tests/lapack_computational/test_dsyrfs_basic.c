#include "../test_common.h"
#include <blas_reference.h>

static void test_dsyrfs_basic(void) {
    TEST_SUITE("dsyrfs_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double a[1] = {4.0};
        double af[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "dsyrfs rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double a[1] = {4.0};
        double af[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "dsyrfs rejects negative n");

        n = 1;
        nrhs = -1;
        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -3, "dsyrfs rejects negative nrhs");
    }

    TEST_CASE("Invalid leading dimensions are rejected");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        int iwork[2] = {0, 0};
        double a[4] = {4.0, 0.0, 0.0, 5.0};
        double af[4] = {4.0, 0.0, 0.0, 5.0};
        double b[2] = {8.0, 10.0};
        double x[2] = {2.0, 2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -5, "dsyrfs rejects too-small lda");

        lda = 2;
        ldaf = 1;
        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -7, "dsyrfs rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -10, "dsyrfs rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -12, "dsyrfs rejects too-small ldx");
    }

    TEST_CASE("Quick return zeros error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double a[1] = {0.0};
        double af[1] = {0.0};
        double b[1] = {0.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dsyrfs quick return info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dsyrfs quick return ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dsyrfs quick return berr");
    }

    TEST_CASE("Exact 1x1 diagonal solution reports zero error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double a[1] = {4.0};
        double af[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dsyrfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dsyrfs forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dsyrfs backward error");
    }

    TEST_CASE("Inexact 1x1 solution is corrected");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double a[1] = {4.0};
        double af[1] = {4.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dsyrfs correction info");
        ASSERT_EQ_DBL(x[0], 2.0, 1.0E-12, "dsyrfs corrects solution");
        ASSERT_EQ_DBL(ferr[0], 1.0, 1.0E-12, "dsyrfs reports full relative correction");
        ASSERT_EQ_DBL(berr[0], 1.0, 1.0E-12, "dsyrfs reports maximal backward error");
    }

    TEST_CASE("Singular factor solve is surfaced as failure");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double a[1] = {4.0};
        double af[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 1, "dsyrfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_dsyrfs_basic();
    print_test_summary("dsyrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
