#include "../test_common.h"
#include <blas_reference.h>

static void test_ssyrfs_basic(void) {
    TEST_SUITE("ssyrfs_ basic");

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
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "ssyrfs rejects invalid uplo");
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
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "ssyrfs rejects negative n");

        n = 1;
        nrhs = -1;
        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -3, "ssyrfs rejects negative nrhs");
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
        float a[4] = {4.0F, 0.0F, 0.0F, 5.0F};
        float af[4] = {4.0F, 0.0F, 0.0F, 5.0F};
        float b[2] = {8.0F, 10.0F};
        float x[2] = {2.0F, 2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -5, "ssyrfs rejects too-small lda");

        lda = 2;
        ldaf = 1;
        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -7, "ssyrfs rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -10, "ssyrfs rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, -12, "ssyrfs rejects too-small ldx");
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
        float a[1] = {0.0F};
        float af[1] = {0.0F};
        float b[1] = {0.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "ssyrfs quick return info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "ssyrfs quick return ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "ssyrfs quick return berr");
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
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "ssyrfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "ssyrfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "ssyrfs backward error");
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
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "ssyrfs correction info");
        ASSERT_EQ_FLT(x[0], 2.0F, 1.0E-5F, "ssyrfs corrects solution");
        ASSERT_EQ_FLT(ferr[0], 1.0F, 1.0E-5F, "ssyrfs reports full relative correction");
        ASSERT_EQ_FLT(berr[0], 1.0F, 1.0E-5F, "ssyrfs reports maximal backward error");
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
        float a[1] = {4.0F};
        float af[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 1, "ssyrfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_ssyrfs_basic();
    print_test_summary("ssyrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
