/* Test for dtprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void test_dtprfs_basic(void) {
    TEST_SUITE("dtprfs_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = -1;
        int nrhs = 1;
        double ap[1] = {1.0};
        double b[1] = {2.0};
        int ldb = 1;
        double x[1] = {3.0};
        int ldx = 1;
        double ferr[1] = {4.0};
        double berr[1] = {5.0};
        double work[1] = {6.0};
        int iwork[1] = {0};
        int info = 0;

        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-4, info, "dtprfs_ negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-5, info, "dtprfs_ negative nrhs info");

        nrhs = 1;
        ldb = 0;
        info = 0;
        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-8, info, "dtprfs_ short ldb info");

        ldb = 1;
        ldx = 0;
        info = 0;
        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-10, info, "dtprfs_ short ldx info");
    }

    TEST_CASE("zero-size input clears active ferr and berr entries");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int nrhs = 2;
        double ap[1] = {1.0};
        double b[2] = {2.0, 3.0};
        int ldb = 1;
        double x[2] = {4.0, 5.0};
        int ldx = 1;
        double ferr[2] = {-1.0, -1.0};
        double berr[2] = {-2.0, -2.0};
        double work[1] = {6.0};
        int iwork[1] = {7};
        int info = -1;

        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtprfs_ zero-size info");
        ASSERT_EQ_DBL(0.0, ferr[0], 0.0, "dtprfs_ zero-size ferr[0]");
        ASSERT_EQ_DBL(0.0, ferr[1], 0.0, "dtprfs_ zero-size ferr[1]");
        ASSERT_EQ_DBL(0.0, berr[0], 0.0, "dtprfs_ zero-size berr[0]");
        ASSERT_EQ_DBL(0.0, berr[1], 0.0, "dtprfs_ zero-size berr[1]");
        ASSERT_EQ_DBL(4.0, x[0], 0.0, "dtprfs_ zero-size preserves x[0]");
    }

    TEST_CASE("exact upper-triangular non-transposed solution reports zero error");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        double ap[3] = {2.0, 1.0, 4.0};
        double b[2] = {4.0, 8.0};
        int ldb = 2;
        double x[2] = {1.0, 2.0};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtprfs_ upper exact info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0e-12, "dtprfs_ upper exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0e-12, "dtprfs_ upper exact berr");
    }

    TEST_CASE("exact lower-triangular non-transposed solution reports zero error");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        double ap[3] = {2.0, 3.0, 4.0};
        double b[2] = {2.0, 11.0};
        int ldb = 2;
        double x[2] = {1.0, 2.0};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtprfs_ lower exact info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0e-12, "dtprfs_ lower exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0e-12, "dtprfs_ lower exact berr");
    }

    TEST_CASE("exact upper-triangular transposed solution reports zero error");
    {
        char uplo = 'U';
        char trans = 'T';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        double ap[3] = {2.0, 1.0, 4.0};
        double b[2] = {2.0, 9.0};
        int ldb = 2;
        double x[2] = {1.0, 2.0};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtprfs_ upper trans exact info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0e-12, "dtprfs_ upper trans exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0e-12, "dtprfs_ upper trans exact berr");
    }

    TEST_CASE("exact lower-triangular transposed solution reports zero error");
    {
        char uplo = 'L';
        char trans = 'T';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        double ap[3] = {2.0, 3.0, 4.0};
        double b[2] = {8.0, 8.0};
        int ldb = 2;
        double x[2] = {1.0, 2.0};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtprfs_ lower trans exact info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0e-12, "dtprfs_ lower trans exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0e-12, "dtprfs_ lower trans exact berr");
    }

    TEST_CASE("singular packed triangular correction solve is surfaced as failure");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        double ap[1] = {0.0};
        double b[1] = {8.0};
        int ldb = 1;
        double x[1] = {0.0};
        int ldx = 1;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = -1;

        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(1, info, "dtprfs_ propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_dtprfs_basic();
    print_test_summary("dtprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
