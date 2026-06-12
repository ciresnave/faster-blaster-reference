/* Test for stprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void test_stprfs_basic(void) {
    TEST_SUITE("stprfs_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = -1;
        int nrhs = 1;
        float ap[1] = {1.0F};
        float b[1] = {2.0F};
        int ldb = 1;
        float x[1] = {3.0F};
        int ldx = 1;
        float ferr[1] = {4.0F};
        float berr[1] = {5.0F};
        float work[1] = {6.0F};
        int iwork[1] = {0};
        int info = 0;

        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-4, info, "stprfs_ negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-5, info, "stprfs_ negative nrhs info");

        nrhs = 1;
        ldb = 0;
        info = 0;
        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-8, info, "stprfs_ short ldb info");

        ldb = 1;
        ldx = 0;
        info = 0;
        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-10, info, "stprfs_ short ldx info");
    }

    TEST_CASE("zero-size input clears active ferr and berr entries");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int nrhs = 2;
        float ap[1] = {1.0F};
        float b[2] = {2.0F, 3.0F};
        int ldb = 1;
        float x[2] = {4.0F, 5.0F};
        int ldx = 1;
        float ferr[2] = {-1.0F, -1.0F};
        float berr[2] = {-2.0F, -2.0F};
        float work[1] = {6.0F};
        int iwork[1] = {7};
        int info = -1;

        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "stprfs_ zero-size info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 0.0F, "stprfs_ zero-size ferr[0]");
        ASSERT_EQ_FLT(0.0F, ferr[1], 0.0F, "stprfs_ zero-size ferr[1]");
        ASSERT_EQ_FLT(0.0F, berr[0], 0.0F, "stprfs_ zero-size berr[0]");
        ASSERT_EQ_FLT(0.0F, berr[1], 0.0F, "stprfs_ zero-size berr[1]");
        ASSERT_EQ_FLT(4.0F, x[0], 0.0F, "stprfs_ zero-size preserves x[0]");
    }

    TEST_CASE("exact upper-triangular non-transposed solution reports zero error");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        float ap[3] = {2.0F, 1.0F, 4.0F};
        float b[2] = {4.0F, 8.0F};
        int ldb = 2;
        float x[2] = {1.0F, 2.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "stprfs_ upper exact info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0e-6F, "stprfs_ upper exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0e-6F, "stprfs_ upper exact berr");
    }

    TEST_CASE("exact lower-triangular non-transposed solution reports zero error");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        float ap[3] = {2.0F, 3.0F, 4.0F};
        float b[2] = {2.0F, 11.0F};
        int ldb = 2;
        float x[2] = {1.0F, 2.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "stprfs_ lower exact info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0e-6F, "stprfs_ lower exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0e-6F, "stprfs_ lower exact berr");
    }

    TEST_CASE("exact upper-triangular transposed solution reports zero error");
    {
        char uplo = 'U';
        char trans = 'T';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        float ap[3] = {2.0F, 1.0F, 4.0F};
        float b[2] = {2.0F, 9.0F};
        int ldb = 2;
        float x[2] = {1.0F, 2.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "stprfs_ upper trans exact info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0e-6F, "stprfs_ upper trans exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0e-6F, "stprfs_ upper trans exact berr");
    }

    TEST_CASE("exact lower-triangular transposed solution reports zero error");
    {
        char uplo = 'L';
        char trans = 'T';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        float ap[3] = {2.0F, 3.0F, 4.0F};
        float b[2] = {8.0F, 8.0F};
        int ldb = 2;
        float x[2] = {1.0F, 2.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "stprfs_ lower trans exact info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0e-6F, "stprfs_ lower trans exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0e-6F, "stprfs_ lower trans exact berr");
    }

    TEST_CASE("singular packed triangular correction solve is surfaced as failure");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        float ap[1] = {0.0F};
        float b[1] = {8.0F};
        int ldb = 1;
        float x[1] = {0.0F};
        int ldx = 1;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -1;

        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(1, info, "stprfs_ propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_stprfs_basic();
    print_test_summary("stprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
