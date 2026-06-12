/* Test for dsprfs_ - iterative refinement for symmetric packed system (double) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_dsprfs_input_validation(void) {
    TEST_SUITE("dsprfs_ input validation");
    TEST_CASE("invalid parameters report the documented argument index");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double ap[1] = {1.0};
        double afp[1] = {1.0};
        int ipiv[1] = {1};
        double b[1] = {1.0};
        double x[1] = {1.0};
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[4];
        int iwork[2];

        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-1, info, "dsprfs_ invalid uplo info");

        uplo = 'U';
        n = -1;
        info = 0;
        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-2, info, "dsprfs_ negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-3, info, "dsprfs_ negative nrhs info");

        nrhs = 1;
        ldb = 0;
        info = 0;
        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-8, info, "dsprfs_ short ldb info");

        ldb = 1;
        ldx = 0;
        info = 0;
        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-10, info, "dsprfs_ short ldx info");
    }
}

static void test_dsprfs_zero_size(void) {
    TEST_SUITE("dsprfs_ zero-size");
    TEST_CASE("n=0 clears active ferr and berr entries");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 2;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double ap[1] = {1.0};
        double afp[1] = {1.0};
        int ipiv[1] = {1};
        double b[2] = {2.0, 3.0};
        double x[2] = {4.0, 5.0};
        double ferr[2] = {-1.0, -1.0};
        double berr[2] = {-2.0, -2.0};
        double work[1] = {6.0};
        int iwork[1] = {7};

        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dsprfs_ zero-size info");
        ASSERT_EQ_DBL(0.0, ferr[0], 0.0, "dsprfs_ zero-size ferr[0]");
        ASSERT_EQ_DBL(0.0, ferr[1], 0.0, "dsprfs_ zero-size ferr[1]");
        ASSERT_EQ_DBL(0.0, berr[0], 0.0, "dsprfs_ zero-size berr[0]");
        ASSERT_EQ_DBL(0.0, berr[1], 0.0, "dsprfs_ zero-size berr[1]");
        ASSERT_EQ_DBL(4.0, x[0], 0.0, "dsprfs_ zero-size preserves x[0]");
    }
}

static void test_dsprfs_refine(void) {
    TEST_SUITE("dsprfs_ iterative refinement");
    TEST_CASE("1x1 exact solution reports zero error");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double ap[1] = {4.0};
        double afp[1] = {4.0};
        int ipiv[1] = {1};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};
        int iwork[1] = {0};

        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dsprfs_ exact info");
        ASSERT_EQ_DBL(2.0, x[0], 0.0, "dsprfs_ exact preserves x");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "dsprfs_ exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "dsprfs_ exact berr");
    }

    TEST_CASE("2x2 lower packed refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {4.0, 1.0, 3.0};
        int ipiv[2] = {0, 0};
        double b[2] = {5.0, 4.0};
        double x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};

        dsptrf_(&uplo, &n, afp, ipiv, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "dsprfs_ lower factorization info");

        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dsprfs_ lower info");
        ASSERT_EQ_DBL(1.0, x[0], 1.0E-12, "dsprfs_ lower x[0]");
        ASSERT_EQ_DBL(1.0, x[1], 1.0E-12, "dsprfs_ lower x[1]");
        ASSERT_EQ_DBL(0.25, ferr[0], 1.0E-12, "dsprfs_ lower ferr");
        ASSERT_EQ_DBL(1.0 / 9.0, berr[0], 1.0E-12, "dsprfs_ lower berr");
    }

    TEST_CASE("2x2 upper packed refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {4.0, 1.0, 3.0};
        int ipiv[2] = {0, 0};
        double b[2] = {5.0, 4.0};
        double x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};

        dsptrf_(&uplo, &n, afp, ipiv, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "dsprfs_ upper factorization info");

        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dsprfs_ upper info");
        ASSERT_EQ_DBL(1.0, x[0], 1.0E-12, "dsprfs_ upper x[0]");
        ASSERT_EQ_DBL(1.0, x[1], 1.0E-12, "dsprfs_ upper x[1]");
        ASSERT_EQ_DBL(0.25, ferr[0], 1.0E-12, "dsprfs_ upper ferr");
        ASSERT_EQ_DBL(1.0 / 9.0, berr[0], 1.0E-12, "dsprfs_ upper berr");
    }

    TEST_CASE("singular packed symmetric correction solve is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double ap[1] = {4.0};
        double afp[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(1, info, "dsprfs_ propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_dsprfs_input_validation();
    test_dsprfs_zero_size();
    test_dsprfs_refine();
    print_test_summary("dsprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
