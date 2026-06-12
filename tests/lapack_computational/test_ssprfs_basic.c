#include "../test_common.h"
#include <blas_reference.h>

static void test_ssprfs_basic(void) {
    TEST_SUITE("ssprfs_ basic");

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "ssprfs invalid uplo info");
    }

    TEST_CASE("n=0 clears active ferr and berr entries");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 2;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {7};
        float ap[1] = {1.0F};
        float afp[1] = {1.0F};
        float b[2] = {2.0F, 3.0F};
        float x[2] = {4.0F, 5.0F};
        float ferr[2] = {-1.0F, -1.0F};
        float berr[2] = {-2.0F, -2.0F};
        float work[1] = {6.0F};

        ssprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "ssprfs zero-size info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 0.0F, "ssprfs zero-size ferr[0]");
        ASSERT_EQ_FLT(0.0F, ferr[1], 0.0F, "ssprfs zero-size ferr[1]");
        ASSERT_EQ_FLT(0.0F, berr[0], 0.0F, "ssprfs zero-size berr[0]");
        ASSERT_EQ_FLT(0.0F, berr[1], 0.0F, "ssprfs zero-size berr[1]");
        ASSERT_EQ_FLT(4.0F, x[0], 0.0F, "ssprfs zero-size preserves x[0]");
    }

    TEST_CASE("1x1 packed symmetric refinement estimates");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "ssprfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "ssprfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "ssprfs backward error");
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
        int ipiv[2] = {0, 0};
        int iwork[2] = {0, 0};
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        ssptrf_(&uplo, &n, afp, ipiv, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "ssprfs lower factorization info");

        ssprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "ssprfs lower info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "ssprfs lower x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "ssprfs lower x1");
        ASSERT_EQ_FLT(0.25F, ferr[0], 1.0E-6F, "ssprfs lower ferr");
        ASSERT_EQ_FLT(1.0F / 9.0F, berr[0], 1.0E-6F, "ssprfs lower berr");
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
        int ipiv[2] = {0, 0};
        int iwork[2] = {0, 0};
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        ssptrf_(&uplo, &n, afp, ipiv, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "ssprfs upper factorization info");

        ssprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "ssprfs upper info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "ssprfs upper x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "ssprfs upper x1");
        ASSERT_EQ_FLT(0.25F, ferr[0], 1.0E-6F, "ssprfs upper ferr");
        ASSERT_EQ_FLT(1.0F / 9.0F, berr[0], 1.0E-6F, "ssprfs upper berr");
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
        float ap[1] = {4.0F};
        float afp[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(1, info, "ssprfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_ssprfs_basic();
    print_test_summary("ssprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
