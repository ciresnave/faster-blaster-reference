/* Deterministic edge-case tests for sprfs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sprfs_basic(void) {
    TEST_SUITE("sprfs_ basic");

    TEST_CASE("invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        float ap[1] = {2.0F};
        float afp[1] = {2.0F};
        int ipiv[1] = {1};
        float b[1] = {4.0F};
        int ldb = 1;
        float x[1] = {2.0F};
        int ldx = 1;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        sprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "sprfs invalid uplo info");
    }

    TEST_CASE("quick return zeros estimates");
    {
        char uplo = 'U';
        int n = 0;
        int nrhs = 1;
        float ap[1] = {1.0F};
        float afp[1] = {1.0F};
        int ipiv[1] = {1};
        float b[1] = {2.0F};
        int ldb = 1;
        float x[1] = {3.0F};
        int ldx = 1;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -1;

        sprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sprfs quick return info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "sprfs quick return ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "sprfs quick return berr");
    }

    TEST_CASE("upper packed 2x2 correction case");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        float ap[3] = {2.0F, 1.0F, 4.0F};
        float afp[3] = {2.0F, 1.0F, 4.0F};
        int ipiv[2] = {1, 2};
        float work_factor[8] = {0.0F};
        int lwork = 8;
        int factor_info = -1;
        float b[2] = {3.0F, 5.0F};
        int ldb = 2;
        float x[2] = {0.5F, 1.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        ssptrf_(&uplo, &n, afp, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "sprfs upper factorization info");

        sprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sprfs upper info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "sprfs upper x[0]");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "sprfs upper x[1]");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "sprfs upper ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "sprfs upper berr");
    }

    TEST_CASE("lower packed 2x2 correction case");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        float ap[3] = {2.0F, 1.0F, 4.0F};
        float afp[3] = {2.0F, 1.0F, 4.0F};
        int ipiv[2] = {1, 2};
        int factor_info = -1;
        float b[2] = {3.0F, 5.0F};
        int ldb = 2;
        float x[2] = {0.5F, 1.0F};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        ssptrf_(&uplo, &n, afp, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "sprfs lower factorization info");

        sprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sprfs lower info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "sprfs lower x[0]");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "sprfs lower x[1]");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "sprfs lower ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "sprfs lower berr");
    }
}

int main(void) {
    srand(42);
    test_sprfs_basic();
    print_test_summary("sprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
