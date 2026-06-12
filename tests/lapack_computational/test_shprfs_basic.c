/* Deterministic tests for shprfs_. */
#include "../test_common.h"
#include <blas_reference.h>

extern void ssptrf_(const char *uplo, const int *n, float *ap, int *ipiv, int *info);

static void test_shprfs_basic(void) {
    TEST_SUITE("shprfs_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ipiv[1] = {1};
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int iwork[1] = {0};
        int info = 0;
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(-1, info, "shprfs_ rejects invalid uplo");
    }

    TEST_CASE("Negative dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int nrhs = 1;
        int ipiv[1] = {1};
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int iwork[1] = {0};
        int info = 0;
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(-2, info, "shprfs_ rejects negative n");

        n = 1;
        nrhs = -1;
        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(-3, info, "shprfs_ rejects negative nrhs");
    }

    TEST_CASE("Invalid leading dimensions are rejected");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ipiv[2] = {1, 2};
        int ldb = 1;
        int ldx = 2;
        int lwork = 2;
        int iwork[2] = {0, 0};
        int info = 0;
        float ap[3] = {4.0F, 0.0F, 2.0F};
        float afp[3] = {4.0F, 0.0F, 2.0F};
        float b[2] = {8.0F, 4.0F};
        float x[2] = {2.0F, 2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(-8, info, "shprfs_ rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(-10, info, "shprfs_ rejects too-small ldx");
    }

    TEST_CASE("Quick return zeroes estimates");
    {
        char uplo = 'U';
        int n = 0;
        int nrhs = 1;
        int ipiv[1] = {1};
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float ap[1] = {0.0F};
        float afp[1] = {0.0F};
        float b[1] = {0.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "shprfs_ quick return info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "shprfs_ quick return ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "shprfs_ quick return berr");
    }

    TEST_CASE("Quick return for nrhs=0 succeeds");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 0;
        int ipiv[1] = {1};
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "shprfs_ nrhs=0 info");
    }

    TEST_CASE("Exact 1x1 diagonal solution reports zero error");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ipiv[1] = {1};
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "shprfs_ exact 1x1 info");
        ASSERT_EQ_FLT(2.0F, x[0], 1.0E-6F, "shprfs_ exact 1x1 solution");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "shprfs_ exact 1x1 ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "shprfs_ exact 1x1 berr");
    }

    TEST_CASE("Inexact 1x1 solution is corrected");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ipiv[1] = {1};
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {1.5F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "shprfs_ corrected info");
        ASSERT_EQ_FLT(2.0F, x[0], 1.0E-6F, "shprfs_ corrected solution");
        ASSERT_EQ_FLT(0.25F, ferr[0], 1.0E-6F, "shprfs_ corrected ferr");
        ASSERT_EQ_FLT(1.0F / 7.0F, berr[0], 1.0E-6F, "shprfs_ corrected berr");
    }

    TEST_CASE("Singular factor solve is surfaced as failure");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ipiv[1] = {1};
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float ap[1] = {4.0F};
        float afp[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(1, info, "shprfs_ propagates correction solve failure");
    }

    TEST_CASE("Upper 2x2 packed refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ipiv[2] = {0, 0};
        int ldb = 2;
        int ldx = 2;
        int lwork = 2;
        int iwork[2] = {0, 0};
        int info = -1;
        int factor_info = -1;
        float ap[3] = {2.0F, 1.0F, 4.0F};
        float afp[3] = {2.0F, 1.0F, 4.0F};
        float b[2] = {3.0F, 5.0F};
        float x[2] = {0.5F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        ssptrf_(&uplo, &n, afp, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "shprfs_ upper factorization info");

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "shprfs_ upper info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "shprfs_ upper x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "shprfs_ upper x1");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "shprfs_ upper ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "shprfs_ upper berr");
    }

    TEST_CASE("Lower 2x2 packed refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ipiv[2] = {0, 0};
        int ldb = 2;
        int ldx = 2;
        int lwork = 2;
        int iwork[2] = {0, 0};
        int info = -1;
        int factor_info = -1;
        float ap[3] = {2.0F, 1.0F, 4.0F};
        float afp[3] = {2.0F, 1.0F, 4.0F};
        float b[2] = {3.0F, 5.0F};
        float x[2] = {0.5F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        ssptrf_(&uplo, &n, afp, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "shprfs_ lower factorization info");

        shprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "shprfs_ lower info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "shprfs_ lower x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "shprfs_ lower x1");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "shprfs_ lower ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "shprfs_ lower berr");
    }
}

int main(void) {
    srand(42);
    test_shprfs_basic();
    print_test_summary("shprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
