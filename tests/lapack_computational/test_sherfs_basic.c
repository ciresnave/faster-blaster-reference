/* Deterministic tests for sherfs_. */
#include "../test_common.h"
#include <blas_reference.h>

extern void ssytrf_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work,
                    const int *lwork, int *info);

static void test_sherfs_basic(void) {
    TEST_SUITE("sherfs_ basic");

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
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(-1, info, "sherfs_ rejects invalid uplo");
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
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-2, info, "sherfs_ rejects negative n");

        n = 1;
        nrhs = -1;
        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-3, info, "sherfs_ rejects negative nrhs");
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
        float a[4] = {4.0F, 0.0F, 0.0F, 5.0F};
        float af[4] = {4.0F, 0.0F, 0.0F, 5.0F};
        float b[2] = {8.0F, 10.0F};
        float x[2] = {2.0F, 2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int iwork[2] = {0, 0};

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-5, info, "sherfs_ rejects too-small lda");

        lda = 2;
        ldaf = 1;
        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-7, info, "sherfs_ rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-10, info, "sherfs_ rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-12, info, "sherfs_ rejects too-small ldx");
    }

    TEST_CASE("Quick return zeroes estimates");
    {
        char uplo = 'U';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int ipiv[1] = {1};
        float a[1] = {0.0F};
        float af[1] = {0.0F};
        float b[1] = {0.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int info = -1;

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "sherfs_ quick return info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "sherfs_ quick return ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "sherfs_ quick return berr");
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
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "sherfs_ exact 1x1 info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "sherfs_ exact 1x1 ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "sherfs_ exact 1x1 berr");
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
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "sherfs_ correction info");
        ASSERT_EQ_FLT(2.0F, x[0], 1.0E-5F, "sherfs_ corrects the solution");
        ASSERT_EQ_FLT(1.0F, ferr[0], 1.0E-5F, "sherfs_ reports full relative correction");
        ASSERT_EQ_FLT(1.0F, berr[0], 1.0E-5F, "sherfs_ reports maximal backward error");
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
        float a[1] = {4.0F};
        float af[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(1, info, "sherfs_ propagates correction solve failure");
    }

    TEST_CASE("Upper 2x2 refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int factor_info = -1;
        int ipiv[2] = {0, 0};
        float a[4] = {2.0F, 1.0F, 1.0F, 4.0F};
        float af[4] = {2.0F, 1.0F, 1.0F, 4.0F};
        float b[2] = {3.0F, 5.0F};
        float x[2] = {0.5F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int lwork = 4;
        int iwork[2] = {0, 0};

        ssytrf_(&uplo, &n, af, &ldaf, ipiv, work, &lwork, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "sherfs_ upper factorization info");

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "sherfs_ upper info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "sherfs_ upper x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "sherfs_ upper x1");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "sherfs_ upper ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "sherfs_ upper berr");
    }

    TEST_CASE("Lower 2x2 refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int factor_info = -1;
        int ipiv[2] = {0, 0};
        float a[4] = {2.0F, 1.0F, 1.0F, 4.0F};
        float af[4] = {2.0F, 1.0F, 1.0F, 4.0F};
        float b[2] = {3.0F, 5.0F};
        float x[2] = {0.5F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int lwork = 4;
        int iwork[2] = {0, 0};

        ssytrf_(&uplo, &n, af, &ldaf, ipiv, work, &lwork, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "sherfs_ lower factorization info");

        sherfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "sherfs_ lower info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "sherfs_ lower x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "sherfs_ lower x1");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "sherfs_ lower ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "sherfs_ lower berr");
    }
}

int main(void) {
    srand(42);
    test_sherfs_basic();
    print_test_summary("sherfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
