/* Deterministic edge-case tests for syrfs_. */
#include "../test_common.h"
#include <blas_reference.h>

extern void syrfs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, const float *af,
                   const int *ldaf, const int *ipiv, const float *b, const int *ldb, float *x, const int *ldx,
                   float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_syrfs_basic(void) {
    TEST_SUITE("syrfs_ basic");

    TEST_CASE("invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        float a[1] = {2.0F};
        int lda = 1;
        float af[1] = {2.0F};
        int ldaf = 1;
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

        syrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "syrfs invalid uplo info");
    }

    TEST_CASE("quick return zeros estimates");
    {
        char uplo = 'U';
        int n = 0;
        int nrhs = 1;
        float a[1] = {1.0F};
        int lda = 1;
        float af[1] = {1.0F};
        int ldaf = 1;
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

        syrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "syrfs quick return info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "syrfs quick return ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "syrfs quick return berr");
    }

    TEST_CASE("upper 2x2 correction case");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        float a[4] = {2.0F, 1.0F, 1.0F, 4.0F};
        int lda = 2;
        float af[4] = {2.0F, 1.0F, 1.0F, 4.0F};
        int ldaf = 2;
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
        int lwork = -1;
        float query_work = 0.0F;

        ssytrf_(&uplo, &n, af, &ldaf, ipiv, &query_work, &lwork, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "syrfs upper query info");
        lwork = (int)query_work;
        if (lwork < 1) {
            lwork = 1;
        }

        {
            float factor_work[16] = {0.0F};

            ssytrf_(&uplo, &n, af, &ldaf, ipiv, factor_work, &lwork, &factor_info);
            ASSERT_EQ_INT(0, factor_info, "syrfs upper factor info");
        }

        syrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "syrfs upper info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "syrfs upper x[0]");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "syrfs upper x[1]");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "syrfs upper ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "syrfs upper berr");
    }

    TEST_CASE("lower 2x2 correction case");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        float a[4] = {2.0F, 1.0F, 1.0F, 4.0F};
        int lda = 2;
        float af[4] = {2.0F, 1.0F, 1.0F, 4.0F};
        int ldaf = 2;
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
        int lwork = -1;
        float query_work = 0.0F;

        ssytrf_(&uplo, &n, af, &ldaf, ipiv, &query_work, &lwork, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "syrfs lower query info");
        lwork = (int)query_work;
        if (lwork < 1) {
            lwork = 1;
        }

        {
            float factor_work[16] = {0.0F};

            ssytrf_(&uplo, &n, af, &ldaf, ipiv, factor_work, &lwork, &factor_info);
            ASSERT_EQ_INT(0, factor_info, "syrfs lower factor info");
        }

        syrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "syrfs lower info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "syrfs lower x[0]");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "syrfs lower x[1]");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "syrfs lower ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "syrfs lower berr");
    }
}

int main(void) {
    srand(42);
    test_syrfs_basic();
    print_test_summary("syrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
