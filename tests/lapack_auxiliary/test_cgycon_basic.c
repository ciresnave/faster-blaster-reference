/* Test for cgycon_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void cgycon_(char *uplo, int *n, float *a, int *lda, int *ipiv, float *anorm, float *rcond, float *work, int *info);

static void test_cgycon_basic(void) {
    TEST_SUITE("cgycon_ basic");

    TEST_CASE("computes the current reciprocal condition estimate from diagonal magnitudes");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        float a[2] = {2.0F, 0.0F};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        cgycon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0e-6F, "rcond estimate");
    }

    TEST_CASE("handles zero size and zero anorm");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int ipiv[1] = {1};
        float a[2] = {2.0F, 0.0F};
        float anorm = 3.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        cgycon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "zero size rcond");

        n = 1;
        anorm = 0.0F;
        rcond = -1.0F;
        cgycon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, 0, "zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "zero anorm rcond");
    }

    TEST_CASE("reports invalid uplo lda and anorm");
    {
        char uplo = 'N';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        float a[2] = {2.0F, 0.0F};
        float anorm = 1.0F;
        float rcond = 7.0F;
        float work[2] = {0.0F, 0.0F};
        int info = 0;

        cgycon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, -1, "invalid uplo");

        uplo = 'U';
        lda = 0;
        info = 0;
        cgycon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, -4, "invalid lda");

        lda = 1;
        anorm = -1.0F;
        info = 0;
        cgycon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, -6, "negative anorm");
    }
}

int main(void) {
    srand(42);
    test_cgycon_basic();
    print_test_summary("cgycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
