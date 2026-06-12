/* Test for spcon_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void spcon_(char *uplo, int *n, float *ap, int *ipiv, float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_spcon_basic(void) {
    TEST_SUITE("spcon_ basic");

    TEST_CASE("computes the current reciprocal condition estimate");
    {
        char uplo = 'U';
        int n = 2;
        float ap[3] = {2.0F, 0.0F, 4.0F};
        int ipiv[2] = {1, 2};
        float anorm = 6.0F;
        float rcond = 0.0F;
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        spcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(rcond, 2.0F / 9.0F, 1.0e-6F, "rcond");
    }

    TEST_CASE("handles zero size negative size and non-positive norm");
    {
        char uplo = 'L';
        int n = 0;
        float ap[1] = {1.0F};
        int ipiv[1] = {1};
        float anorm = 3.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -1;

        spcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "zero size rcond");

        n = -1;
        info = 0;
        rcond = 7.0F;
        spcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "negative n info");
        ASSERT_EQ_FLT(rcond, 7.0F, 0.0F, "negative n leaves rcond unchanged");

        n = 1;
        anorm = 0.0F;
        info = 0;
        rcond = -1.0F;
        spcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_spcon_basic();
    print_test_summary("spcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
