/* Test for zgycon_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zgycon_(char *norm, const int *n, const float *a, const int *lda, const float *anorm, float *rcond, float *work, float *rwork, int *info);

static void test_zgycon_basic(void) {
    TEST_SUITE("zgycon_ basic");

    TEST_CASE("computes the current reciprocal condition estimate from diagonal magnitudes");
    {
        char norm = '1';
        int n = 2;
        int lda = 2;
        float a[8] = {2.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 4.0F, 0.0F};
        float anorm = 6.0F;
        float rcond = -1.0F;
        float work[4] = {0.0F};
        float rwork[4] = {0.0F};
        int info = -1;

        zgycon_(&norm, &n, a, &lda, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(rcond, 0.22222222F, 1.0e-6F, "rcond estimate");
    }

    TEST_CASE("handles zero size and non-positive anorm");
    {
        char norm = '1';
        int n = 0;
        int lda = 1;
        float a[2] = {2.0F, 0.0F};
        float anorm = 3.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};
        float rwork[1] = {0.0F};
        int info = -1;

        zgycon_(&norm, &n, a, &lda, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "zero size rcond");

        n = 1;
        anorm = 0.0F;
        rcond = -1.0F;
        zgycon_(&norm, &n, a, &lda, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "zero anorm rcond");
    }

    TEST_CASE("reports null input and negative size");
    {
        char norm = '1';
        int n = 1;
        int lda = 1;
        float anorm = 1.0F;
        float rcond = 7.0F;
        float work[1] = {0.0F};
        float rwork[1] = {0.0F};
        int info = 0;

        zgycon_(&norm, &n, NULL, &lda, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, -1, "null matrix");

        n = -1;
        info = 0;
        zgycon_(&norm, &n, (float[]){1.0F, 0.0F}, &lda, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, -2, "negative n");
    }
}

int main(void) {
    srand(42);
    test_zgycon_basic();
    print_test_summary("zgycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
