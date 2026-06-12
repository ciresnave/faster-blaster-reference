/* Test for sgycon_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void sgycon_(char *norm, int *n, float *a, int *lda, int *ipiv, float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_sgycon_basic(void) {
    TEST_SUITE("sgycon_ basic");

    TEST_CASE("computes the current reciprocal condition estimate from anorm");
    {
        char norm = '1';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {1, 2};
        float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float work[4] = {0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        sgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(rcond, 0.2F, 1.0e-6F, "rcond formula");
    }

    TEST_CASE("reports invalid size and norm inputs");
    {
        char norm = '1';
        int n = -1;
        int lda = 1;
        int ipiv[1] = {1};
        float a[1] = {1.0F};
        float anorm = 1.0F;
        float rcond = 7.0F;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        sgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "negative n");

        n = 1;
        lda = 0;
        info = 0;
        sgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -4, "invalid lda");

        lda = 1;
        anorm = -1.0F;
        info = 0;
        sgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, -6, "negative anorm");
    }

    TEST_CASE("zero anorm returns zero reciprocal condition");
    {
        char norm = '1';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        float a[1] = {1.0F};
        float anorm = 0.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -1;

        sgycon_(&norm, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_sgycon_basic();
    print_test_summary("sgycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
