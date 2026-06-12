/* Test for crcond_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void crcond_(char *norm, int *n, float *a, int *lda, float *anorm, float *rcond, int *info);

static void test_crcond_basic(void) {
    TEST_SUITE("crcond_ basic");

    TEST_CASE("computes the current diagonal reciprocal condition estimate");
    {
        char norm = '1';
        int n = 2;
        float a[8] = {2.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 4.0F, 0.0F};
        int lda = 2;
        float anorm = 8.0F;
        float rcond = 0.0F;
        int info = -1;

        crcond_(&norm, &n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(rcond, 1.0F / 6.0F, 1.0e-6F, "rcond");
    }

    TEST_CASE("reports invalid inputs and handles zero size or zero norm");
    {
        char norm = 'X';
        int n = 1;
        float a[2] = {2.0F, 0.0F};
        int lda = 1;
        float anorm = 2.0F;
        float rcond = -1.0F;
        int info = 0;

        crcond_(&norm, &n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "invalid norm info");

        norm = 'I';
        n = -1;
        info = 0;
        crcond_(&norm, &n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -2, "negative n info");

        n = 1;
        lda = 0;
        info = 0;
        crcond_(&norm, &n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -4, "short lda info");

        lda = 1;
        anorm = -1.0F;
        info = 0;
        crcond_(&norm, &n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -5, "negative anorm info");

        n = 0;
        anorm = 1.0F;
        rcond = 0.0F;
        info = -1;
        crcond_(&norm, &n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "zero size rcond");

        n = 1;
        anorm = 0.0F;
        rcond = -1.0F;
        crcond_(&norm, &n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_crcond_basic();
    print_test_summary("crcond_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
