/* Test for srcond_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void srcond_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);

static void test_srcond_basic(void) {
    TEST_SUITE("srcond_ basic");

    TEST_CASE("computes the current diagonal reciprocal condition estimate");
    {
        int n = 2;
        float a[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int lda = 2;
        float anorm = 6.0F;
        float rcond = 0.0F;
        int info = -1;

        srcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(rcond, 2.0F / 9.0F, 1.0e-6F, "rcond");
    }

    TEST_CASE("rejects invalid size and returns zero for non-positive norm");
    {
        int n = 0;
        float a[1] = {2.0F};
        int lda = 1;
        float anorm = 2.0F;
        float rcond = 7.0F;
        int info = 0;

        srcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "non-positive n info");
        ASSERT_EQ_FLT(rcond, 7.0F, 0.0F, "non-positive n leaves rcond unchanged");

        n = 1;
        anorm = 0.0F;
        rcond = -1.0F;
        info = -1;
        srcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, 0, "zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_srcond_basic();
    print_test_summary("srcond_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
