/* Test for zrcond_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zrcond_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info);

static void test_zrcond_basic(void) {
    TEST_SUITE("zrcond_ basic");

    TEST_CASE("computes the current conservative reciprocal condition estimate");
    {
        int n = 2;
        double a[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double anorm = 4.0;
        double rcond = 0.0;
        int info = -1;

        zrcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(rcond, 0.25, 1.0e-12, "rcond");
    }

    TEST_CASE("treats non-positive size and zero norm as zero reciprocal condition");
    {
        int n = 0;
        double a[1] = {2.0};
        int lda = 1;
        double anorm = 2.0;
        double rcond = -1.0;
        int info = -1;

        zrcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zero size rcond");

        n = 1;
        anorm = 0.0;
        rcond = -1.0;
        zrcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_zrcond_basic();
    print_test_summary("zrcond_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
