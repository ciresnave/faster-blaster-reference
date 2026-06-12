/* Test for drcond_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void drcond_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info);

static void test_drcond_basic(void) {
    TEST_SUITE("drcond_ basic");

    TEST_CASE("computes the current diagonal reciprocal condition estimate");
    {
        int n = 2;
        double a[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double anorm = 6.0;
        double rcond = 0.0;
        int info = -1;

        drcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(rcond, 2.0 / 9.0, 1.0e-12, "rcond");
    }

    TEST_CASE("rejects invalid size and null input and returns zero for non-positive norm");
    {
        int n = -1;
        double a[1] = {2.0};
        int lda = 1;
        double anorm = 2.0;
        double rcond = 7.0;
        int info = 0;

        drcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "negative n info");

        n = 1;
        info = 0;
        drcond_(&n, NULL, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "null matrix info");

        anorm = 0.0;
        rcond = -1.0;
        info = -1;
        drcond_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, 0, "zero anorm info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_drcond_basic();
    print_test_summary("drcond_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
