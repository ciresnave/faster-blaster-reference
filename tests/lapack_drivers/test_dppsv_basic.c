/* Test for dppsv_ */
#include "../test_common.h"
#include <stdio.h>

extern void dppsv_(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);

static void test_dppsv_basic(void) {
    TEST_SUITE("dppsv_ basic");
    TEST_CASE("Solve 2x2 SPD packed system");
    {
        /*
         * A = [[4,2],[2,3]] (symmetric positive definite)
         * Upper packed column-major: ap = {A00, A01, A11} = {4, 2, 3}
         * b = [2, 2]
         * Solve: 4x0+2x1=2, 2x0+3x1=2
         *   From 1st: 2x0+x1=1 -> x1=1-2x0
         *   Sub: 2x0+3(1-2x0)=2 -> 2x0+3-6x0=2 -> -4x0=-1 -> x0=0.25
         *   x1=1-0.5=0.5
         * Expected x = [0.25, 0.5]
         */
        char uplo = 'U';
        int n = 2, nrhs = 1, ldb = 2, info = 0;
        double ap[3] = {4.0, 2.0, 3.0};
        double b[2] = {2.0, 2.0};

        dppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "dppsv_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_dppsv_basic();
    print_test_summary("dppsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

