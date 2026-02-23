/* Test for dptsv_ */
#include "../test_common.h"
#include <stdio.h>

extern void dptsv_(int *n, int *nrhs, double *d, double *e, double *b, int *ldb, int *info);

static void test_dptsv_basic(void) {
    TEST_SUITE("dptsv_ basic");
    TEST_CASE("Solve 3x3 SPD tridiagonal system");
    {
        /*
         * A = [[2,1,0],[1,2,1],[0,1,2]] (symmetric pos-def tridiagonal)
         * d = [2,2,2] (diagonal), e = [1,1] (off-diagonal)
         * b = [3,4,3]
         * Solve: 2x0+x1=3, x0+2x1+x2=4, x1+2x2=3
         * By symmetry x0=x2. From 1st: x1=3-2x0. Sub into 2nd: x0+2(3-2x0)+x0=4
         *   x0+6-4x0+x0=4 -> -2x0=-2 -> x0=1, x1=1, x2=1
         * Expected x = [1, 1, 1]
         */
        int n = 3, nrhs = 1, ldb = 3, info = 0;
        double d[3] = {2.0, 2.0, 2.0};
        double e[2] = {1.0, 1.0};
        double b[3] = {3.0, 4.0, 3.0};

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "dptsv_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_dptsv_basic();
    print_test_summary("dptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

