/* Test for sptsv_ */
#include "../test_common.h"
#include <stdio.h>

extern void sptsv_(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info);

static void test_sptsv_basic(void) {
    TEST_SUITE("sptsv_ basic");
    TEST_CASE("Solve 3x3 SPD tridiagonal system (single precision)");
    {
        /*
         * A = [[2,1,0],[1,2,1],[0,1,2]] (symmetric pos-def tridiagonal)
         * d = [2,2,2], e = [1,1], b = [3,4,3]
         * Expected x = [1, 1, 1]
         */
        int n = 3, nrhs = 1, ldb = 3, info = 0;
        float d[3] = {2.0f, 2.0f, 2.0f};
        float e[2] = {1.0f, 1.0f};
        float b[3] = {3.0f, 4.0f, 3.0f};

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "sptsv_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_sptsv_basic();
    print_test_summary("sptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

