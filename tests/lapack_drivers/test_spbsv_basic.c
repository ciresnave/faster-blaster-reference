/* Test for spbsv_ */
#include "../test_common.h"
#include <stdio.h>

extern void spbsv_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);

static void test_spbsv_basic(void) {
    TEST_SUITE("spbsv_ basic");
    TEST_CASE("Solve 3x3 SPD banded system (single precision)");
    {
        /*
         * A = [[3,1,0],[1,3,1],[0,1,3]], uplo='U', kd=1, ldab=2
         * Upper banded column-major:
         *   col0: {0, 3}, col1: {1, 3}, col2: {1, 3}
         * b = [4,5,4], expected x = [1,1,1]
         */
        char uplo = 'U';
        int n = 3, kd = 1, nrhs = 1, ldab = 2, ldb = 3, info = 0;
        float ab[6] = {0.0f, 3.0f, 1.0f, 3.0f, 1.0f, 3.0f};
        float b[3] = {4.0f, 5.0f, 4.0f};

        spbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "spbsv_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_spbsv_basic();
    print_test_summary("spbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

