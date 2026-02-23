/* Test for sppsv_ */
#include "../test_common.h"
#include <stdio.h>

extern void sppsv_(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);

static void test_sppsv_basic(void) {
    TEST_SUITE("sppsv_ basic");
    TEST_CASE("Solve 2x2 SPD packed system (single precision)");
    {
        /*
         * A = [[4,2],[2,3]], upper packed: ap = {4, 2, 3}
         * b = [2, 2], expected x = [0.25, 0.5]
         */
        char uplo = 'U';
        int n = 2, nrhs = 1, ldb = 2, info = 0;
        float ap[3] = {4.0f, 2.0f, 3.0f};
        float b[2] = {2.0f, 2.0f};

        sppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "sppsv_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_sppsv_basic();
    print_test_summary("sppsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

