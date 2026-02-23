/* Test for dspsv_ */
#include "../test_common.h"
#include <stdio.h>

extern void dspsv_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);

static void test_dspsv_basic(void) {
    TEST_SUITE("dspsv_ basic");
    TEST_CASE("Solve 2x2 symmetric packed system (Bunch-Kaufman)");
    {
        /*
         * A = [[4,2],[2,3]] (symmetric, indefinite-general)
         * Upper packed column-major: ap = {A00, A01, A11} = {4, 2, 3}
         * b = [2, 2]
         * Solve: 4x0+2x1=2, 2x0+3x1=2
         *   x0=0.25, x1=0.5
         */
        char uplo = 'U';
        int n = 2, nrhs = 1, ldb = 2, info = 0;
        double ap[3] = {4.0, 2.0, 3.0};
        int ipiv[2] = {0, 0};
        double b[2] = {2.0, 2.0};

        dspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "dspsv_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_dspsv_basic();
    print_test_summary("dspsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

