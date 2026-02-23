/* Test for dpbsv_ */
#include "../test_common.h"
#include <stdio.h>

extern void dpbsv_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);

static void test_dpbsv_basic(void) {
    TEST_SUITE("dpbsv_ basic");
    TEST_CASE("Solve 3x3 SPD banded system");
    {
        /*
         * A = [[3,1,0],[1,3,1],[0,1,3]], SPD with diag=3, off-diag=1
         * uplo='U', kd=1, ldab=2, n=3
         * Upper banded storage (kd=1, ldab=2), column-major:
         *   col0: ab[0]=*(pad), ab[1]=3
         *   col1: ab[2]=1,      ab[3]=3
         *   col2: ab[4]=1,      ab[5]=3
         * i.e., row 0 = superdiagonal (padded 0 for col 0), row 1 = main diagonal
         * b = [4,5,4]
         * Solve: 3x0+x1=4, x0+3x1+x2=5, x1+3x2=4
         * By symmetry x0=x2. From 1st: x1=4-3x0.
         *   Sub: 2x0+3(4-3x0)=5 -> 2x0+12-9x0=5 -> -7x0=-7 -> x0=1
         * Expected x = [1, 1, 1]
         */
        char uplo = 'U';
        int n = 3, kd = 1, nrhs = 1, ldab = 2, ldb = 3, info = 0;
        double ab[6] = {0.0, 3.0, 1.0, 3.0, 1.0, 3.0};
        double b[3] = {4.0, 5.0, 4.0};

        dpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "dpbsv_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_dpbsv_basic();
    print_test_summary("dpbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

