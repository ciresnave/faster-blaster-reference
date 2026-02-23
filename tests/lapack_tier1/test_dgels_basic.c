
/* Test for dgels_ - overdetermined/underdetermined least squares */
#include "../test_common.h"
#include <stdio.h>

extern void dgels_(char *trans, int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *work,
                   int *lwork, int *info);

static void test_dgels_basic(void) {
    TEST_SUITE("dgels_ basic");
    TEST_CASE("Overdetermined 3x2 least squares");
    {
        /* A = [[1,1],[1,2],[1,3]] (col-major), b = [6,5,7], LS solution x=[5,0.5] */
        char trans = 'N';
        int m = 3, n = 2, nrhs = 1, lda = 3, ldb = 3, lwork = 20, info = 0;
        double a[] = {1.0, 1.0, 1.0, 1.0, 2.0, 3.0}; /* col-major */
        double b[] = {6.0, 5.0, 7.0, 0.0};
        double work[20];

        dgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dgels_ info==0");
        ASSERT_TRUE(fabs(b[0] - 5.0) < 1e-6, "dgels_ x[0]==5");
        ASSERT_TRUE(fabs(b[1] - 0.5) < 1e-6, "dgels_ x[1]==0.5");
    }
}

int main(void) {
    srand(42);
    test_dgels_basic();
    print_test_summary("dgels_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

