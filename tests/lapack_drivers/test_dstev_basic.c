/* Test for dstev_ - compute eigenvalues of a real symmetric tridiagonal matrix (double precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dstev_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info);

static void test_dstev_input_validation(void) {
    TEST_SUITE("dstev_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, ldz = 1, info = 0;
        double d[1] = {1.0};
        double e[1] = {0.0};
        double z[1], work[4];
        char jobz = 'N';
        dstev_(&jobz, &n, d, e, z, &ldz, work, &info);
        ASSERT_TRUE(info < 0, "dstev_: n=-1 gives info < 0");
    }
}

static void test_dstev_diagonal_eigenvalues(void) {
    TEST_SUITE("dstev_ eigenvalue computation");
    TEST_CASE("Eigenvalues of diagonal [3, 2] (e=[0]) -> [2.0, 3.0] ascending");
    {
        int n = 2, ldz = 2, info = 0;
        double d[2] = {3.0, 2.0};
        double e[1] = {0.0};
        double z[4], work[4];
        char jobz = 'N';
        dstev_(&jobz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "dstev_: eigenvalue computation returns info=0");
        ASSERT_EQ_DBL(d[0], 2.0, 1e-12, "dstev_: d[0] = 2.0 (smaller eigenvalue)");
        ASSERT_EQ_DBL(d[1], 3.0, 1e-12, "dstev_: d[1] = 3.0 (larger eigenvalue)");
    }
}

int main(void) {
    srand(42);
    test_dstev_input_validation();
    test_dstev_diagonal_eigenvalues();
    print_test_summary("dstev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
