/* Test for sstev_ - compute eigenvalues of a real symmetric tridiagonal matrix (single precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sstev_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info);

static void test_sstev_input_validation(void) {
    TEST_SUITE("sstev_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, ldz = 1, info = 0;
        float d[1] = {1.0f};
        float e[1] = {0.0f};
        float z[1], work[4];
        char jobz = 'N';
        sstev_(&jobz, &n, d, e, z, &ldz, work, &info);
        ASSERT_TRUE(info < 0, "sstev_: n=-1 gives info < 0");
    }
}

static void test_sstev_diagonal_eigenvalues(void) {
    TEST_SUITE("sstev_ eigenvalue computation");
    TEST_CASE("Eigenvalues of diagonal [3, 2] (e=[0]) -> [2.0, 3.0] ascending");
    {
        int n = 2, ldz = 2, info = 0;
        /* d has diagonal entries; e has off-diagonal (length n-1=1) */
        float d[2] = {3.0f, 2.0f};
        float e[1] = {0.0f};
        float z[4], work[4];
        char jobz = 'N';
        sstev_(&jobz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "sstev_: eigenvalue computation returns info=0");
        /* Eigenvalues of diag(3,2) sorted ascending: [2, 3] */
        ASSERT_EQ_FLT(d[0], 2.0f, 1e-5f, "sstev_: d[0] = 2.0 (smaller eigenvalue)");
        ASSERT_EQ_FLT(d[1], 3.0f, 1e-5f, "sstev_: d[1] = 3.0 (larger eigenvalue)");
    }
}

int main(void) {
    srand(42);
    test_sstev_input_validation();
    test_sstev_diagonal_eigenvalues();
    print_test_summary("sstev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
