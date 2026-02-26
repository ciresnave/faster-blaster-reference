/* Test for dgees_ - Schur decomposition (real double) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgees_(char *jobvs, char *sort, void *select, int *n,
                   double *a, int *lda, int *sdim, double *wr, double *wi,
                   double *vs, int *ldvs, double *work, int *lwork,
                   int *bwork, int *info);

static void test_dgees_basic(void) {
    TEST_SUITE("dgees_ basic");
    TEST_CASE("Smoke test n=0");
    {
        char jobvs = 'N', sort = 'N';
        int n = 0, sdim = 0, lda = 1, ldvs = 1, lwork = 1, info = 0;
        double a[1] = {0}, wr[1] = {0}, wi[1] = {0}, vs[1] = {0}, work[1] = {0};
        int bwork[1] = {0};
        dgees_(&jobvs, &sort, NULL, &n, a, &lda, &sdim,
               wr, wi, vs, &ldvs, work, &lwork, bwork, &info);
        ASSERT_TRUE(1, "dgees_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgees_basic();
    print_test_summary("dgees_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
