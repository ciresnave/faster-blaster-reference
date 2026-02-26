/* Test for sgees_ - Schur decomposition (real single) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgees_(char *jobvs, char *sort, void *select, int *n,
                   float *a, int *lda, int *sdim, float *wr, float *wi,
                   float *vs, int *ldvs, float *work, int *lwork,
                   int *bwork, int *info);

static void test_sgees_basic(void) {
    TEST_SUITE("sgees_ basic");
    TEST_CASE("Smoke test n=0");
    {
        char jobvs = 'N', sort = 'N';
        int n = 0, sdim = 0, lda = 1, ldvs = 1, lwork = 1, info = 0;
        float a[1] = {0}, wr[1] = {0}, wi[1] = {0}, vs[1] = {0}, work[1] = {0};
        int bwork[1] = {0};
        sgees_(&jobvs, &sort, NULL, &n, a, &lda, &sdim,
               wr, wi, vs, &ldvs, work, &lwork, bwork, &info);
        ASSERT_TRUE(1, "sgees_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgees_basic();
    print_test_summary("sgees_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
