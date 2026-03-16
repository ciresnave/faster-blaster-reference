/* Test for dggev_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *b, int *ldb,
    double *alphar, double *alphai, double *beta, double *vl, int *ldvl, double *vr,
    int *ldvr, double *work, int *lwork, int *info);

static void test_dggev_basic(void) {
    TEST_SUITE("dggev_ basic");
    TEST_CASE("Workspace query returns positive size");
    {
        char jobvl = 'N', jobvr = 'N';
        int n = 1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, lwork = -1, info = 0;
        double a[1] = {0}, b[1] = {1}, alphar[1] = {0}, alphai[1] = {0}, beta[1] = {0};
        double vl[1] = {0}, vr[1] = {0}, work[2] = {0};
        dggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta,
               vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_TRUE(work[0] >= 1.0, "dggev_ workspace query sets work[0]");
    }
}

int main(void) {
    srand(42);
    test_dggev_basic();
    print_test_summary("dggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
