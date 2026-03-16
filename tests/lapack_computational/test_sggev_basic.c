/* Test for sggev_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb,
    float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr,
    int *ldvr, float *work, int *lwork, int *info);

static void test_sggev_basic(void) {
    TEST_SUITE("sggev_ basic");
    TEST_CASE("Workspace query returns positive size");
    {
        char jobvl = 'N', jobvr = 'N';
        int n = 1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, lwork = -1, info = 0;
        float a[1] = {0}, b[1] = {1}, alphar[1] = {0}, alphai[1] = {0}, beta[1] = {0};
        float vl[1] = {0}, vr[1] = {0}, work[2] = {0};
        sggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta,
               vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_TRUE(work[0] >= 1.0f, "sggev_ workspace query sets work[0]");
    }
}

int main(void) {
    srand(42);
    test_sggev_basic();
    print_test_summary("sggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
