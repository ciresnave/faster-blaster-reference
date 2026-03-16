/* Test for sgeesx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

typedef int (*sgeesx_sel_t)(float *, float *);
extern void sgeesx_(char *jobvs, char *sort, sgeesx_sel_t select, char *sense,
    int *n, float *a, int *lda, int *sdim, float *wr, float *wi,
    float *vs, int *ldvs, float *rconde, float *rcondv,
    float *work, int *lwork, int *iwork, int *liwork, int *bwork, int *info);

static void test_sgeesx_basic(void) {
    TEST_SUITE("sgeesx_ basic");
    TEST_CASE("Workspace query (fails if stub)");
    {
        char jobvs = 'N', sort = 'N', sense = 'N';
        int n = 1, lda = 1, ldvs = 1, sdim = 0, lwork = -1, liwork = -1, info = 0;
        int iwork[1] = {0}, bwork[1] = {0};
        float a[1] = {0}, wr[1] = {0}, wi[1] = {0}, vs[1] = {0};
        float rconde[1] = {0}, rcondv[1] = {0}, work[2] = {0};
        sgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, wr, wi,
                vs, &ldvs, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);
        ASSERT_TRUE(work[0] >= 1.0f, "sgeesx_ workspace query (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_sgeesx_basic();
    print_test_summary("sgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
