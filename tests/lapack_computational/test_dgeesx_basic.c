/* Test for dgeesx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

typedef int (*dgeesx_sel_t)(double *, double *);
extern void dgeesx_(char *jobvs, char *sort, dgeesx_sel_t select, char *sense,
    int *n, double *a, int *lda, int *sdim, double *wr, double *wi,
    double *vs, int *ldvs, double *rconde, double *rcondv,
    double *work, int *lwork, int *iwork, int *liwork, int *bwork, int *info);

static void test_dgeesx_basic(void) {
    TEST_SUITE("dgeesx_ basic");
    TEST_CASE("Workspace query (fails if stub)");
    {
        char jobvs = 'N', sort = 'N', sense = 'N';
        int n = 1, lda = 1, ldvs = 1, sdim = 0, lwork = -1, liwork = -1, info = 0;
        int iwork[1] = {0}, bwork[1] = {0};
        double a[1] = {0}, wr[1] = {0}, wi[1] = {0}, vs[1] = {0};
        double rconde[1] = {0}, rcondv[1] = {0}, work[2] = {0};
        dgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, wr, wi,
                vs, &ldvs, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);
        ASSERT_TRUE(work[0] >= 1.0, "dgeesx_ workspace query (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dgeesx_basic();
    print_test_summary("dgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
