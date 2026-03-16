/* Test for dggevx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggevx_(char *balanc, char *jobvl, char *jobvr, char *sense,
    int *n, double *a, int *lda, double *b, int *ldb,
    double *alphar, double *alphai, double *beta,
    double *vl, int *ldvl, double *vr, int *ldvr,
    int *ilo, int *ihi, double *lscale, double *rscale,
    double *abnrm, double *bbnrm, double *rconde, double *rcondv,
    double *work, int *lwork, int *iwork, int *bwork, int *info);

static void test_dggevx_basic(void) {
    TEST_SUITE("dggevx_ basic");
    TEST_CASE("Workspace query (fails if stub)");
    {
        char balanc = 'N', jobvl = 'N', jobvr = 'N', sense = 'N';
        int n = 1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, ilo = 1, ihi = 1, lwork = -1, info = 0;
        int iwork[1] = {0}, bwork[1] = {0};
        double a[1] = {0}, b[1] = {1}, alphar[1] = {0}, alphai[1] = {0}, beta[1] = {0};
        double vl[1] = {0}, vr[1] = {0}, lscale[1] = {0}, rscale[1] = {0};
        double abnrm = 0, bbnrm = 0, rconde[1] = {0}, rcondv[1] = {0}, work[2] = {0};
        dggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb,
                alphar, alphai, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi,
                lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, iwork, bwork, &info);
        ASSERT_TRUE(work[0] >= 1.0, "dggevx_ workspace query (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dggevx_basic();
    print_test_summary("dggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
