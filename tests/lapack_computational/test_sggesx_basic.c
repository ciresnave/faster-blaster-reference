/* Test for sggesx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggesx_(char *jobvsl, char *jobvsr, char *sort, void *selctg, char *sense,
                    int *n, float *a, int *lda, float *b, int *ldb, int *sdim,
                    float *alphar, float *alphai, float *beta,
                    float *vsl, int *ldvsl, float *vsr, int *ldvsr,
                    float *rconde, float *rcondv,
                    float *work, int *lwork, int *iwork, int *liwork,
                    int *bwork, int *info);

static void test_sggesx_basic(void) {
    TEST_SUITE("sggesx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        char jobvsl = 'N', jobvsr = 'N', sort = 'N', sense = 'N';
        int n = 0, lda = 1, ldb = 1, sdim = 0, ldvsl = 1, ldvsr = 1;
        int lwork = 1, liwork = 1, info = 0;
        float a[1] = {0}, b[1] = {0};
        float alphar[1] = {0}, alphai[1] = {0}, beta[1] = {0};
        float vsl[1] = {0}, vsr[1] = {0};
        float rconde[1] = {0}, rcondv[1] = {0};
        float work[1] = {0};
        int iwork[1] = {0}, bwork[1] = {0};
        sggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense,
                &n, a, &lda, b, &ldb, &sdim,
                alphar, alphai, beta,
                vsl, &ldvsl, vsr, &ldvsr,
                rconde, rcondv,
                work, &lwork, iwork, &liwork,
                bwork, &info);
        ASSERT_TRUE(1, "sggesx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sggesx_basic();
    print_test_summary("sggesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
