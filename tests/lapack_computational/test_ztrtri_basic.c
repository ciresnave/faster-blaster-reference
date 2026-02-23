/* Test for ztrtri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztrtri_(char *jobvl, char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_ztrtri_basic(void) {
    TEST_SUITE("ztrtri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobvl = 'N';
    char jobvr = 'N';
    int n = 0;
    int lda = 1;
    int ldvl = 1;
    int ldvr = 1;
    int lwork = 1;
    double rwork[1] = {0.0};
    int info = 0;
        ztrtri_(&jobvl, &jobvr, &n, NULL, &lda, NULL, NULL, &ldvl, NULL, &ldvr, NULL, &lwork, rwork, &info);
    ASSERT_TRUE(info == 0, "ztrtri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztrtri_basic();
    print_test_summary("ztrtri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
