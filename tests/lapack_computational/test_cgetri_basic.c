/* Test for cgetri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgetri_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork, float *rwork, int *info);

static void test_cgetri_basic(void) {
    TEST_SUITE("cgetri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobvl = 'N';
    char jobvr = 'N';
    int n = 0;
    int lda = 1;
    int ldvl = 1;
    int ldvr = 1;
    int lwork = 1;
    float rwork[1] = {0.0f};
    int info = 0;
        cgetri_(&jobvl, &jobvr, &n, NULL, &lda, NULL, NULL, &ldvl, NULL, &ldvr, NULL, &lwork, rwork, &info);
    ASSERT_TRUE(info == 0, "cgetri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgetri_basic();
    print_test_summary("cgetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
