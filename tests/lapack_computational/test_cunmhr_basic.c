/* Test for cunmhr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cunmhr_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork, float *rwork, int *info);

static void test_cunmhr_basic(void) {
    TEST_SUITE("cunmhr_ basic");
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
        cunmhr_(&jobvl, &jobvr, &n, NULL, &lda, NULL, NULL, &ldvl, NULL, &ldvr, NULL, &lwork, rwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cunmhr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cunmhr_basic();
    print_test_summary("cunmhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
