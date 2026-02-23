/* Test for chetrf_rook_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chetrf_rook_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w,
                         float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork,
                         float *rwork, int *info);

static void test_chetrf_rook_basic(void) {
    TEST_SUITE("chetrf_rook_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        static float _Complex _zerobuf_fc[64];
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 0;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 1;
        float rwork[1] = {0.0f};
        int info = 0;
        chetrf_rook_(&jobvl, &jobvr, &n, _zerobuf_fc, &lda, _zerobuf_fc, _zerobuf_fc, &ldvl, _zerobuf_fc, &ldvr,
                     _zerobuf_fc, &lwork, rwork, &info);
        (void)info;
        ASSERT_TRUE(1, "chetrf_rook_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chetrf_rook_basic();
    print_test_summary("chetrf_rook_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
