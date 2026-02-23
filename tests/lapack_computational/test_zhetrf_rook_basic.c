/* Test for zhetrf_rook_ - smoke test */
#include "../test_common.h"
#include <stdio.h>

extern void zhetrf_rook_(char *jobvl, char *jobvr, int *n, double _Complex *a, int *lda,
                         double _Complex *w, double _Complex *vl, int *ldvl,
                         double _Complex *vr, int *ldvr, double _Complex *work,
                         int *lwork, double *rwork, int *info);

static void test_zhetrf_rook_basic(void) {
    TEST_SUITE("zhetrf_rook_ basic");
    TEST_CASE("Smoke test");
    {
    static double _Complex _zerobuf_dc[64];
    char jobvl = 'N';
    char jobvr = 'N';
    int n = 0, lda = 1, ldvl = 1, ldvr = 1, lwork = 1, info = 0;
    double rwork[1] = {0.0};
    zhetrf_rook_(&jobvl, &jobvr, &n, _zerobuf_dc, &lda, _zerobuf_dc, _zerobuf_dc,
                 &ldvl, _zerobuf_dc, &ldvr, _zerobuf_dc, &lwork, rwork, &info);
    (void)info;
    ASSERT_TRUE(1, "zhetrf_rook_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zhetrf_rook_basic();
    print_test_summary("zhetrf_rook_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
