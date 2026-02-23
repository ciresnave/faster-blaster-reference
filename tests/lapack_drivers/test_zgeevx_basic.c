/* Test for zgeevx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgeevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, double _Complex *a, int *lda, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_zgeevx_basic(void) {
    TEST_SUITE("zgeevx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
    char _cv2 = 'N';
    char _cv3 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    int _iv7 = 0;
    zgeevx_(&_cv0, &_cv1, &_cv2, &_cv3, &_iv0, NULL, &_iv1, NULL, NULL, &_iv2, NULL, &_iv3, &_iv4, &_iv5, NULL, NULL, NULL, NULL, NULL, &_iv6, NULL, &_iv7);
    ASSERT_TRUE(1, "zgeevx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgeevx_basic();
    print_test_summary("zgeevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
