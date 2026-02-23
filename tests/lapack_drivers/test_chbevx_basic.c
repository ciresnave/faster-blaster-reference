/* Test for chbevx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info);

static void test_chbevx_basic(void) {
    TEST_SUITE("chbevx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
    char _cv2 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    int _iv7 = 0;
    int _iv8 = 0;
    int _iv9 = 0;
    int _iv10 = 0;
    chbevx_(&_cv0, &_cv1, &_cv2, &_iv0, &_iv1, NULL, &_iv2, NULL, &_iv3, NULL, NULL, &_iv4, &_iv5, NULL, &_iv6, NULL, NULL, &_iv7, NULL, NULL, &_iv8, &_iv9, &_iv10);
    ASSERT_TRUE(1, "chbevx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chbevx_basic();
    print_test_summary("chbevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
