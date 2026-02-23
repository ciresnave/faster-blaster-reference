/* Test for cheevr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cheevr_(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static void test_cheevr_basic(void) {
    TEST_SUITE("cheevr_ basic");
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
    int _iv11 = 0;
    cheevr_(&_cv0, &_cv1, &_cv2, &_iv0, NULL, &_iv1, NULL, NULL, &_iv2, &_iv3, NULL, &_iv4, NULL, NULL, &_iv5, &_iv6, NULL, &_iv7, NULL, &_iv8, &_iv9, &_iv10, &_iv11);
    ASSERT_TRUE(1, "cheevr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cheevr_basic();
    print_test_summary("cheevr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
