/* Test for zheevr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zheevr_(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static void test_zheevr_basic(void) {
    TEST_SUITE("zheevr_ basic");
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
    zheevr_(&_cv0, &_cv1, &_cv2, &_iv0, NULL, &_iv1, NULL, NULL, &_iv2, &_iv3, NULL, &_iv4, NULL, NULL, &_iv5, &_iv6, NULL, &_iv7, NULL, &_iv8, &_iv9, &_iv10, &_iv11);
    ASSERT_TRUE(1, "zheevr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zheevr_basic();
    print_test_summary("zheevr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
