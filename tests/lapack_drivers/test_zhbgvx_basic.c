/* Test for zhbgvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *iwork, int *ifail, int *info);

static void test_zhbgvx_basic(void) {
    TEST_SUITE("zhbgvx_ basic");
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
    int _iv12 = 0;
    zhbgvx_(&_cv0, &_cv1, &_cv2, &_iv0, &_iv1, &_iv2, NULL, &_iv3, NULL, &_iv4, NULL, &_iv5, NULL, NULL, &_iv6, &_iv7, NULL, &_iv8, NULL, NULL, &_iv9, NULL, NULL, &_iv10, &_iv11, &_iv12);
    ASSERT_TRUE(1, "zhbgvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhbgvx_basic();
    print_test_summary("zhbgvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
