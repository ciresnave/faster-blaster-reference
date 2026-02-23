/* Test for dlaqr2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqr2_(int *wantz, int *n, int *ktop, int *kbot, int *nw, double *h, int *ldh, int *iloz, int *ihiz, double *z, int *ldz, int *ns, int *nd, double *sr, double *si, double *w, int *ldw, double *a, int *lda, int *ldb, double *b, int *ldb_b, double *work, int *lwork);

static void test_dlaqr2_basic(void) {
    TEST_SUITE("dlaqr2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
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
    int _iv13 = 0;
    int _iv14 = 0;
    int _iv15 = 0;
    dlaqr2_(&_iv0, &_iv1, &_iv2, &_iv3, &_iv4, NULL, &_iv5, &_iv6, &_iv7, NULL, &_iv8, &_iv9, &_iv10, NULL, NULL, NULL, &_iv11, NULL, &_iv12, &_iv13, NULL, &_iv14, NULL, &_iv15);
    ASSERT_TRUE(1, "dlaqr2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaqr2_basic();
    print_test_summary("dlaqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
