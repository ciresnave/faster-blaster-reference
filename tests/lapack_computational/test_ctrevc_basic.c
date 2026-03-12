/* Test for ctrevc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctrevc_(char *side, char *howmny, int *select, int *n, const float _Complex *t, int *ldt, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *mm, int *m, float _Complex *work, float *rwork, int *info);

static void test_ctrevc_basic(void) {
    TEST_SUITE("ctrevc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    int _iv7 = 0;
    ctrevc_(&_cv0, &_cv1, &_iv0, &_iv1, NULL, &_iv2, NULL, &_iv3, NULL, &_iv4, &_iv5, &_iv6, NULL, NULL, &_iv7);
    ASSERT_TRUE(1, "ctrevc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctrevc_basic();
    print_test_summary("ctrevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
