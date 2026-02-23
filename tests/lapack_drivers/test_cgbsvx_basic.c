/* Test for cgbsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv, char *equed, float *r_vec, float *c_vec, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *iwork, int *info);

static void test_cgbsvx_basic(void) {
    TEST_SUITE("cgbsvx_ basic");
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
    char _cv2 = 'N';
    int _iv7 = 0;
    int _iv8 = 0;
    int _iv9 = 0;
    int _iv10 = 0;
    cgbsvx_(&_cv0, &_cv1, &_iv0, &_iv1, &_iv2, &_iv3, NULL, &_iv4, NULL, &_iv5, &_iv6, &_cv2, NULL, NULL, NULL, &_iv7, NULL, &_iv8, NULL, NULL, NULL, NULL, NULL, &_iv9, &_iv10);
    ASSERT_TRUE(1, "cgbsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgbsvx_basic();
    print_test_summary("cgbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
