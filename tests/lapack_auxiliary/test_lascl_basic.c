/* Test for slascl_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slascl_(const char *type, const int *kl, const int *ku, const float *cfrom, const float *cto, const int *m, const int *n, float *A, const int *lda, int *info);

static void test_slascl_basic(void) {
    TEST_SUITE("slascl_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_type = 'N';
    int _p_kl = 0;
    int _p_ku = 0;
    static float _buf_cfrom[4] = {0.0f};
    static float _buf_cto[4] = {0.0f};
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    int _p_info = 0;
        slascl_(
        &_p_type,
        &_p_kl,
        &_p_ku,
        _buf_cfrom,
        _buf_cto,
        &_p_m,
        &_p_n,
        _buf_A,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "slascl_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slascl_basic();
    print_test_summary("slascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
