/* Test for dlancb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlancb_(char *norm, int *n, int *kl, int *ku, double *ab, int *ldab, double *work);

static void test_dlancb_basic(void) {
    TEST_SUITE("dlancb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
    static double _buf_work[4] = {0.0};
        dlancb_(
        &_p_norm,
        &_p_n,
        &_p_kl,
        &_p_ku,
        _buf_ab,
        &_p_ldab,
        _buf_work
    );
        ASSERT_TRUE(1, "dlancb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlancb_basic();
    print_test_summary("dlancb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
