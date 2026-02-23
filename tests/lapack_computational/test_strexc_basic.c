/* Test for strexc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void strexc_(const char *compq, const int *n, float *t, const int *ldt, float *q, const int *ldq, int *ifst, int *ilst, float *work, int *info);

static void test_strexc_basic(void) {
    TEST_SUITE("strexc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_compq = 'N';
    int _p_n = 0;
    static float _buf_t[4] = {0.0f};
    int _p_ldt = 0;
    static float _buf_q[4] = {0.0f};
    int _p_ldq = 0;
    int _p_ifst = 0;
    int _p_ilst = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        strexc_(
        &_p_compq,
        &_p_n,
        _buf_t,
        &_p_ldt,
        _buf_q,
        &_p_ldq,
        &_p_ifst,
        &_p_ilst,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "strexc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_strexc_basic();
    print_test_summary("strexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
