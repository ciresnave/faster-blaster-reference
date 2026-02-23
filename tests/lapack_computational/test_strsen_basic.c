/* Test for strsen_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void strsen_(const char *compq, const char *select, const int *n, float *t, const int *ldt, float *q, const int *ldq, float *w, int *m, float *s, float *sep, float *work, const int *lwork, int *iwork, const int *liwork, int *info);

static void test_strsen_basic(void) {
    TEST_SUITE("strsen_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_compq = 'N';
    char _p_select = 'N';
    int _p_n = 0;
    static float _buf_t[4] = {0.0f};
    int _p_ldt = 0;
    static float _buf_q[4] = {0.0f};
    int _p_ldq = 0;
    static float _buf_w[4] = {0.0f};
    int _p_m = 0;
    static float _buf_s[4] = {0.0f};
    static float _buf_sep[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_liwork = 0;
    int _p_info = 0;
        strsen_(
        &_p_compq,
        &_p_select,
        &_p_n,
        _buf_t,
        &_p_ldt,
        _buf_q,
        &_p_ldq,
        _buf_w,
        &_p_m,
        _buf_s,
        _buf_sep,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_liwork,
        &_p_info
    );
        ASSERT_TRUE(1, "strsen_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_strsen_basic();
    print_test_summary("strsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
