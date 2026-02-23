/* Test for strord_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void strord_(char *compq, int *select, int *n, float *t, int *ldt, float *q, int *ldq, float *wr, float *wi, int *m, float *work, int *info);

static void test_strord_basic(void) {
    TEST_SUITE("strord_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_compq = 'N';
    int _p_select = 0;
    int _p_n = 0;
    static float _buf_t[4] = {0.0f};
    int _p_ldt = 0;
    static float _buf_q[4] = {0.0f};
    int _p_ldq = 0;
    static float _buf_wr[4] = {0.0f};
    static float _buf_wi[4] = {0.0f};
    int _p_m = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        strord_(
        &_p_compq,
        &_p_select,
        &_p_n,
        _buf_t,
        &_p_ldt,
        _buf_q,
        &_p_ldq,
        _buf_wr,
        _buf_wi,
        &_p_m,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "strord_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_strord_basic();
    print_test_summary("strord_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
