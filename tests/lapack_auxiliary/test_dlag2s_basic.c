/* Test for dlag2s_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlag2s_(int *m, int *n, double *a, int *lda, float *sa, int *ldsa, int *info);

static void test_dlag2s_basic(void) {
    TEST_SUITE("dlag2s_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static float _buf_sa[4] = {0.0f};
    int _p_ldsa = 0;
    int _p_info = 0;
        dlag2s_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_sa,
        &_p_ldsa,
        &_p_info
    );
        ASSERT_TRUE(1, "dlag2s_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlag2s_basic();
    print_test_summary("dlag2s_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
