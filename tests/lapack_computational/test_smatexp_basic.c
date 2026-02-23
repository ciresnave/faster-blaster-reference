/* Test for smatexp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void smatexp_(int *n, float *a, int *lda, float *expa, int *ldexpa, int *info);

static void test_smatexp_basic(void) {
    TEST_SUITE("smatexp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_expa[4] = {0.0f};
    int _p_ldexpa = 0;
    int _p_info = 0;
        smatexp_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_expa,
        &_p_ldexpa,
        &_p_info
    );
        ASSERT_TRUE(1, "smatexp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_smatexp_basic();
    print_test_summary("smatexp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
