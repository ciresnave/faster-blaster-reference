/* Test for slanp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slanp_(const char *norm, const char *uplo, int *n, float *ap, float *work, float *result);

static void test_slanp_basic(void) {
    TEST_SUITE("slanp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_ap[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    static float _buf_result[4] = {0.0f};
        slanp_(
        &_p_norm,
        &_p_uplo,
        &_p_n,
        _buf_ap,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "slanp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slanp_basic();
    print_test_summary("slanp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
