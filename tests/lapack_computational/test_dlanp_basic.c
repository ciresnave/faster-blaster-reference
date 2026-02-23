/* Test for dlanp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlanp_(const char *norm, const char *uplo, int *n, double *ap, double *work, double *result);

static void test_dlanp_basic(void) {
    TEST_SUITE("dlanp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_ap[4] = {0.0};
    static double _buf_work[4] = {0.0};
    static double _buf_result[4] = {0.0};
        dlanp_(
        &_p_norm,
        &_p_uplo,
        &_p_n,
        _buf_ap,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "dlanp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlanp_basic();
    print_test_summary("dlanp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
