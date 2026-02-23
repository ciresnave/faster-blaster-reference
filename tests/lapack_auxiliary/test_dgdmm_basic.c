/* Test for dgdmm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgdmm_(int *m, int *n, double *d, double *a, int *lda, double *result, int *ldresult, int *info);

static void test_dgdmm_basic(void) {
    TEST_SUITE("dgdmm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_result[4] = {0.0};
    int _p_ldresult = 0;
    int _p_info = 0;
        dgdmm_(
        &_p_m,
        &_p_n,
        _buf_d,
        _buf_a,
        &_p_lda,
        _buf_result,
        &_p_ldresult,
        &_p_info
    );
        ASSERT_TRUE(1, "dgdmm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgdmm_basic();
    print_test_summary("dgdmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
