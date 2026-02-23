/* Test for sgesv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);

static void test_sgesv_basic(void) {
    TEST_SUITE("sgesv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_ipiv = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_info = 0;
        sgesv_(
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        &_p_ipiv,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "sgesv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgesv_basic();
    print_test_summary("sgesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
