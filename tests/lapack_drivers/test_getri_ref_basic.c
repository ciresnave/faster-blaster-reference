/* Test for sgetri_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgetri_(int *n, float *a, int *lda, const int *ipiv, float *work, int *lwork, int *info);

static void test_sgetri_basic(void) {
    TEST_SUITE("sgetri_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_ipiv = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        sgetri_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_ipiv,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sgetri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgetri_basic();
    print_test_summary("sgetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
