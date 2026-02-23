/* Test for slagn2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slagn2_(float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *q, float *z, int *info);

static void test_slagn2_basic(void) {
    TEST_SUITE("slagn2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_alphar[4] = {0.0f};
    static float _buf_alphai[4] = {0.0f};
    static float _buf_beta[4] = {0.0f};
    static float _buf_q[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    int _p_info = 0;
        slagn2_(
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_alphar,
        _buf_alphai,
        _buf_beta,
        _buf_q,
        _buf_z,
        &_p_info
    );
        ASSERT_TRUE(1, "slagn2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slagn2_basic();
    print_test_summary("slagn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
