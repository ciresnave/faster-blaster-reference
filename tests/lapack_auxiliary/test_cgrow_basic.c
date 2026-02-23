/* Test for cgrow_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgrow_(int *n, float *a, int *lda, float *af, int *ldaf, float *rowgrow);

static void test_cgrow_basic(void) {
    TEST_SUITE("cgrow_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_af[4] = {0.0f};
    int _p_ldaf = 0;
    static float _buf_rowgrow[4] = {0.0f};
        cgrow_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_af,
        &_p_ldaf,
        _buf_rowgrow
    );
        ASSERT_TRUE(1, "cgrow_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgrow_basic();
    print_test_summary("cgrow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
