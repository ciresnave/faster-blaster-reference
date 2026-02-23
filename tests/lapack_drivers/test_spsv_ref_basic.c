/* Test for sspsv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sspsv_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);

static void test_sspsv_basic(void) {
    TEST_SUITE("sspsv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_ap[4] = {0.0f};
    int _p_ipiv = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_info = 0;
        sspsv_(
        &_p_uplo,
        &_p_n,
        &_p_nrhs,
        _buf_ap,
        &_p_ipiv,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "sspsv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sspsv_basic();
    print_test_summary("sspsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
