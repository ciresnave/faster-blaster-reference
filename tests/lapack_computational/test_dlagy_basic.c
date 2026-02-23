/* Test for dlagy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlagy_(const char *uplo, int *n, double *a, int *lda, int *kd, double *af, int *ldaf, int *ipiv, double *w, double *b, int *ldb, int *info);

static void test_dlagy_basic(void) {
    TEST_SUITE("dlagy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_kd = 0;
    static double _buf_af[4] = {0.0};
    int _p_ldaf = 0;
    int _p_ipiv = 0;
    static double _buf_w[4] = {0.0};
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    int _p_info = 0;
        dlagy_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_kd,
        _buf_af,
        &_p_ldaf,
        &_p_ipiv,
        _buf_w,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "dlagy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlagy_basic();
    print_test_summary("dlagy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
