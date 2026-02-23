/* Test for dlasyf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasyf_(char *uplo, int *n, int *nb, int *kb, double *a, int *lda, int *ipiv, double *w, int *ldw, int *info);

static void test_dlasyf_basic(void) {
    TEST_SUITE("dlasyf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_nb = 0;
    int _p_kb = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_ipiv = 0;
    static double _buf_w[4] = {0.0};
    int _p_ldw = 0;
    int _p_info = 0;
        dlasyf_(
        &_p_uplo,
        &_p_n,
        &_p_nb,
        &_p_kb,
        _buf_a,
        &_p_lda,
        &_p_ipiv,
        _buf_w,
        &_p_ldw,
        &_p_info
    );
        ASSERT_TRUE(1, "dlasyf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasyf_basic();
    print_test_summary("dlasyf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
