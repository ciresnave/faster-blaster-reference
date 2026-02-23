/* Test for dtr2sy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtr2sy_(char *uplo, char *diag, int *n, double *a, int *lda, double *b, int *ldb);

static void test_dtr2sy_basic(void) {
    TEST_SUITE("dtr2sy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
        dtr2sy_(
        &_p_uplo,
        &_p_diag,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb
    );
        ASSERT_TRUE(1, "dtr2sy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtr2sy_basic();
    print_test_summary("dtr2sy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
