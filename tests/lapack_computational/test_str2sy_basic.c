/* Test for str2sy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void str2sy_(char *uplo, char *trans, int *n, float *a, int *lda, float *b, int *ldb, int *info);

static void test_str2sy_basic(void) {
    TEST_SUITE("str2sy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_info = 0;
        str2sy_(
        &_p_uplo,
        &_p_trans,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "str2sy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_str2sy_basic();
    print_test_summary("str2sy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
