/* Test for cpivot_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cpivot_(char *direct, char *pivoting, int *m, int *n, float *a, int *lda, int *ipiv);

static void test_cpivot_basic(void) {
    TEST_SUITE("cpivot_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_direct = 'N';
    char _p_pivoting = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_ipiv = 0;
        cpivot_(
        &_p_direct,
        &_p_pivoting,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_ipiv
    );
        ASSERT_TRUE(1, "cpivot_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cpivot_basic();
    print_test_summary("cpivot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
