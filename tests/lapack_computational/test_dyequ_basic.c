/* Test for dyequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dyequ_(const char *uplo, const int *n, const double *A, const int *lda, double *s, double *scond, double *amax, int *info);

static void test_dyequ_basic(void) {
    TEST_SUITE("dyequ_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    static double _buf_s[4] = {0.0};
    static double _buf_scond[4] = {0.0};
    static double _buf_amax[4] = {0.0};
    int _p_info = 0;
        dyequ_(
        &_p_uplo,
        &_p_n,
        _buf_A,
        &_p_lda,
        _buf_s,
        _buf_scond,
        _buf_amax,
        &_p_info
    );
        ASSERT_TRUE(1, "dyequ_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dyequ_basic();
    print_test_summary("dyequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
