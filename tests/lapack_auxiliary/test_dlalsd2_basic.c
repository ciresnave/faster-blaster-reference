/* Test for dlalsd2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlalsd2_(char *uplo, int *smlsiz, int *n, int *nrhs, double *d, double *e, double *b, int *ldb, double *rcond, int *rank, double *work, int *lwork, int *iwork, int *info);

static void test_dlalsd2_basic(void) {
    TEST_SUITE("dlalsd2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_smlsiz = 0;
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_rcond[4] = {0.0};
    int _p_rank = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_info = 0;
        dlalsd2_(
        &_p_uplo,
        &_p_smlsiz,
        &_p_n,
        &_p_nrhs,
        _buf_d,
        _buf_e,
        _buf_b,
        &_p_ldb,
        _buf_rcond,
        &_p_rank,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dlalsd2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlalsd2_basic();
    print_test_summary("dlalsd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
