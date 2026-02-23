/* Test for dbcon_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dbcon_(char *uplo, char *diag, int *n, int *kd, double *ab, int *ldab, double *anorm, double *rcond, double *work, int *info);

static void test_dbcon_basic(void) {
    TEST_SUITE("dbcon_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    int _p_kd = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
    static double _buf_anorm[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dbcon_(
        &_p_uplo,
        &_p_diag,
        &_p_n,
        &_p_kd,
        _buf_ab,
        &_p_ldab,
        _buf_anorm,
        _buf_rcond,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dbcon_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dbcon_basic();
    print_test_summary("dbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
