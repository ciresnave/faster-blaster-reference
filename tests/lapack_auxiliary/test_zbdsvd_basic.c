/* Test for zbdsvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zbdsvd_(char *uplo, char *compq, int *n, double *d, double *e, double *u, int *ldu, double *vt, int *ldvt, double *q, int *iq, double *work, int *iwork, int *info);

static void test_zbdsvd_basic(void) {
    TEST_SUITE("zbdsvd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_compq = 'N';
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_vt[4] = {0.0};
    int _p_ldvt = 0;
    static double _buf_q[4] = {0.0};
    int _p_iq = 0;
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        zbdsvd_(
        &_p_uplo,
        &_p_compq,
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_u,
        &_p_ldu,
        _buf_vt,
        &_p_ldvt,
        _buf_q,
        &_p_iq,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "zbdsvd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zbdsvd_basic();
    print_test_summary("zbdsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
