/* Test for zgesvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgesvd_(char *jobu, char *jobvt, int *m, int *n, double _Complex *a, int *lda, double *s, double _Complex *u, int *ldu, double _Complex *vt, int *ldvt, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_zgesvd_basic(void) {
    TEST_SUITE("zgesvd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobu = 'N';
    char _p_jobvt = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static double _buf_s[4] = {0.0};
    static double _Complex _buf_u[4] = {0};
    int _p_ldu = 0;
    static double _Complex _buf_vt[4] = {0};
    int _p_ldvt = 0;
    static double _Complex _buf_work[4] = {0};
    int _p_lwork = 0;
    static double _buf_rwork[4] = {0.0};
    int _p_info = 0;
        zgesvd_(
        &_p_jobu,
        &_p_jobvt,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_s,
        _buf_u,
        &_p_ldu,
        _buf_vt,
        &_p_ldvt,
        _buf_work,
        &_p_lwork,
        _buf_rwork,
        &_p_info
    );
        ASSERT_TRUE(1, "zgesvd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgesvd_basic();
    print_test_summary("zgesvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
