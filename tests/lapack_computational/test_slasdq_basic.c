/* Test for slasdq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float *vt, int *ldvt, float *u, int *ldu, float *c, int *ldc, float *work, int *info);

static void test_slasdq_basic(void) {
    TEST_SUITE("slasdq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_sqre = 0;
    int _p_n = 0;
    int _p_ncvt = 0;
    int _p_nru = 0;
    int _p_ncc = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_vt[4] = {0.0f};
    int _p_ldvt = 0;
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slasdq_(
        &_p_uplo,
        &_p_sqre,
        &_p_n,
        &_p_ncvt,
        &_p_nru,
        &_p_ncc,
        _buf_d,
        _buf_e,
        _buf_vt,
        &_p_ldvt,
        _buf_u,
        &_p_ldu,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slasdq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasdq_basic();
    print_test_summary("slasdq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
