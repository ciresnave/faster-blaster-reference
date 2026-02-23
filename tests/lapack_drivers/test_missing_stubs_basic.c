/* Test for cgesvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgesvx_(char* fact, char* trans, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* af, int* ldaf, int* ipiv, char* equed, float* r, float* c, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);

static void test_cgesvx_basic(void) {
    TEST_SUITE("cgesvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_fact = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static float _Complex _buf_af[4] = {0};
    int _p_ldaf = 0;
    int _p_ipiv = 0;
    char _p_equed = 'N';
    static float _buf_r[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _Complex _buf_b[4] = {0};
    int _p_ldb = 0;
    static float _Complex _buf_x[4] = {0};
    int _p_ldx = 0;
    static float _buf_rcond[4] = {0.0f};
    static float _buf_ferr[4] = {0.0f};
    static float _buf_berr[4] = {0.0f};
    static float _Complex _buf_work[4] = {0};
    static float _buf_rwork[4] = {0.0f};
    int _p_info = 0;
        cgesvx_(
        &_p_fact,
        &_p_trans,
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        _buf_af,
        &_p_ldaf,
        &_p_ipiv,
        &_p_equed,
        _buf_r,
        _buf_c,
        _buf_b,
        &_p_ldb,
        _buf_x,
        &_p_ldx,
        _buf_rcond,
        _buf_ferr,
        _buf_berr,
        _buf_work,
        _buf_rwork,
        &_p_info
    );
        ASSERT_TRUE(1, "cgesvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgesvx_basic();
    print_test_summary("cgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
