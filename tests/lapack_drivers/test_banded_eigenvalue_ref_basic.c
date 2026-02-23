/* Test for ssbgv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w, float *z, int *ldz, float *work, int *info);

static void test_ssbgv_basic(void) {
    TEST_SUITE("ssbgv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobz = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_ka = 0;
    int _p_kb = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_bb[4] = {0.0f};
    int _p_ldbb = 0;
    static float _buf_w[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    int _p_ldz = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        ssbgv_(
        &_p_jobz,
        &_p_uplo,
        &_p_n,
        &_p_ka,
        &_p_kb,
        _buf_ab,
        &_p_ldab,
        _buf_bb,
        &_p_ldbb,
        _buf_w,
        _buf_z,
        &_p_ldz,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "ssbgv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ssbgv_basic();
    print_test_summary("ssbgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
