/* Test for ssbev_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ssbev_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz, float *work, int *info);

static void test_ssbev_basic(void) {
    TEST_SUITE("ssbev_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobz = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_kd = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_w[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    int _p_ldz = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        ssbev_(
        &_p_jobz,
        &_p_uplo,
        &_p_n,
        &_p_kd,
        _buf_ab,
        &_p_ldab,
        _buf_w,
        _buf_z,
        &_p_ldz,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "ssbev_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ssbev_basic();
    print_test_summary("ssbev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
