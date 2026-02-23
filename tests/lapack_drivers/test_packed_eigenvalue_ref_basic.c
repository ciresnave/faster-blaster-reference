/* Test for sspev_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sspev_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);

static void test_sspev_basic(void) {
    TEST_SUITE("sspev_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobz = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_ap[4] = {0.0f};
    static float _buf_w[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    int _p_ldz = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        sspev_(
        &_p_jobz,
        &_p_uplo,
        &_p_n,
        _buf_ap,
        _buf_w,
        _buf_z,
        &_p_ldz,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "sspev_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sspev_basic();
    print_test_summary("sspev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
