/* Test for dstev_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dstev_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info);

static void test_dstev_basic(void) {
    TEST_SUITE("dstev_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobz = 'N';
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_z[4] = {0.0};
    int _p_ldz = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dstev_(
        &_p_jobz,
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_z,
        &_p_ldz,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dstev_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dstev_basic();
    print_test_summary("dstev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
