/* Test for dlasv3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasv3_(double *f, double *g, double *h, double *sv1, double *sv2, double *ssmin, double *ssmax, double *snr, double *thr, int *info);

static void test_dlasv3_basic(void) {
    TEST_SUITE("dlasv3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_f[4] = {0.0};
    static double _buf_g[4] = {0.0};
    static double _buf_h[4] = {0.0};
    static double _buf_sv1[4] = {0.0};
    static double _buf_sv2[4] = {0.0};
    static double _buf_ssmin[4] = {0.0};
    static double _buf_ssmax[4] = {0.0};
    static double _buf_snr[4] = {0.0};
    static double _buf_thr[4] = {0.0};
    int _p_info = 0;
        dlasv3_(
        _buf_f,
        _buf_g,
        _buf_h,
        _buf_sv1,
        _buf_sv2,
        _buf_ssmin,
        _buf_ssmax,
        _buf_snr,
        _buf_thr,
        &_p_info
    );
        ASSERT_TRUE(1, "dlasv3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasv3_basic();
    print_test_summary("dlasv3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
