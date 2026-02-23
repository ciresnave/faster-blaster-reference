/* Test for slasv3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasv3_(float *f, float *g, float *h, float *sv1, float *sv2, float *ssmin, float *ssmax, float *snr, float *thr, int *info);

static void test_slasv3_basic(void) {
    TEST_SUITE("slasv3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_f[4] = {0.0f};
    static float _buf_g[4] = {0.0f};
    static float _buf_h[4] = {0.0f};
    static float _buf_sv1[4] = {0.0f};
    static float _buf_sv2[4] = {0.0f};
    static float _buf_ssmin[4] = {0.0f};
    static float _buf_ssmax[4] = {0.0f};
    static float _buf_snr[4] = {0.0f};
    static float _buf_thr[4] = {0.0f};
    int _p_info = 0;
        slasv3_(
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
        ASSERT_TRUE(1, "slasv3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasv3_basic();
    print_test_summary("slasv3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
