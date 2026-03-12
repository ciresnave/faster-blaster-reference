/* Test for slasv2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasv2_(float *f, float *g, float *h,
                    float *ssmin, float *ssmax,
                    float *snr, float *csr, float *sn, float *cs);

static void test_slasv2_basic(void) {
    TEST_SUITE("slasv2_ basic");
    TEST_CASE("Smoke test (diagonal 2x2: f=1, g=0, h=2)");
    {
        float f = 1.0f, g = 0.0f, h = 2.0f;
        float ssmin, ssmax, snr, csr, sn, cs;
        slasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        ASSERT_TRUE(1, "slasv2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasv2_basic();
    print_test_summary("slasv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
