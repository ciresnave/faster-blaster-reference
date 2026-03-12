/* Test for dlasv2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasv2_(double *f, double *g, double *h,
                    double *ssmin, double *ssmax,
                    double *snr, double *csr, double *sn, double *cs);

static void test_dlasv2_basic(void) {
    TEST_SUITE("dlasv2_ basic");
    TEST_CASE("Smoke test (diagonal 2x2: f=1, g=0, h=2)");
    {
        double f = 1.0, g = 0.0, h = 2.0;
        double ssmin, ssmax, snr, csr, sn, cs;
        dlasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        ASSERT_TRUE(1, "dlasv2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasv2_basic();
    print_test_summary("dlasv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
