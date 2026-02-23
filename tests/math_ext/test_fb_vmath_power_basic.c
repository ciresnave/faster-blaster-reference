/*
 * test_fb_vmath_power_basic.c
 */
#include "fb_math.h"
#include "test_common.h"
#include <math.h>


int main(void) {
    printf("=== fb_vmath_power tests ===\n");

    double xs[4] = {0.0, 1.0, 4.0, 9.0};
    double ys[4];

    fb_vdsqrt(4, xs, ys);
    ASSERT_EQ_DBL(ys[0], 0.0, 1e-14, "sqrt(0)=0");
    ASSERT_EQ_DBL(ys[1], 1.0, 1e-14, "sqrt(1)=1");
    ASSERT_EQ_DBL(ys[2], 2.0, 1e-14, "sqrt(4)=2");
    ASSERT_EQ_DBL(ys[3], 3.0, 1e-14, "sqrt(9)=3");

    /* cbrt */
    double xc[3] = {-8.0, 0.0, 27.0};
    double yc[3];
    fb_vdcbrt(3, xc, yc);
    ASSERT_EQ_DBL(yc[0], -2.0, 1e-12, "cbrt(-8)=-2");
    ASSERT_EQ_DBL(yc[1], 0.0, 1e-14, "cbrt(0)=0");
    ASSERT_EQ_DBL(yc[2], 3.0, 1e-12, "cbrt(27)=3");

    /* pow single precision */
    float xp[3] = {2.0f, 3.0f, 4.0f};
    float ep[3] = {3.0f, 2.0f, 0.5f};
    float yp[3];
    fb_vspow(3, xp, ep, yp);
    ASSERT_EQ_FLT(yp[0], 8.0f, 1e-5f, "2^3=8");
    ASSERT_EQ_FLT(yp[1], 9.0f, 1e-5f, "3^2=9");
    ASSERT_EQ_FLT(yp[2], 2.0f, 1e-5f, "4^0.5=2");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
