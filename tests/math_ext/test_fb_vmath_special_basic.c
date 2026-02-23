/*
 * test_fb_vmath_special_basic.c
 */
#include "fb_math.h"
#include "test_common.h"
#include <math.h>


int main(void) {
    printf("=== fb_vmath_special tests ===\n");

    /* erf: erf(0)=0, erf(inf)~1 */
    double xe[4] = {0.0, 0.5, 1.0, 3.0};
    double ye[4];
    fb_vderf(4, xe, ye);
    ASSERT_EQ_DBL(ye[0], 0.0, 1e-14, "erf(0)=0");
    ASSERT_EQ_DBL(ye[1], erf(0.5), 1e-10, "erf(0.5)");
    ASSERT_EQ_DBL(ye[2], erf(1.0), 1e-10, "erf(1)");

    /* lgamma: lgamma(1)=0, lgamma(2)=0 */
    double xl[3] = {1.0, 2.0, 3.0};
    double yl[3];
    fb_vdlgamma(3, xl, yl);
    ASSERT_EQ_DBL(yl[0], 0.0, 1e-10, "lgamma(1)=0");
    ASSERT_EQ_DBL(yl[1], 0.0, 1e-10, "lgamma(2)=0");

    /* tgamma: tgamma(1)=1, tgamma(5)=24 */
    double xg[2] = {1.0, 5.0};
    double yg[2];
    fb_vdtgamma(2, xg, yg);
    ASSERT_EQ_DBL(yg[0], 1.0, 1e-10, "tgamma(1)=1");
    ASSERT_EQ_DBL(yg[1], 24.0, 1e-8, "tgamma(5)=24");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
