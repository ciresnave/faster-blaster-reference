/*
 * test_fb_vmath_special_basic.c
 */
#include "fb_math.h"
#include "test_common.h"
#include "complex_math_builtins.h"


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

    /* gamma (via fb_vdgamma): same as tgamma */
    double xgg[2] = {1.0, 4.0};
    double ygg[2];
    fb_vdgamma(2, xgg, ygg);
    ASSERT_EQ_DBL(ygg[0], 1.0, 1e-10, "gamma(1)=1");
    ASSERT_EQ_DBL(ygg[1], 6.0, 1e-8, "gamma(4)=6");

    /* erfc: erfc(0)=1, erfc(inf)=0 */
    double xec[3] = {0.0, 1.0, 3.0};
    double yec[3];
    fb_vderfc(3, xec, yec);
    ASSERT_EQ_DBL(yec[0], 1.0, 1e-14, "erfc(0)=1");
    ASSERT_EQ_DBL(yec[1], erfc(1.0), 1e-10, "erfc(1)");

    /* erfinv: erfinv(0)=0 */
    double xei[2] = {0.0, erf(1.0)};
    double yei[2];
    fb_vderfinv(2, xei, yei);
    ASSERT_EQ_DBL(yei[0], 0.0, 1e-10, "erfinv(0)=0");
    ASSERT_EQ_DBL(yei[1], 1.0, 1e-6, "erfinv(erf(1))=1");

    /* j0: j0(0)=1 */
    float xj0[2] = {0.0f, 1.0f};
    float yj0[2];
    fb_vsj0(2, xj0, yj0);
    ASSERT_EQ_FLT(yj0[0], 1.0f, 1e-6f, "j0(0)=1");

    /* j1: j1(0)=0 */
    float xj1[2] = {0.0f, 1.0f};
    float yj1[2];
    fb_vsj1(2, xj1, yj1);
    ASSERT_EQ_FLT(yj1[0], 0.0f, 1e-6f, "j1(0)=0");

    /* y0: y0 at positive value */
    float xy0[1] = {1.0f};
    float yy0[1];
    fb_vsy0(1, xy0, yy0);
    ASSERT_EQ_FLT(yy0[0], 0.08825696f, 1e-5f, "y0(1)"); /* y0(1.0) = 0.08825696421567695 */

    /* y1: y1 at positive value */
    float xy1[1] = {1.0f};
    float yy1[1];
    fb_vsy1(1, xy1, yy1);
    ASSERT_EQ_FLT(yy1[0], -0.78121282f, 1e-5f, "y1(1)"); /* y1(1.0) = -0.7812128213002887 */

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
