/*
 * test_fb_vmath_hyperbolic_basic.c
 */
#include "fb_math.h"
#include "test_common.h"
#include "complex_math_builtins.h"


int main(void) {
    printf("=== fb_vmath_hyperbolic tests ===\n");

    /* sinh(0)=0, cosh(0)=1, tanh(0)=0 */
    float xs[3] = {0.0f, 1.0f, -1.0f};
    float ys[3];

    fb_vssinh(3, xs, ys);
    ASSERT_EQ_FLT(ys[0], 0.0f, 1e-6f, "sinh(0)=0");
    ASSERT_EQ_FLT(ys[1], sinhf(1.0f), 1e-5f, "sinh(1)");
    ASSERT_EQ_FLT(ys[2], sinhf(-1.0f), 1e-5f, "sinh(-1)");

    fb_vscosh(3, xs, ys);
    ASSERT_EQ_FLT(ys[0], 1.0f, 1e-6f, "cosh(0)=1");

    float xt[1] = {0.0f};
    float yt[1];
    fb_vstanh(1, xt, yt);
    ASSERT_EQ_FLT(yt[0], 0.0f, 1e-6f, "tanh(0)=0");

    /* double acidh */
    double xd[2] = {0.0, 1.0};
    double yd[2];
    fb_vdasinh(2, xd, yd);
    ASSERT_EQ_DBL(yd[0], 0.0, 1e-14, "asinh(0)=0");

    /* acosh(1)=0, acosh(cosh(2))=2 */
    double xac[3] = {1.0, cosh(1.0), cosh(2.0)};
    double yac[3];
    fb_vdacosh(3, xac, yac);
    ASSERT_EQ_DBL(yac[0], 0.0, 1e-12, "acosh(1)=0");
    ASSERT_EQ_DBL(yac[1], 1.0, 1e-12, "acosh(cosh(1))=1");

    /* atanh(0)=0, atanh(0.5) */
    float xat[2] = {0.0f, 0.5f};
    float yat[2];
    fb_vsatanh(2, xat, yat);
    ASSERT_EQ_FLT(yat[0], 0.0f, 1e-6f, "atanh(0)=0");
    ASSERT_EQ_FLT(yat[1], atanhf(0.5f), 1e-6f, "atanh(0.5)");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
