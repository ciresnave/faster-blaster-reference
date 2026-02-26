/*
 * test_fb_vmath_explog_basic.c
 */
#include "fb_math.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#ifndef M_E
#define M_E 2.71828182845904523536
#endif

int main(void) {
    printf("=== fb_vmath_explog tests ===\n");

    /* exp */
    double xe[3] = {0.0, 1.0, 2.0};
    double ye[3];
    fb_vdexp(3, xe, ye);
    ASSERT_EQ_DBL(ye[0], 1.0, 1e-14, "exp(0)=1");
    ASSERT_EQ_DBL(ye[1], M_E, 1e-14, "exp(1)=e");
    ASSERT_EQ_DBL(ye[2], M_E * M_E, 1e-12, "exp(2)=e^2");

    /* log */
    double xl[3] = {1.0, M_E, M_E * M_E};
    double yl[3];
    fb_vdlog(3, xl, yl);
    ASSERT_EQ_DBL(yl[0], 0.0, 1e-14, "log(1)=0");
    ASSERT_EQ_DBL(yl[1], 1.0, 1e-14, "log(e)=1");
    ASSERT_EQ_DBL(yl[2], 2.0, 1e-14, "log(e^2)=2");

    /* log10 single */
    float xf[3] = {1.0f, 10.0f, 100.0f};
    float yf[3];
    fb_vslog10(3, xf, yf);
    ASSERT_EQ_FLT(yf[0], 0.0f, 1e-6f, "log10(1)=0");
    ASSERT_EQ_FLT(yf[1], 1.0f, 1e-6f, "log10(10)=1");
    ASSERT_EQ_FLT(yf[2], 2.0f, 1e-6f, "log10(100)=2");

    /* exp2: 2^0=1, 2^1=2, 2^3=8 */
    double xe2[3] = {0.0, 1.0, 3.0};
    double ye2[3];
    fb_vdexp2(3, xe2, ye2);
    ASSERT_EQ_DBL(ye2[0], 1.0, 1e-14, "exp2(0)=1");
    ASSERT_EQ_DBL(ye2[1], 2.0, 1e-14, "exp2(1)=2");
    ASSERT_EQ_DBL(ye2[2], 8.0, 1e-12, "exp2(3)=8");

    /* log2: log2(1)=0, log2(8)=3 */
    double xl2[3] = {1.0, 2.0, 8.0};
    double yl2[3];
    fb_vdlog2(3, xl2, yl2);
    ASSERT_EQ_DBL(yl2[0], 0.0, 1e-14, "log2(1)=0");
    ASSERT_EQ_DBL(yl2[1], 1.0, 1e-14, "log2(2)=1");
    ASSERT_EQ_DBL(yl2[2], 3.0, 1e-12, "log2(8)=3");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
