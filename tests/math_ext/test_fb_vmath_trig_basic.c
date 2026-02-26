/*
 * test_fb_vmath_trig_basic.c — Basic tests for vectorised trig ops
 */
#include "fb_math.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void test_sin_s(void) {
    float x[4] = {0.0f, (float)(M_PI / 6), (float)(M_PI / 2), (float)M_PI};
    float y[4];
    fb_vssin(4, x, y);
    ASSERT_EQ_FLT(y[0], 0.0f, 1e-6f, "sin(0)=0");
    ASSERT_EQ_FLT(y[1], 0.5f, 1e-6f, "sin(pi/6)=0.5");
    ASSERT_EQ_FLT(y[2], 1.0f, 1e-6f, "sin(pi/2)=1");
    ASSERT_EQ_FLT(y[3], 0.0f, 1e-5f, "sin(pi)~0");
}

static void test_cos_d(void) {
    double x[3] = {0.0, M_PI / 3, M_PI};
    double y[3];
    fb_vdcos(3, x, y);
    ASSERT_EQ_DBL(y[0], 1.0, 1e-14, "cos(0)=1");
    ASSERT_EQ_DBL(y[1], 0.5, 1e-14, "cos(pi/3)=0.5");
    ASSERT_EQ_DBL(y[2], -1.0, 1e-14, "cos(pi)=-1");
}

static void test_atan_s(void) {
    float x[3] = {0.0f, 1.0f, -1.0f};
    float y[3];
    fb_vsatan(3, x, y);
    ASSERT_EQ_FLT(y[0], 0.0f, 1e-6f, "atan(0)=0");
    ASSERT_EQ_FLT(y[1], (float)(M_PI / 4), 1e-6f, "atan(1)=pi/4");
    ASSERT_EQ_FLT(y[2], (float)(-M_PI / 4), 1e-6f, "atan(-1)=-pi/4");
}

static void test_acos_s(void) {
    float x[3] = {0.0f, 0.5f, 1.0f};
    float y[3];
    fb_vsacos(3, x, y);
    ASSERT_EQ_FLT(y[0], (float)(M_PI / 2), 1e-6f, "acos(0)=pi/2");
    ASSERT_EQ_FLT(y[1], acosf(0.5f), 1e-6f, "acos(0.5)");
    ASSERT_EQ_FLT(y[2], 0.0f, 1e-6f, "acos(1)=0");
}

static void test_asin_s(void) {
    float x[3] = {0.0f, 0.5f, 1.0f};
    float y[3];
    fb_vsasin(3, x, y);
    ASSERT_EQ_FLT(y[0], 0.0f, 1e-6f, "asin(0)=0");
    ASSERT_EQ_FLT(y[1], asinf(0.5f), 1e-6f, "asin(0.5)");
    ASSERT_EQ_FLT(y[2], (float)(M_PI / 2), 1e-6f, "asin(1)=pi/2");
}

static void test_tan_d(void) {
    double x[3] = {0.0, M_PI / 4, -M_PI / 4};
    double y[3];
    fb_vdtan(3, x, y);
    ASSERT_EQ_DBL(y[0], 0.0, 1e-14, "tan(0)=0");
    ASSERT_EQ_DBL(y[1], 1.0, 1e-12, "tan(pi/4)=1");
    ASSERT_EQ_DBL(y[2], -1.0, 1e-12, "tan(-pi/4)=-1");
}

int main(void) {
    test_acos_s();
    test_asin_s();
    test_tan_d();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
