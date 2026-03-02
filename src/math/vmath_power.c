/**
 * vmath_power.c — Vector power and root functions (24 ops)
 */
#include "blas_c23.h"
#include "complex_math_builtins.h"
#include "fb_math.h"

/* pow — two-arg */
FBR_EXPORT void fb_vspow(int n, const float *a, const float *b, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = powf(a[i], b[i]);
}
FBR_EXPORT void fb_vdpow(int n, const double *a, const double *b, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = pow(a[i], b[i]);
}
FBR_EXPORT void fb_vcpow(int n, const float _Complex *a, const float _Complex *b, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cpowf(a[i], b[i]);
}
FBR_EXPORT void fb_vzpow(int n, const double _Complex *a, const double _Complex *b, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cpow(a[i], b[i]);
}

/* sqrt */
FBR_EXPORT void fb_vssqrt(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = sqrtf(x[i]);
}
FBR_EXPORT void fb_vdsqrt(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = sqrt(x[i]);
}
FBR_EXPORT void fb_vcsqrt(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = csqrtf(x[i]);
}
FBR_EXPORT void fb_vzsqrt(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = csqrt(x[i]);
}

/* invsqrt = 1/sqrt(x) */
FBR_EXPORT void fb_vsinvsqrt(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = 1.0f / sqrtf(x[i]);
}
FBR_EXPORT void fb_vdinvsqrt(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = 1.0 / sqrt(x[i]);
}
FBR_EXPORT void fb_vcinvsqrt(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = 1.0f / csqrtf(x[i]);
}
FBR_EXPORT void fb_vzinvsqrt(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = 1.0 / csqrt(x[i]);
}

/* invcbrt = 1/cbrt(x) */
FBR_EXPORT void fb_vsinvcbrt(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = 1.0f / cbrtf(x[i]);
}
FBR_EXPORT void fb_vdinvcbrt(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = 1.0 / cbrt(x[i]);
}
FBR_EXPORT void fb_vcinvcbrt(int n, const float _Complex *x, float _Complex *y) {
    const float _Complex one_third = 0.333333333333333f + 0.0f * _Complex_I;
    for (int i = 0; i < n; i++)
        y[i] = 1.0f / cpowf(x[i], one_third);
}
FBR_EXPORT void fb_vzinvcbrt(int n, const double _Complex *x, double _Complex *y) {
    const double _Complex one_third = 0.3333333333333333 + 0.0 * _Complex_I;
    for (int i = 0; i < n; i++)
        y[i] = 1.0 / cpow(x[i], one_third);
}

/* cbrt — standard C has cbrt for real, use cpow(x,1/3) for complex */
FBR_EXPORT void fb_vscbrt(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = cbrtf(x[i]);
}
FBR_EXPORT void fb_vdcbrt(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = cbrt(x[i]);
}
FBR_EXPORT void fb_vccbrt(int n, const float _Complex *x, float _Complex *y) {
    const float _Complex one_third = 0.333333333333333f + 0.0f * _Complex_I;
    for (int i = 0; i < n; i++)
        y[i] = cpowf(x[i], one_third);
}
FBR_EXPORT void fb_vzcbrt(int n, const double _Complex *x, double _Complex *y) {
    const double _Complex one_third = 0.3333333333333333 + 0.0 * _Complex_I;
    for (int i = 0; i < n; i++)
        y[i] = cpow(x[i], one_third);
}

/* pow2o3 = x^(2/3) */
FBR_EXPORT void fb_vspow2o3(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = powf(fabsf(x[i]), 0.6666667f);
}
FBR_EXPORT void fb_vdpow2o3(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = pow(fabs(x[i]), 0.6666666666666666);
}
FBR_EXPORT void fb_vcpow2o3(int n, const float _Complex *x, float _Complex *y) {
    const float _Complex e = 0.6666666666666667f + 0.0f * _Complex_I;
    for (int i = 0; i < n; i++)
        y[i] = cpowf(x[i], e);
}
FBR_EXPORT void fb_vzpow2o3(int n, const double _Complex *x, double _Complex *y) {
    const double _Complex e = 0.6666666666666667 + 0.0 * _Complex_I;
    for (int i = 0; i < n; i++)
        y[i] = cpow(x[i], e);
}

/* pow3o2 = x^(3/2) */
FBR_EXPORT void fb_vspow3o2(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = powf(x[i], 1.5f);
}
FBR_EXPORT void fb_vdpow3o2(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = pow(x[i], 1.5);
}
FBR_EXPORT void fb_vcpow3o2(int n, const float _Complex *x, float _Complex *y) {
    const float _Complex e = 1.5f + 0.0f * _Complex_I;
    for (int i = 0; i < n; i++)
        y[i] = cpowf(x[i], e);
}
FBR_EXPORT void fb_vzpow3o2(int n, const double _Complex *x, double _Complex *y) {
    const double _Complex e = 1.5 + 0.0 * _Complex_I;
    for (int i = 0; i < n; i++)
        y[i] = cpow(x[i], e);
}
