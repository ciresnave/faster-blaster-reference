/**
 * vmath_hyperbolic.c — Vector hyperbolic functions (24 ops)
 */
#include "blas_c23.h"
#include "complex_math_builtins.h"
#include "fb_math.h"

FBR_EXPORT void fb_vssinh(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = sinhf(x[i]);
}
FBR_EXPORT void fb_vdsinh(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = sinh(x[i]);
}
FBR_EXPORT void fb_vcsinh(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = csinhf(x[i]);
}
FBR_EXPORT void fb_vzsinh(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = csinh(x[i]);
}

FBR_EXPORT void fb_vscosh(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = coshf(x[i]);
}
FBR_EXPORT void fb_vdcosh(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = cosh(x[i]);
}
FBR_EXPORT void fb_vccosh(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ccoshf(x[i]);
}
FBR_EXPORT void fb_vzcosh(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ccosh(x[i]);
}

FBR_EXPORT void fb_vstanh(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = tanhf(x[i]);
}
FBR_EXPORT void fb_vdtanh(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = tanh(x[i]);
}
FBR_EXPORT void fb_vctanh(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ctanhf(x[i]);
}
FBR_EXPORT void fb_vztanh(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ctanh(x[i]);
}

FBR_EXPORT void fb_vsasinh(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = asinhf(x[i]);
}
FBR_EXPORT void fb_vdasinh(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = asinh(x[i]);
}
FBR_EXPORT void fb_vcasinh(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = casinhf(x[i]);
}
FBR_EXPORT void fb_vzasinh(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = casinh(x[i]);
}

FBR_EXPORT void fb_vsacosh(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = acoshf(x[i]);
}
FBR_EXPORT void fb_vdacosh(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = acosh(x[i]);
}
FBR_EXPORT void fb_vcacosh(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cacoshf(x[i]);
}
FBR_EXPORT void fb_vzacosh(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cacosh(x[i]);
}

FBR_EXPORT void fb_vsatanh(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = atanhf(x[i]);
}
FBR_EXPORT void fb_vdatanh(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = atanh(x[i]);
}
FBR_EXPORT void fb_vcatanh(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = catanhf(x[i]);
}
FBR_EXPORT void fb_vzatanh(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = catanh(x[i]);
}
