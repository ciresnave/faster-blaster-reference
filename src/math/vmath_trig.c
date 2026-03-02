/**
 * vmath_trig.c — Vector trigonometric functions (24 ops)
 * Precision variants: s=float, d=double, c=float _Complex, z=double _Complex
 */
#include "blas_c23.h"
#include "complex_math_builtins.h"
#include "fb_math.h"

/* ---- sin ---- */
FBR_EXPORT void fb_vssin(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = sinf(x[i]);
}
FBR_EXPORT void fb_vdsin(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = sin(x[i]);
}
FBR_EXPORT void fb_vcsin(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = csinf(x[i]);
}
FBR_EXPORT void fb_vzsin(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = csin(x[i]);
}

/* ---- cos ---- */
FBR_EXPORT void fb_vscos(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = cosf(x[i]);
}
FBR_EXPORT void fb_vdcos(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = cos(x[i]);
}
FBR_EXPORT void fb_vccos(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ccosf(x[i]);
}
FBR_EXPORT void fb_vzcos(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ccos(x[i]);
}

/* ---- tan ---- */
FBR_EXPORT void fb_vstan(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = tanf(x[i]);
}
FBR_EXPORT void fb_vdtan(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = tan(x[i]);
}
FBR_EXPORT void fb_vctan(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ctanf(x[i]);
}
FBR_EXPORT void fb_vztan(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ctan(x[i]);
}

/* ---- asin ---- */
FBR_EXPORT void fb_vsasin(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = asinf(x[i]);
}
FBR_EXPORT void fb_vdasin(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = asin(x[i]);
}
FBR_EXPORT void fb_vcasin(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = casinf(x[i]);
}
FBR_EXPORT void fb_vzasin(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = casin(x[i]);
}

/* ---- acos ---- */
FBR_EXPORT void fb_vsacos(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = acosf(x[i]);
}
FBR_EXPORT void fb_vdacos(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = acos(x[i]);
}
FBR_EXPORT void fb_vcacos(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cacosf(x[i]);
}
FBR_EXPORT void fb_vzacos(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cacos(x[i]);
}

/* ---- atan ---- */
FBR_EXPORT void fb_vsatan(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = atanf(x[i]);
}
FBR_EXPORT void fb_vdatan(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = atan(x[i]);
}
FBR_EXPORT void fb_vcatan(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = catanf(x[i]);
}
FBR_EXPORT void fb_vzatan(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = catan(x[i]);
}
