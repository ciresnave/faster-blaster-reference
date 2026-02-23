/**
 * vmath_trig.c — Vector trigonometric functions (24 ops)
 * Precision variants: s=float, d=double, c=float _Complex, z=double _Complex
 */
#include "blas_c23.h"
#include "complex_math_builtins.h"
#include "fb_math.h"

/* ---- sin ---- */
void fb_vssin(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = sinf(x[i]);
}
void fb_vdsin(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = sin(x[i]);
}
void fb_vcsin(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = csinf(x[i]);
}
void fb_vzsin(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = csin(x[i]);
}

/* ---- cos ---- */
void fb_vscos(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = cosf(x[i]);
}
void fb_vdcos(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = cos(x[i]);
}
void fb_vccos(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ccosf(x[i]);
}
void fb_vzcos(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ccos(x[i]);
}

/* ---- tan ---- */
void fb_vstan(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = tanf(x[i]);
}
void fb_vdtan(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = tan(x[i]);
}
void fb_vctan(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ctanf(x[i]);
}
void fb_vztan(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = ctan(x[i]);
}

/* ---- asin ---- */
void fb_vsasin(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = asinf(x[i]);
}
void fb_vdasin(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = asin(x[i]);
}
void fb_vcasin(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = casinf(x[i]);
}
void fb_vzasin(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = casin(x[i]);
}

/* ---- acos ---- */
void fb_vsacos(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = acosf(x[i]);
}
void fb_vdacos(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = acos(x[i]);
}
void fb_vcacos(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cacosf(x[i]);
}
void fb_vzacos(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cacos(x[i]);
}

/* ---- atan ---- */
void fb_vsatan(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = atanf(x[i]);
}
void fb_vdatan(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = atan(x[i]);
}
void fb_vcatan(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = catanf(x[i]);
}
void fb_vzatan(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = catan(x[i]);
}
