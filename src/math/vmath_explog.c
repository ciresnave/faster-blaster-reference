/**
 * vmath_explog.c — Vector exponential/logarithm functions (20 ops)
 */
#include "blas_c23.h"
#include "complex_math_builtins.h"
#include "fb_math.h"

/* exp */
FBR_EXPORT void fb_vsexp(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = expf(x[i]);
}
FBR_EXPORT void fb_vdexp(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = exp(x[i]);
}
FBR_EXPORT void fb_vcexp(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cexpf(x[i]);
}
FBR_EXPORT void fb_vzexp(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = cexp(x[i]);
}

/* log (natural) */
FBR_EXPORT void fb_vslog(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = logf(x[i]);
}
FBR_EXPORT void fb_vdlog(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = log(x[i]);
}
FBR_EXPORT void fb_vclog(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = clogf(x[i]);
}
FBR_EXPORT void fb_vzlog(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = clog(x[i]);
}

/* log10 */
FBR_EXPORT void fb_vslog10(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = log10f(x[i]);
}
FBR_EXPORT void fb_vdlog10(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = log10(x[i]);
}
/* complex log10 = clog(x) / log(10) */
FBR_EXPORT void fb_vclog10(int n, const float _Complex *x, float _Complex *y) {
    const float ln10f = 2.302585092994046f;
    for (int i = 0; i < n; i++)
        y[i] = clogf(x[i]) / ln10f;
}
FBR_EXPORT void fb_vzlog10(int n, const double _Complex *x, double _Complex *y) {
    const double ln10 = 2.302585092994046;
    for (int i = 0; i < n; i++)
        y[i] = clog(x[i]) / ln10;
}

/* exp2 */
FBR_EXPORT void fb_vsexp2(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = exp2f(x[i]);
}
FBR_EXPORT void fb_vdexp2(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = exp2(x[i]);
}
/* complex exp2(z) = exp(z * ln2) */
FBR_EXPORT void fb_vcexp2(int n, const float _Complex *x, float _Complex *y) {
    const float ln2f = 0.6931471805599453f;
    for (int i = 0; i < n; i++)
        y[i] = cexpf(x[i] * ln2f);
}
FBR_EXPORT void fb_vzexp2(int n, const double _Complex *x, double _Complex *y) {
    const double ln2 = 0.6931471805599453;
    for (int i = 0; i < n; i++)
        y[i] = cexp(x[i] * ln2);
}

/* log2 */
FBR_EXPORT void fb_vslog2(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = log2f(x[i]);
}
FBR_EXPORT void fb_vdlog2(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = log2(x[i]);
}
/* complex log2(z) = clog(z) / ln2 */
FBR_EXPORT void fb_vclog2(int n, const float _Complex *x, float _Complex *y) {
    const float ln2f = 0.6931471805599453f;
    for (int i = 0; i < n; i++)
        y[i] = clogf(x[i]) / ln2f;
}
FBR_EXPORT void fb_vzlog2(int n, const double _Complex *x, double _Complex *y) {
    const double ln2 = 0.6931471805599453;
    for (int i = 0; i < n; i++)
        y[i] = clog(x[i]) / ln2;
}
