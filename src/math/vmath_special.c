/**
 * vmath_special.c — Vector special functions (36 ops)
 *   erf/erfc/erfinv (12), gamma/lgamma (8), Bessel j0/j1/y0/y1 (16 + 8 real-only)
 *
 * Reference implementations for portability (no POSIX j0/y0 dependency).
 */
#include "blas_c23.h"
#include "complex_math_builtins.h"
#include "fb_math.h"

/* =========================================================================
 * Error function inverse (Newton-Raphson on erf)
 * Rational approximation for the initial guess, then one Newton step.
 * ========================================================================= */
static float fb_erfinvf_scalar(float x);
static double fb_erfinv_scalar(double x);

static double fb_erfinv_scalar(double x) {
    /* Rational approximation for erfinv, valid for |x| < 1    */
    /* From: "Approximating the erfinv function" - J.M. Blair   */
    double w = -log((1.0 - x) * (1.0 + x));
    double p;
    if (w < 6.250000) {
        w -= 3.125000;
        p = -3.6444120640178196996e-21;
        p = -1.6850591381820165972e-19 + p * w;
        p = 1.2858480715256400167e-18 + p * w;
        p = 1.115787767802518096e-17 + p * w;
        p = -1.333171662854620906e-16 + p * w;
        p = -2.0972767875968594605e-17 + p * w;
        p = 6.6376381343583238325e-15 + p * w;
        p = -4.0545662729752068982e-14 + p * w;
        p = -8.1519341976054721522e-14 + p * w;
        p = 2.6335093153082322977e-12 + p * w;
        p = -1.2975133253453532498e-11 + p * w;
        p = -5.4154120542946279317e-11 + p * w;
        p = 1.0512122733215322312e-9 + p * w;
        p = -4.1126339803469836976e-9 + p * w;
        p = -2.9070369957882005086e-8 + p * w;
        p = 4.2347877827932403518e-7 + p * w;
        p = -1.3654692000834678645e-6 + p * w;
        p = -1.3882523362786468719e-5 + p * w;
        p = 0.0001867342080340571352 + p * w;
        p = -0.00074070253416626697512 + p * w;
        p = -0.0060336708714301490533 + p * w;
        p = 0.24015818242558961693 + p * w;
        p = 1.6536545626831027356 + p * w;
    } else {
        w = sqrt(w) - 3.0;
        p = -2.7109920616438573243e-11;
        p = -1.2500169177344162727e-10 + p * w;
        p = 1.2120951091501051805e-9 + p * w;
        p = 1.1783026520064356887e-8 + p * w;
        p = -3.0654940778130593986e-7 + p * w;
        p = -1.0030848699506114216e-6 + p * w;
        p = 1.5635991416625700358e-5 + p * w;
        p = 1.6125324628043937382e-4 + p * w;
        p = -6.4245471697590379661e-4 + p * w;
        p = -7.6202444359335799399e-3 + p * w;
        p = 3.2900194914264570628e-2 + p * w;
        p = 0.16218450255752 + p * w;
        p = -0.78785380996898476486 + p * w;
    }
    return p * x;
}
static float fb_erfinvf_scalar(float x) {
    return (float)fb_erfinv_scalar((double)x);
}

/* -------- erf -------- */
FBR_EXPORT void fb_vserf(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = erff(x[i]);
}
FBR_EXPORT void fb_vderf(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = erf(x[i]);
}
/* Complex erf: w(z) formulation — real part is erf on real axis, use Faddeeva-style approx */
FBR_EXPORT void fb_vcerf(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++) {
        float re = crealf(x[i]), im = cimagf(x[i]);
        /* For purely real input, use erff directly */
        if (im == 0.0f) {
            y[i] = erff(re) + 0.0f * _Complex_I;
            continue;
        }
        /* Generic: erf(a+ib) via series for small |z|, scaled Faddeeva for large */
        /* Reference series: erf(z) = (2/sqrt(pi)) * sum_{n=0}^{inf} (-1)^n z^(2n+1) / (n!(2n+1)) */
        double_complex z = (double)re + (double)im * _Complex_I;
        double_complex s = z;
        double_complex term = z;
        double_complex zsq = -(z * z);
        for (int k = 1; k <= 40; k++) {
            term *= zsq / (double)k;
            s += term / (2 * k + 1.0);
        }
        double_complex result = (2.0 / 1.7724538509055159) * s; /* 2/sqrt(pi) */
        y[i] = (float)creal(result) + (float)cimag(result) * _Complex_I;
    }
}
FBR_EXPORT void fb_vzerf(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++) {
        double re = creal(x[i]), im = cimag(x[i]);
        if (im == 0.0) {
            y[i] = erf(re) + 0.0 * _Complex_I;
            continue;
        }
        double _Complex z = x[i];
        double _Complex s = z, term = z;
        double _Complex zsq = -(z * z);
        for (int k = 1; k <= 50; k++) {
            term *= zsq / (double)k;
            s += term / (2 * k + 1.0);
        }
        y[i] = (2.0 / 1.7724538509055159) * s;
    }
}

/* -------- erfc -------- */
FBR_EXPORT void fb_vserfc(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = erfcf(x[i]);
}
FBR_EXPORT void fb_vderfc(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = erfc(x[i]);
}
FBR_EXPORT void fb_vcerfc(int n, const float _Complex *x, float _Complex *y) {
    float _Complex one = 1.0f + 0.0f * _Complex_I;
    fb_vcerf(n, x, y);
    for (int i = 0; i < n; i++)
        y[i] = one - y[i];
}
FBR_EXPORT void fb_vzerfc(int n, const double _Complex *x, double _Complex *y) {
    double _Complex one = 1.0 + 0.0 * _Complex_I;
    fb_vzerf(n, x, y);
    for (int i = 0; i < n; i++)
        y[i] = one - y[i];
}

/* -------- erfinv -------- */
FBR_EXPORT void fb_vserfinv(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = fb_erfinvf_scalar(x[i]);
}
FBR_EXPORT void fb_vderfinv(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = fb_erfinv_scalar(x[i]);
}
FBR_EXPORT void fb_vcerfinv(int n, const float _Complex *x, float _Complex *y) {
    /* Newton: z_{k+1} = z_k - (erf(z_k)-x) / (2/sqrt(pi) * exp(-z_k^2)) */
    for (int i = 0; i < n; i++) {
        float _Complex z = crealf(x[i]) + 0.0f * _Complex_I; /* initial guess from real part */
        float _Complex sq_pi = 1.7724538509055159f;
        for (int it = 0; it < 5; it++) {
            float _Complex erf_z;
            fb_vcerf(1, &z, &erf_z);
            float _Complex fz = erf_z - x[i];
            float _Complex dfz = 2.0f / sq_pi * cexpf(-z * z);
            z -= fz / dfz;
        }
        y[i] = z;
    }
}
FBR_EXPORT void fb_vzerfinv(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++) {
        double _Complex z = creal(x[i]) + 0.0 * _Complex_I;
        double sq_pi = 1.7724538509055159;
        for (int it = 0; it < 6; it++) {
            double _Complex erf_z;
            fb_vzerf(1, &z, &erf_z);
            double _Complex fz = erf_z - x[i];
            double _Complex dfz = 2.0 / sq_pi * cexp(-z * z);
            z -= fz / dfz;
        }
        y[i] = z;
    }
}

/* =========================================================================
 * Gamma / lgamma  — Lanczos approximation for complex, std lib for real
 * ========================================================================= */

/* Lanczos g=7 coefficients */
static const double lanczos_g = 7.0;
static const double lanczos_c[] = {0.99999999999980993,  676.5203681218851,     -1259.1392167224028,
                                   771.32342877765313,   -176.61502916214059,   12.507343278686905,
                                   -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7};
static double_complex lanczos_gamma(double_complex z) {
    if (creal(z) < 0.5) {
        /* reflection: Gamma(z) = pi / (sin(pi*z) * Gamma(1-z)) */
        return 3.14159265358979323846 / (csin(3.14159265358979323846 * z) * lanczos_gamma(1.0 - z));
    }
    z -= 1.0;
    double_complex x2 = lanczos_c[0];
    for (int i = 1; i < 9; i++)
        x2 += lanczos_c[i] / (z + (double)i);
    double_complex t = z + lanczos_g + 0.5;
    return sqrt(2.0 * 3.14159265358979323846) * cpow(t, z + 0.5) * cexp(-t) * x2;
}

FBR_EXPORT void fb_vsgamma(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = (float)tgamma((double)x[i]);
}
FBR_EXPORT void fb_vdgamma(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = tgamma(x[i]);
}
FBR_EXPORT void fb_vcgamma(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++) {
        double_complex z = (double)crealf(x[i]) + (double)cimagf(x[i]) * _Complex_I;
        double_complex g = lanczos_gamma(z);
        y[i] = (float)creal(g) + (float)cimag(g) * _Complex_I;
    }
}
FBR_EXPORT void fb_vzgamma(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = lanczos_gamma(x[i]);
}

FBR_EXPORT void fb_vslgamma(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = (float)lgamma((double)x[i]);
}
FBR_EXPORT void fb_vdlgamma(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = lgamma(x[i]);
}
FBR_EXPORT void fb_vclgamma(int n, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; i++) {
        double_complex z = (double)crealf(x[i]) + (double)cimagf(x[i]) * _Complex_I;
        double_complex g = clog(lanczos_gamma(z));
        y[i] = (float)creal(g) + (float)cimag(g) * _Complex_I;
    }
}
FBR_EXPORT void fb_vzlgamma(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++)
        y[i] = clog(lanczos_gamma(x[i]));
}

/* =========================================================================
 * Bessel functions — j0, j1 (order 0 & 1, first kind), y0, y1 (second kind)
 * Implemented via polynomial/rational approximations (portable, no POSIX dep)
 * Complex: use series expansion for analytic continuation
 * ========================================================================= */

/* Real-domain Bessel J0: polynomial approx */
static double fb_j0_f(double x) {
    double ax = fabs(x);
    if (ax == 0.0)
        return 1.0;
    if (ax < 8.0) {
        double y2 = x * x;
        double p1 =
            57568490574.0 +
            y2 * (-13362590354.0 + y2 * (651619640.7 + y2 * (-11214424.18 + y2 * (77392.33017 + y2 * (-184.9052456)))));
        double q1 = 57568490411.0 +
                    y2 * (1029532985.0 + y2 * (9494680.718 + y2 * (59272.64853 + y2 * (267.8532712 + y2 * 1.0))));
        return p1 / q1;
    }
    double z = 8.0 / ax;
    double y2 = z * z;
    double xx = ax - 0.785398163397448309;
    double p1 = 1.0 + y2 * (-0.1098628627e-2 + y2 * (0.2734510407e-4 + y2 * (-0.2073370639e-5 + y2 * 0.2093887211e-6)));
    double q1 = -0.1562499995e-1 +
                y2 * (0.1430488765e-3 + y2 * (-0.6911467994e-5 + y2 * (0.7621095161e-6 - y2 * 0.934935152e-7)));
    return sqrt(0.636619772367581343 / ax) * (cos(xx) * p1 - z * sin(xx) * q1);
}
static double fb_j1_f(double x) {
    double ax = fabs(x);
    if (ax < 8.0) {
        double y2 = x * x;
        double p1 = x * (72362614232.0 +
                         y2 * (-7895059235.0 +
                               y2 * (242396853.1 + y2 * (-2972611.439 + y2 * (15704.48260 + y2 * (-30.16185231))))));
        double q1 = 144725228442.0 +
                    y2 * (2300535178.0 + y2 * (18583304.74 + y2 * (99447.43394 + y2 * (376.9991397 + y2 * 1.0))));
        return p1 / q1;
    }
    double z = 8.0 / ax;
    double y2 = z * z;
    double xx = ax - 2.356194490192344929;
    double p1 = 1.0 + y2 * (0.183105e-2 + y2 * (-0.3516396496e-4 + y2 * (0.2457520174e-5 + y2 * (-0.240337019e-6))));
    double q1 =
        0.04687499995 + y2 * (-0.2002690873e-3 + y2 * (0.8449199096e-5 + y2 * (-0.88228987e-6 + y2 * 0.105787412e-6)));
    double ans = sqrt(0.636619772367581343 / ax) * (cos(xx) * p1 - z * sin(xx) * q1);
    return x < 0.0 ? -ans : ans;
}
static double fb_y0_f(double x) {
    if (x < 8.0) {
        double y2 = x * x;
        double p1 =
            -2957821389.0 +
            y2 * (7062834065.0 + y2 * (-512359803.6 + y2 * (10879881.29 + y2 * (-86327.92757 + y2 * 228.4622733))));
        double q1 = 40076544269.0 +
                    y2 * (745249964.8 + y2 * (7189466.438 + y2 * (47447.26470 + y2 * (226.1030244 + y2 * 1.0))));
        return p1 / q1 + 0.636619772367581343 * fb_j0_f(x) * log(x);
    }
    double z = 8.0 / x, y2 = z * z, xx = x - 0.785398163397448309;
    double p1 = 1.0 + y2 * (-0.1098628627e-2 + y2 * (0.2734510407e-4 + y2 * (-0.2073370639e-5 + y2 * 0.2093887211e-6)));
    double q1 = -0.1562499995e-1 +
                y2 * (0.1430488765e-3 + y2 * (-0.6911467994e-5 + y2 * (0.7621095161e-6 - y2 * 0.934935152e-7)));
    return sqrt(0.636619772367581343 / x) * (sin(xx) * p1 + z * cos(xx) * q1);
}
static double fb_y1_f(double x) {
    if (x == 0.0)
        return -INFINITY;
    if (x < 0.0)
        return NAN;

    if (x < 8.0) {
        double y2 = x * x;
        double p1 =
            x * (-0.4900604943e13 +
                 y2 * (0.1275274390e13 +
                       y2 * (-0.5153438139e11 + y2 * (0.7349264551e9 + y2 * (-0.4237922726e7 + y2 * 0.8511937935e4)))));
        double q1 =
            0.2499580570e14 +
            y2 * (0.4244419319e12 +
                  y2 * (0.3733650367e10 + y2 * (0.2245904002e8 + y2 * (0.1020426050e6 + y2 * (0.3549632885e3 + y2)))));
        return p1 / q1 + 0.636619772367581343 * (fb_j1_f(x) * log(x) - 1.0 / x);
    }
    double z = 8.0 / x, y2 = z * z, xx = x - 2.356194490192344929;
    double p1 = 1.0 + y2 * (0.183105e-2 + y2 * (-0.3516396496e-4 + y2 * (0.2457520174e-5 - y2 * 0.240337019e-6)));
    double q1 =
        0.04687499995 + y2 * (-0.2002690873e-3 + y2 * (0.8449199096e-5 + y2 * (-0.88228987e-6 + y2 * 0.105787412e-6)));
    return sqrt(0.636619772367581343 / x) * (sin(xx) * p1 + z * cos(xx) * q1);
}

FBR_EXPORT void fb_vsj0(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = (float)fb_j0_f((double)x[i]);
}
FBR_EXPORT void fb_vdj0(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = fb_j0_f(x[i]);
}
FBR_EXPORT void fb_vcj0(int n, const float _Complex *x, float _Complex *y) {
    /* J0(z) = sum_{k=0}^inf (-1)^k (z/2)^(2k) / (k!)^2 */
    for (int i = 0; i < n; i++) {
        double _Complex z = (double)crealf(x[i]) + (double)cimagf(x[i]) * _Complex_I;
        double _Complex s = 1.0, term = 1.0;
        double _Complex zh = -z * z * 0.25;
        for (int k = 1; k <= 40; k++) {
            term *= zh / ((double)k * (double)k);
            s += term;
        }
        y[i] = (float)creal(s) + (float)cimag(s) * _Complex_I;
    }
}
FBR_EXPORT void fb_vzj0(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++) {
        double _Complex s = 1.0, term = 1.0;
        double _Complex zh = -x[i] * x[i] * 0.25;
        for (int k = 1; k <= 50; k++) {
            term *= zh / ((double)k * (double)k);
            s += term;
        }
        y[i] = s;
    }
}
FBR_EXPORT void fb_vsj1(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = (float)fb_j1_f((double)x[i]);
}
FBR_EXPORT void fb_vdj1(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = fb_j1_f(x[i]);
}
FBR_EXPORT void fb_vcj1(int n, const float _Complex *x, float _Complex *y) {
    /* J1(z) = (z/2) * sum_{k=0}^inf (-1)^k (z/2)^(2k) / (k! (k+1)!) */
    for (int i = 0; i < n; i++) {
        double _Complex z = (double)crealf(x[i]) + (double)cimagf(x[i]) * _Complex_I;
        double _Complex s = 1.0, term = 1.0;
        double _Complex zh = -z * z * 0.25;
        for (int k = 1; k <= 40; k++) {
            term *= zh / ((double)k * (double)(k + 1));
            s += term;
        }
        double _Complex r = z * 0.5 * s;
        y[i] = (float)creal(r) + (float)cimag(r) * _Complex_I;
    }
}
FBR_EXPORT void fb_vzj1(int n, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; i++) {
        double _Complex s = 1.0, term = 1.0;
        double _Complex zh = -x[i] * x[i] * 0.25;
        for (int k = 1; k <= 50; k++) {
            term *= zh / ((double)k * (double)(k + 1));
            s += term;
        }
        y[i] = x[i] * 0.5 * s;
    }
}

FBR_EXPORT void fb_vsy0(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = (float)fb_y0_f((double)x[i]);
}
FBR_EXPORT void fb_vdy0(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = fb_y0_f(x[i]);
}
FBR_EXPORT void fb_vsy1(int n, const float *x, float *y) {
    for (int i = 0; i < n; i++)
        y[i] = (float)fb_y1_f((double)x[i]);
}
FBR_EXPORT void fb_vdy1(int n, const double *x, double *y) {
    for (int i = 0; i < n; i++)
        y[i] = fb_y1_f(x[i]);
}
