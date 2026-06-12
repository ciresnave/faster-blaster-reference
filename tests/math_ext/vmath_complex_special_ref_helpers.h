#ifndef VMATH_COMPLEX_SPECIAL_REF_HELPERS_H
#define VMATH_COMPLEX_SPECIAL_REF_HELPERS_H

#include "complex_math_builtins.h"

static inline float _Complex vmath_complex_ref_castf(double _Complex value) {
    return csetf((float)creal(value), (float)cimag(value));
}

static double _Complex vmath_complex_ref_erf(double _Complex value) {
    if (cimag(value) == 0.0) {
        return cset(erf(creal(value)), 0.0);
    }

    if (isnan(creal(value)) || isnan(cimag(value))) {
        return cset(NAN, NAN);
    }

    double _Complex sum = value;
    double _Complex term = value;
    double _Complex zsq = -(value * value);

    for (int index = 1; index <= 80; index++) {
        term *= zsq / (double)index;
        sum += term / ((2.0 * index) + 1.0);
    }

    return (2.0 / 1.7724538509055159) * sum;
}

static inline float _Complex vmath_complex_ref_erff(float _Complex value) {
    return vmath_complex_ref_castf(vmath_complex_ref_erf(cset(crealf(value), cimagf(value))));
}

static inline double _Complex vmath_complex_ref_erfc(double _Complex value) {
    if (cimag(value) == 0.0) {
        return cset(erfc(creal(value)), 0.0);
    }

    return 1.0 - vmath_complex_ref_erf(value);
}

static inline float _Complex vmath_complex_ref_erfcf(float _Complex value) {
    return vmath_complex_ref_castf(vmath_complex_ref_erfc(cset(crealf(value), cimagf(value))));
}

static double _Complex vmath_complex_ref_erfinv(double _Complex value) {
    if (cimag(value) == 0.0 && isnan(creal(value))) {
        return cset(NAN, 0.0);
    }

    if (isnan(creal(value)) || isnan(cimag(value))) {
        return cset(NAN, NAN);
    }

    double _Complex guess = cset(creal(value), 0.0);

    for (int iteration = 0; iteration < 10; iteration++) {
        double _Complex erf_guess = vmath_complex_ref_erf(guess);
        double _Complex derivative = (2.0 / 1.7724538509055159) * cexp(-(guess * guess));
        guess -= (erf_guess - value) / derivative;
    }

    return guess;
}

static inline float _Complex vmath_complex_ref_erfinvf(float _Complex value) {
    return vmath_complex_ref_castf(vmath_complex_ref_erfinv(cset(crealf(value), cimagf(value))));
}

static const double k_vmath_complex_ref_lanczos_g = 7.0;
static const double k_vmath_complex_ref_lanczos_c[] = {
    0.99999999999980993, 676.5203681218851,    -1259.1392167224028,   771.32342877765313,    -176.61502916214059,
    12.507343278686905,  -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
};

static double _Complex vmath_complex_ref_lanczos_gamma(double _Complex value) {
    if (isnan(creal(value)) || isnan(cimag(value))) {
        return cset(NAN, NAN);
    }

    if (creal(value) < 0.5) {
        return 3.14159265358979323846 /
               (csin(3.14159265358979323846 * value) * vmath_complex_ref_lanczos_gamma(1.0 - value));
    }

    value -= 1.0;

    double _Complex series = k_vmath_complex_ref_lanczos_c[0];
    for (int index = 1; index < 9; index++) {
        series += k_vmath_complex_ref_lanczos_c[index] / (value + (double)index);
    }

    double _Complex t = value + k_vmath_complex_ref_lanczos_g + 0.5;
    return sqrt(2.0 * 3.14159265358979323846) * cpow(t, value + 0.5) * cexp(-t) * series;
}

static inline double _Complex vmath_complex_ref_gamma(double _Complex value) {
    return vmath_complex_ref_lanczos_gamma(value);
}

static inline float _Complex vmath_complex_ref_gammaf(float _Complex value) {
    return vmath_complex_ref_castf(vmath_complex_ref_gamma(cset(crealf(value), cimagf(value))));
}

static inline double _Complex vmath_complex_ref_lgamma(double _Complex value) {
    return clog(vmath_complex_ref_lanczos_gamma(value));
}

static inline float _Complex vmath_complex_ref_lgammaf(float _Complex value) {
    return vmath_complex_ref_castf(vmath_complex_ref_lgamma(cset(crealf(value), cimagf(value))));
}

static double _Complex vmath_complex_ref_j0(double _Complex value) {
    if (isnan(creal(value)) || isnan(cimag(value))) {
        return cset(NAN, NAN);
    }

    double _Complex sum = cset(1.0, 0.0);
    double _Complex term = cset(1.0, 0.0);
    double _Complex zsq = -value * value * 0.25;

    for (int index = 1; index <= 80; index++) {
        term *= zsq / ((double)index * (double)index);
        sum += term;
    }

    return sum;
}

static inline float _Complex vmath_complex_ref_j0f(float _Complex value) {
    return vmath_complex_ref_castf(vmath_complex_ref_j0(cset(crealf(value), cimagf(value))));
}

static double _Complex vmath_complex_ref_j1(double _Complex value) {
    if (isnan(creal(value)) || isnan(cimag(value))) {
        return cset(NAN, NAN);
    }

    double _Complex sum = cset(1.0, 0.0);
    double _Complex term = cset(1.0, 0.0);
    double _Complex zsq = -value * value * 0.25;

    for (int index = 1; index <= 80; index++) {
        term *= zsq / ((double)index * (double)(index + 1));
        sum += term;
    }

    return value * 0.5 * sum;
}

static inline float _Complex vmath_complex_ref_j1f(float _Complex value) {
    return vmath_complex_ref_castf(vmath_complex_ref_j1(cset(crealf(value), cimagf(value))));
}

#endif
