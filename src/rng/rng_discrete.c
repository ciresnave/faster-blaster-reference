/*
 * rng_discrete.c — Discrete distribution samplers (Poisson, Binomial, Bernoulli)
 */
#include "fb_rng.h"
#include <stdint.h>

extern float fb_rng_next_float(fb_rng_state_t *s);
extern double fb_rng_next_double(fb_rng_state_t *s);

/* =========================================================================
 * Poisson — Knuth method for lambda < 30; rejection for larger lambda
 * ========================================================================= */
static int poisson_sample(fb_rng_state_t *s, double lambda) {
    if (lambda < 30.0) {
        /* Knuth: count until product of uniforms < e^{-lambda} */
        double L = exp(-lambda);
        double p = 1.0;
        int k = -1;
        do {
            ++k;
            p *= fb_rng_next_double(s);
        } while (p > L);
        return k;
    }
    /* Rejection method (Atkinson 1979) for large lambda */
    double c = 0.767 - 3.36 / lambda;
    double beta = 3.14159265358979323846 / sqrt(3.0 * lambda);
    double alpha = beta * lambda;
    double k_ln = log(c) - lambda - log(beta);
    for (;;) {
        double u = fb_rng_next_double(s);
        double x = (alpha - log((1.0 - u) / u)) / beta;
        int k = (int)floor(x + 0.5);
        if (k < 0)
            continue;
        double v = fb_rng_next_double(s);
        double y = alpha - beta * x;
        double lhs = y + log(v / (1.0 + exp(y)) / (1.0 + exp(y)));
        double rhs = k_ln + k * log(lambda) - lgamma(k + 1);
        if (lhs <= rhs)
            return k;
    }
}

FBR_EXPORT fb_status_t fb_rng_s_poisson(fb_rng_state_t *s, int n, float lambda, float *out) {
    if (!s || !out || n < 0 || lambda < 0.0f)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (float)poisson_sample(s, (double)lambda);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_poisson(fb_rng_state_t *s, int n, double lambda, double *out) {
    if (!s || !out || n < 0 || lambda < 0.0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (double)poisson_sample(s, lambda);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_poisson(fb_rng_state_t *s, int n, float _Complex lambda, float _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        float re = (float)poisson_sample(s, (double)crealf(lambda));
        float im = 0.0f;
        if (cimagf(lambda) > 0.0f)
            im = (float)poisson_sample(s, (double)cimagf(lambda));
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_poisson(fb_rng_state_t *s, int n, double _Complex lambda, double _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        double re = (double)poisson_sample(s, creal(lambda));
        double im = 0.0;
        if (cimag(lambda) > 0.0)
            im = (double)poisson_sample(s, cimag(lambda));
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Binomial — Sequential Bernoulli for small n_trials; Normal approx for large
 * ========================================================================= */
static int binomial_sample(fb_rng_state_t *s, int n_trials, double p) {
    if (n_trials <= 0)
        return 0;
    if (n_trials < 50) {
        /* Direct: count successes */
        int k = 0;
        for (int i = 0; i < n_trials; ++i)
            if (fb_rng_next_double(s) < p)
                ++k;
        return k;
    }
    /* Normal approximation for large n */
    double mu = n_trials * p;
    double sigma = sqrt(mu * (1.0 - p));
    double z;
    /* Box-Muller inline */
    double u1, u2;
    do {
        u1 = fb_rng_next_double(s);
    } while (u1 == 0.0);
    u2 = fb_rng_next_double(s);
    z = sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * u2);
    int k = (int)(mu + sigma * z + 0.5);
    if (k < 0)
        k = 0;
    if (k > n_trials)
        k = n_trials;
    return k;
}

FBR_EXPORT fb_status_t fb_rng_s_binomial(fb_rng_state_t *s, int n, int n_trials, float p, float *out) {
    if (!s || !out || n < 0 || p < 0.0f || p > 1.0f)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (float)binomial_sample(s, n_trials, (double)p);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_binomial(fb_rng_state_t *s, int n, int n_trials, double p, double *out) {
    if (!s || !out || n < 0 || p < 0.0 || p > 1.0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (double)binomial_sample(s, n_trials, p);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_binomial(fb_rng_state_t *s, int n, int n_trials, float _Complex p, float _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        float re = (float)binomial_sample(s, n_trials, (double)crealf(p));
        float im = 0.0f;
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_binomial(fb_rng_state_t *s, int n, int n_trials, double _Complex p, double _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        double re = (double)binomial_sample(s, n_trials, creal(p));
        out[i] = re + 0.0 * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Bernoulli:  X = 1 if U < p, else 0
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_rng_s_bernoulli(fb_rng_state_t *s, int n, float p, float *out) {
    if (!s || !out || n < 0 || p < 0.0f || p > 1.0f)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (fb_rng_next_float(s) < p) ? 1.0f : 0.0f;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_bernoulli(fb_rng_state_t *s, int n, double p, double *out) {
    if (!s || !out || n < 0 || p < 0.0 || p > 1.0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (fb_rng_next_double(s) < p) ? 1.0 : 0.0;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_bernoulli(fb_rng_state_t *s, int n, float _Complex p, float _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (fb_rng_next_float(s) < crealf(p)) ? 1.0f : 0.0f;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_bernoulli(fb_rng_state_t *s, int n, double _Complex p, double _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (fb_rng_next_double(s) < creal(p)) ? 1.0 : 0.0;
    return FB_STATUS_SUCCESS;
}
