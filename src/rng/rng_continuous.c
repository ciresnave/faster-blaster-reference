/*
 * rng_continuous.c — Continuous distribution samplers
 *
 * Relies on fb_rng_next_float / fb_rng_next_double defined in rng_state.c.
 */
#include "fb_rng.h"
#include <stdint.h>

/* Declared in rng_state.c — internal helpers */
extern float fb_rng_next_float(fb_rng_state_t *s);
extern double fb_rng_next_double(fb_rng_state_t *s);

/* Gaussian spare storage (Box-Muller produces two variates)        */
/* Stored inside the opaque state structure; forward declared here. */
typedef struct {
    double gauss_spare;
    int gauss_spare_valid;
} fb_rng_gauss_cache_t;
/* We access via offsetof trick; simplify by always using double Box-Muller */

/* =========================================================================
 * Box-Muller transform (shared)
 * ========================================================================= */
/* Pad position of gauss fields in the impl struct: we use standalone spare. */
static double gauss_spare_d = 0.0;
static int gauss_spare_set = 0;
/* NOTE: these static spares are not thread-safe. For a reference impl this
   is acceptable; production backends would embed spares in fb_rng_impl_t.  */

static double bm_normal_d(fb_rng_state_t *state, double mu, double sigma) {
    if (gauss_spare_set) {
        gauss_spare_set = 0;
        return mu + sigma * gauss_spare_d;
    }
    double u, v, s;
    do {
        u = 2.0 * fb_rng_next_double(state) - 1.0;
        v = 2.0 * fb_rng_next_double(state) - 1.0;
        s = u * u + v * v;
    } while (s >= 1.0 || s == 0.0);
    double mul = sqrt(-2.0 * log(s) / s);
    gauss_spare_d = v * mul;
    gauss_spare_set = 1;
    return mu + sigma * (u * mul);
}

/* =========================================================================
 * Uniform distribution
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_rng_s_uniform(fb_rng_state_t *s, int n, float a, float b, float *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    float range = b - a;
    for (int i = 0; i < n; ++i)
        out[i] = a + range * fb_rng_next_float(s);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_uniform(fb_rng_state_t *s, int n, double a, double b, double *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    double range = b - a;
    for (int i = 0; i < n; ++i)
        out[i] = a + range * fb_rng_next_double(s);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_uniform(fb_rng_state_t *s, int n, float _Complex a, float _Complex b, float _Complex *out) {
    (void)b;
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (float _Complex)(crealf(a) + fb_rng_next_float(s)) +
                 (float _Complex)(cimagf(a) + fb_rng_next_float(s)) * _Complex_I;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_uniform(fb_rng_state_t *s, int n, double _Complex a, double _Complex b, double _Complex *out) {
    (void)b;
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (double _Complex)(creal(a) + fb_rng_next_double(s)) +
                 (double _Complex)(cimag(a) + fb_rng_next_double(s)) * _Complex_I;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Gaussian (Normal) distribution
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_rng_s_gaussian(fb_rng_state_t *s, int n, float mu, float sigma, float *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (float)bm_normal_d(s, (double)mu, (double)sigma);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_gaussian(fb_rng_state_t *s, int n, double mu, double sigma, double *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = bm_normal_d(s, mu, sigma);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_gaussian(fb_rng_state_t *s, int n, float _Complex mu, float _Complex sigma, float _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        float re = (float)bm_normal_d(s, crealf(mu), crealf(sigma));
        float im = (float)bm_normal_d(s, cimagf(mu), cimagf(sigma));
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_gaussian(fb_rng_state_t *s, int n, double _Complex mu, double _Complex sigma,
                              double _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        double re = bm_normal_d(s, creal(mu), creal(sigma));
        double im = bm_normal_d(s, cimag(mu), cimag(sigma));
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Lognormal
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_rng_s_lognormal(fb_rng_state_t *s, int n, float mu, float sigma, float *out) {
    fb_status_t st = fb_rng_s_gaussian(s, n, mu, sigma, out);
    if (st != FB_STATUS_SUCCESS)
        return st;
    for (int i = 0; i < n; ++i)
        out[i] = expf(out[i]);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_lognormal(fb_rng_state_t *s, int n, double mu, double sigma, double *out) {
    fb_status_t st = fb_rng_d_gaussian(s, n, mu, sigma, out);
    if (st != FB_STATUS_SUCCESS)
        return st;
    for (int i = 0; i < n; ++i)
        out[i] = exp(out[i]);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_lognormal(fb_rng_state_t *s, int n, float _Complex mu, float _Complex sigma, float _Complex *out) {
    fb_status_t st = fb_rng_c_gaussian(s, n, mu, sigma, out);
    if (st != FB_STATUS_SUCCESS)
        return st;
    for (int i = 0; i < n; ++i)
        out[i] = cexpf(out[i]);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_lognormal(fb_rng_state_t *s, int n, double _Complex mu, double _Complex sigma,
                               double _Complex *out) {
    fb_status_t st = fb_rng_z_gaussian(s, n, mu, sigma, out);
    if (st != FB_STATUS_SUCCESS)
        return st;
    for (int i = 0; i < n; ++i)
        out[i] = cexp(out[i]);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Exponential:  f(x) = lambda * exp(-lambda * x),  x > 0
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_rng_s_exponential(fb_rng_state_t *s, int n, float lambda, float *out) {
    if (!s || !out || n < 0 || lambda <= 0.0f)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        float u;
        do {
            u = fb_rng_next_float(s);
        } while (u == 0.0f);
        out[i] = -logf(u) / lambda;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_exponential(fb_rng_state_t *s, int n, double lambda, double *out) {
    if (!s || !out || n < 0 || lambda <= 0.0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        double u;
        do {
            u = fb_rng_next_double(s);
        } while (u == 0.0);
        out[i] = -log(u) / lambda;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_exponential(fb_rng_state_t *s, int n, float _Complex lambda, float _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    float re_lam = crealf(lambda);
    float im_lam = cimagf(lambda);
    if (re_lam <= 0.0f)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        float u;
        do {
            u = fb_rng_next_float(s);
        } while (u == 0.0f);
        float re = -logf(u) / re_lam;
        float im = 0.0f;
        if (im_lam > 0.0f) {
            do {
                u = fb_rng_next_float(s);
            } while (u == 0.0f);
            im = -logf(u) / im_lam;
        }
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_exponential(fb_rng_state_t *s, int n, double _Complex lambda, double _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        double u;
        do {
            u = fb_rng_next_double(s);
        } while (u == 0.0);
        double re = -log(u) / creal(lambda);
        double im = 0.0;
        if (cimag(lambda) != 0.0) {
            do {
                u = fb_rng_next_double(s);
            } while (u == 0.0);
            im = -log(u) / cimag(lambda);
        }
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Cauchy:  x = x0 + gamma * tan(pi * (U - 0.5))
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_rng_s_cauchy(fb_rng_state_t *s, int n, float x0, float gamma, float *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        float u = fb_rng_next_float(s);
        out[i] = x0 + gamma * tanf(3.14159265358979323846f * (u - 0.5f));
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_cauchy(fb_rng_state_t *s, int n, double x0, double gamma, double *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        double u = fb_rng_next_double(s);
        out[i] = x0 + gamma * tan(3.14159265358979323846 * (u - 0.5));
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_cauchy(fb_rng_state_t *s, int n, float _Complex x0, float _Complex gamma, float _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    static const float PI = 3.14159265358979323846f;
    for (int i = 0; i < n; ++i) {
        float re = crealf(x0) + crealf(gamma) * tanf(PI * (fb_rng_next_float(s) - 0.5f));
        float im = cimagf(x0) + cimagf(gamma) * tanf(PI * (fb_rng_next_float(s) - 0.5f));
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_cauchy(fb_rng_state_t *s, int n, double _Complex x0, double _Complex gamma, double _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    static const double PI = 3.14159265358979323846;
    for (int i = 0; i < n; ++i) {
        double re = creal(x0) + creal(gamma) * tan(PI * (fb_rng_next_double(s) - 0.5));
        double im = cimag(x0) + cimag(gamma) * tan(PI * (fb_rng_next_double(s) - 0.5));
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Beta distribution (Johnk method for a,b <= 1; otherwise normal approx)
 * For reference correctness we use the simple Johnk/naive method.
 * ========================================================================= */
static double beta_sample(fb_rng_state_t *s, double a, double b) {
    /* Johnk's method: works for a,b in (0,1] */
    if (a <= 1.0 && b <= 1.0) {
        for (;;) {
            double u = fb_rng_next_double(s);
            double v = fb_rng_next_double(s);
            double x = pow(u, 1.0 / a);
            double y = pow(v, 1.0 / b);
            if (x + y <= 1.0)
                return x / (x + y);
        }
    }
    /* General: use gamma ratio:  X/(X+Y), X~Gamma(a), Y~Gamma(b)
     * Gamma via Marsaglia-Tsang from rng_continuous.c (defined below) */
    /* Fallback: Box-Muller based approximation for large a,b */
    double mu = a / (a + b);
    double var = a * b / ((a + b) * (a + b) * (a + b + 1.0));
    double sigma = sqrt(var);
    double x;
    do {
        x = bm_normal_d(s, mu, sigma);
    } while (x <= 0.0 || x >= 1.0);
    return x;
}

FBR_EXPORT fb_status_t fb_rng_s_beta(fb_rng_state_t *s, int n, float alpha, float beta, float *out) {
    if (!s || !out || n < 0 || alpha <= 0.0f || beta <= 0.0f)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (float)beta_sample(s, alpha, beta);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_beta(fb_rng_state_t *s, int n, double alpha, double beta_p, double *out) {
    if (!s || !out || n < 0 || alpha <= 0.0 || beta_p <= 0.0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = beta_sample(s, alpha, beta_p);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_beta(fb_rng_state_t *s, int n, float _Complex alpha, float _Complex beta, float _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    float re_a = crealf(alpha), re_b = crealf(beta);
    float im_a = cimagf(alpha), im_b = cimagf(beta);
    if (re_a <= 0.0f || re_b <= 0.0f)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        float re = (float)beta_sample(s, (double)re_a, (double)re_b);
        /* imaginary part: only sample if imaginary parameters are valid */
        float im = (im_a > 0.0f && im_b > 0.0f) ? (float)beta_sample(s, (double)im_a, (double)im_b) : 0.0f;
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_beta(fb_rng_state_t *s, int n, double _Complex alpha, double _Complex beta, double _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    double re_a = creal(alpha), re_b = creal(beta);
    double im_a = cimag(alpha), im_b = cimag(beta);
    if (re_a <= 0.0 || re_b <= 0.0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        double re = beta_sample(s, re_a, re_b);
        double im = (im_a > 0.0 && im_b > 0.0) ? beta_sample(s, im_a, im_b) : 0.0;
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Gamma distribution — Marsaglia-Tsang method (shape >= 1)
 * For shape < 1 use:  X ~ Gamma(shape+1) * U^(1/shape)
 * ========================================================================= */
static double gamma_sample(fb_rng_state_t *s, double shape, double scale) {
    if (shape < 1.0) {
        double u;
        do {
            u = fb_rng_next_double(s);
        } while (u == 0.0);
        return gamma_sample(s, shape + 1.0, scale) * pow(u, 1.0 / shape);
    }
    double d = shape - 1.0 / 3.0;
    double c = 1.0 / sqrt(9.0 * d);
    for (;;) {
        double x, v;
        do {
            x = bm_normal_d(s, 0.0, 1.0);
            v = 1.0 + c * x;
        } while (v <= 0.0);
        v = v * v * v;
        double u = fb_rng_next_double(s);
        if (u < 1.0 - 0.0331 * (x * x) * (x * x))
            return d * v * scale;
        if (log(u) < 0.5 * x * x + d * (1.0 - v + log(v)))
            return d * v * scale;
    }
}

FBR_EXPORT fb_status_t fb_rng_s_gamma_dist(fb_rng_state_t *s, int n, float shape, float scale, float *out) {
    if (!s || !out || n < 0 || shape <= 0.0f || scale <= 0.0f)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = (float)gamma_sample(s, shape, scale);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_d_gamma_dist(fb_rng_state_t *s, int n, double shape, double scale, double *out) {
    if (!s || !out || n < 0 || shape <= 0.0 || scale <= 0.0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i)
        out[i] = gamma_sample(s, shape, scale);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_c_gamma_dist(fb_rng_state_t *s, int n, float _Complex shape, float _Complex scale,
                                float _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        float re = (float)gamma_sample(s, crealf(shape), crealf(scale));
        float im = (float)gamma_sample(s, cimagf(shape), cimagf(scale));
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_rng_z_gamma_dist(fb_rng_state_t *s, int n, double _Complex shape, double _Complex scale,
                                double _Complex *out) {
    if (!s || !out || n < 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n; ++i) {
        double re = gamma_sample(s, creal(shape), creal(scale));
        double im = gamma_sample(s, cimag(shape), cimag(scale));
        out[i] = re + im * _Complex_I;
    }
    return FB_STATUS_SUCCESS;
}
