/**
 * fb_rng.h — Random Number Generation
 *
 * Counter-based (Philox) and state-based (MT19937) generators.
 * Distributions: uniform, gaussian, lognormal, exponential,
 *                cauchy, beta, gamma, poisson, binomial, bernoulli.
 * Naming: fb_rng_{s|d|c|z}{distributionname}
 */
#ifndef FB_RNG_H
#define FB_RNG_H

#include "fbr_export.h"

#include "blas_c23.h"
#include "complex_math_builtins.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * Status code (shared across Phase 2 modules)
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_STATUS_SUCCESS = 0,
    FB_STATUS_NOT_SUPPORTED = 1,
    FB_STATUS_INVALID_ARG = 2,
    FB_STATUS_ALLOC_FAILED = 3,
    FB_STATUS_ERROR = 99
} fb_status_t;

/* -------------------------------------------------------------------------
 * Generator types
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_RNG_PHILOX4X32_10, /**< Philox 4×32×10 counter-based (default, GPU-friendly) */
    FB_RNG_MT19937,       /**< Mersenne Twister 19937 */
    FB_RNG_PCG64,         /**< Permuted Congruential Generator 64-bit */
} fb_rng_type_t;

/* Opaque generator state */
typedef struct fb_rng_state fb_rng_state_t;

/* -------------------------------------------------------------------------
 * State management (8 operations)
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_rng_create_philox(fb_rng_state_t **state, uint64_t seed);
FBR_EXPORT fb_status_t fb_rng_create_mt19937(fb_rng_state_t **state, uint64_t seed);
FBR_EXPORT fb_status_t fb_rng_create_pcg(fb_rng_state_t **state, uint64_t seed);
FBR_EXPORT fb_status_t fb_rng_create(fb_rng_state_t **state, fb_rng_type_t type, uint64_t seed);
FBR_EXPORT fb_status_t fb_rng_set_seed(fb_rng_state_t *state, uint64_t seed);
FBR_EXPORT fb_status_t fb_rng_skip_ahead(fb_rng_state_t *state, uint64_t n);
FBR_EXPORT void fb_rng_destroy(fb_rng_state_t *state);
FBR_EXPORT size_t fb_rng_get_state_size(fb_rng_type_t type);

/* -------------------------------------------------------------------------
 * Continuous distributions (28 ops: 7 distributions × s/d/c/z)
 * Complex variants generate independent Re/Im components.
 * ------------------------------------------------------------------------- */

/* Uniform: U[a, b] */
FBR_EXPORT fb_status_t fb_rng_suniform(fb_rng_state_t *s, int n, float *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_duniform(fb_rng_state_t *s, int n, double *x, double a, double b);
FBR_EXPORT fb_status_t fb_rng_cuniform(fb_rng_state_t *s, int n, float _Complex *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_zuniform(fb_rng_state_t *s, int n, double _Complex *x, double a, double b);

/* Gaussian N(mean, sigma) */
FBR_EXPORT fb_status_t fb_rng_sgaussian(fb_rng_state_t *s, int n, float *x, float mean, float sigma);
FBR_EXPORT fb_status_t fb_rng_dgaussian(fb_rng_state_t *s, int n, double *x, double mean, double sigma);
FBR_EXPORT fb_status_t fb_rng_cgaussian(fb_rng_state_t *s, int n, float _Complex *x, float mean, float sigma);
FBR_EXPORT fb_status_t fb_rng_zgaussian(fb_rng_state_t *s, int n, double _Complex *x, double mean, double sigma);

/* LogNormal: exp(N(mean, sigma)) */
FBR_EXPORT fb_status_t fb_rng_slognormal(fb_rng_state_t *s, int n, float *x, float mean, float sigma);
FBR_EXPORT fb_status_t fb_rng_dlognormal(fb_rng_state_t *s, int n, double *x, double mean, double sigma);
FBR_EXPORT fb_status_t fb_rng_clognormal(fb_rng_state_t *s, int n, float _Complex *x, float mean, float sigma);
FBR_EXPORT fb_status_t fb_rng_zlognormal(fb_rng_state_t *s, int n, double _Complex *x, double mean, double sigma);

/* Exponential: Exp(lambda) */
FBR_EXPORT fb_status_t fb_rng_sexponential(fb_rng_state_t *s, int n, float *x, float lambda);
FBR_EXPORT fb_status_t fb_rng_dexponential(fb_rng_state_t *s, int n, double *x, double lambda);
FBR_EXPORT fb_status_t fb_rng_cexponential(fb_rng_state_t *s, int n, float _Complex *x, float lambda);
FBR_EXPORT fb_status_t fb_rng_zexponential(fb_rng_state_t *s, int n, double _Complex *x, double lambda);

/* Cauchy: Cauchy(x0, gamma) */
FBR_EXPORT fb_status_t fb_rng_scauchy(fb_rng_state_t *s, int n, float *x, float x0, float gamma2);
FBR_EXPORT fb_status_t fb_rng_dcauchy(fb_rng_state_t *s, int n, double *x, double x0, double gamma2);
FBR_EXPORT fb_status_t fb_rng_ccauchy(fb_rng_state_t *s, int n, float _Complex *x, float x0, float gamma2);
FBR_EXPORT fb_status_t fb_rng_zcauchy(fb_rng_state_t *s, int n, double _Complex *x, double x0, double gamma2);

/* Beta(a, b) via Johnk / Cheng method */
FBR_EXPORT fb_status_t fb_rng_sbeta(fb_rng_state_t *s, int n, float *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_dbeta(fb_rng_state_t *s, int n, double *x, double a, double b);
FBR_EXPORT fb_status_t fb_rng_cbeta(fb_rng_state_t *s, int n, float _Complex *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_zbeta(fb_rng_state_t *s, int n, double _Complex *x, double a, double b);

/* Gamma(a, b) = shape a, rate b via Marsaglia-Tsang */
FBR_EXPORT fb_status_t fb_rng_sgamma_dist(fb_rng_state_t *s, int n, float *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_dgamma_dist(fb_rng_state_t *s, int n, double *x, double a, double b);
FBR_EXPORT fb_status_t fb_rng_cgamma_dist(fb_rng_state_t *s, int n, float _Complex *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_zgamma_dist(fb_rng_state_t *s, int n, double _Complex *x, double a, double b);

/* Aliases matching spec name fb_rng_gamma (== fb_rng_*gamma_dist) */
FBR_EXPORT fb_status_t fb_rng_sgamma(fb_rng_state_t *s, int n, float *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_dgamma(fb_rng_state_t *s, int n, double *x, double a, double b);
FBR_EXPORT fb_status_t fb_rng_cgamma(fb_rng_state_t *s, int n, float _Complex *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_zgamma(fb_rng_state_t *s, int n, double _Complex *x, double a, double b);

/* -------------------------------------------------------------------------
 * Discrete distributions (12 ops: 3 distributions × s/d/c/z)
 * s/d output is float/double (count values); c/z outputs complex counts.
 * ------------------------------------------------------------------------- */

/* Poisson(lambda) */
FBR_EXPORT fb_status_t fb_rng_spoisson(fb_rng_state_t *s, int n, float *x, double lambda);
FBR_EXPORT fb_status_t fb_rng_dpoisson(fb_rng_state_t *s, int n, double *x, double lambda);
FBR_EXPORT fb_status_t fb_rng_cpoisson(fb_rng_state_t *s, int n, float _Complex *x, double lambda);
FBR_EXPORT fb_status_t fb_rng_zpoisson(fb_rng_state_t *s, int n, double _Complex *x, double lambda);

/* Binomial(n_trials, p) */
FBR_EXPORT fb_status_t fb_rng_sbinomial(fb_rng_state_t *s, int n, float *x, int n_trials, double p);
FBR_EXPORT fb_status_t fb_rng_dbinomial(fb_rng_state_t *s, int n, double *x, int n_trials, double p);
FBR_EXPORT fb_status_t fb_rng_cbinomial(fb_rng_state_t *s, int n, float _Complex *x, int n_trials, double p);
FBR_EXPORT fb_status_t fb_rng_zbinomial(fb_rng_state_t *s, int n, double _Complex *x, int n_trials, double p);

/* Bernoulli(p): outputs 0 or 1 */
FBR_EXPORT fb_status_t fb_rng_sbernoulli(fb_rng_state_t *s, int n, float *x, double p);
FBR_EXPORT fb_status_t fb_rng_dbernoulli(fb_rng_state_t *s, int n, double *x, double p);
FBR_EXPORT fb_status_t fb_rng_cbernoulli(fb_rng_state_t *s, int n, float _Complex *x, double p);
FBR_EXPORT fb_status_t fb_rng_zbernoulli(fb_rng_state_t *s, int n, double _Complex *x, double p);

/* -------------------------------------------------------------------------
 * Low-level generator primitives
 * ------------------------------------------------------------------------- */
FBR_EXPORT double fb_rng_next_double(fb_rng_state_t *state);
FBR_EXPORT float fb_rng_next_float(fb_rng_state_t *state);

/** Generate 4 raw uint32 values from a Philox state (output-at-end convention). */
FBR_EXPORT void fb_rng_philox_next4(fb_rng_state_t *state, uint32_t out[4]);

/* -------------------------------------------------------------------------
 * Internal-convention distributions (output buffer at end, typed parameters)
 * These mirror the public fb_rng_{s|d|c|z}{name} API but use the reverse
 * parameter ordering and typed complex parameters.
 * ------------------------------------------------------------------------- */

/* Uniform: output-last */
FBR_EXPORT fb_status_t fb_rng_s_uniform(fb_rng_state_t *s, int n, float a, float b, float *out);
FBR_EXPORT fb_status_t fb_rng_d_uniform(fb_rng_state_t *s, int n, double a, double b, double *out);
FBR_EXPORT fb_status_t fb_rng_c_uniform(fb_rng_state_t *s, int n, float _Complex a, float _Complex b,
                                        float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_uniform(fb_rng_state_t *s, int n, double _Complex a, double _Complex b,
                                        double _Complex *out);

/* Gaussian: output-last */
FBR_EXPORT fb_status_t fb_rng_s_gaussian(fb_rng_state_t *s, int n, float mu, float sigma, float *out);
FBR_EXPORT fb_status_t fb_rng_d_gaussian(fb_rng_state_t *s, int n, double mu, double sigma, double *out);
FBR_EXPORT fb_status_t fb_rng_c_gaussian(fb_rng_state_t *s, int n, float _Complex mu, float _Complex sigma,
                                         float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_gaussian(fb_rng_state_t *s, int n, double _Complex mu, double _Complex sigma,
                                         double _Complex *out);

/* LogNormal: output-last */
FBR_EXPORT fb_status_t fb_rng_s_lognormal(fb_rng_state_t *s, int n, float mu, float sigma, float *out);
FBR_EXPORT fb_status_t fb_rng_d_lognormal(fb_rng_state_t *s, int n, double mu, double sigma, double *out);
FBR_EXPORT fb_status_t fb_rng_c_lognormal(fb_rng_state_t *s, int n, float _Complex mu, float _Complex sigma,
                                          float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_lognormal(fb_rng_state_t *s, int n, double _Complex mu, double _Complex sigma,
                                          double _Complex *out);

/* Exponential: output-last */
FBR_EXPORT fb_status_t fb_rng_s_exponential(fb_rng_state_t *s, int n, float lambda, float *out);
FBR_EXPORT fb_status_t fb_rng_d_exponential(fb_rng_state_t *s, int n, double lambda, double *out);
FBR_EXPORT fb_status_t fb_rng_c_exponential(fb_rng_state_t *s, int n, float _Complex lambda, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_exponential(fb_rng_state_t *s, int n, double _Complex lambda, double _Complex *out);

/* Cauchy: output-last */
FBR_EXPORT fb_status_t fb_rng_s_cauchy(fb_rng_state_t *s, int n, float x0, float gamma, float *out);
FBR_EXPORT fb_status_t fb_rng_d_cauchy(fb_rng_state_t *s, int n, double x0, double gamma, double *out);
FBR_EXPORT fb_status_t fb_rng_c_cauchy(fb_rng_state_t *s, int n, float _Complex x0, float _Complex gamma,
                                       float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_cauchy(fb_rng_state_t *s, int n, double _Complex x0, double _Complex gamma,
                                       double _Complex *out);

/* Beta: output-last */
FBR_EXPORT fb_status_t fb_rng_s_beta(fb_rng_state_t *s, int n, float alpha, float beta, float *out);
FBR_EXPORT fb_status_t fb_rng_d_beta(fb_rng_state_t *s, int n, double alpha, double beta_p, double *out);
FBR_EXPORT fb_status_t fb_rng_c_beta(fb_rng_state_t *s, int n, float _Complex alpha, float _Complex beta,
                                     float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_beta(fb_rng_state_t *s, int n, double _Complex alpha, double _Complex beta,
                                     double _Complex *out);

/* Gamma: output-last */
FBR_EXPORT fb_status_t fb_rng_s_gamma_dist(fb_rng_state_t *s, int n, float shape, float scale, float *out);
FBR_EXPORT fb_status_t fb_rng_d_gamma_dist(fb_rng_state_t *s, int n, double shape, double scale, double *out);
FBR_EXPORT fb_status_t fb_rng_c_gamma_dist(fb_rng_state_t *s, int n, float _Complex shape, float _Complex scale,
                                           float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_gamma_dist(fb_rng_state_t *s, int n, double _Complex shape, double _Complex scale,
                                           double _Complex *out);

/* Poisson: output-last */
FBR_EXPORT fb_status_t fb_rng_s_poisson(fb_rng_state_t *s, int n, float lambda, float *out);
FBR_EXPORT fb_status_t fb_rng_d_poisson(fb_rng_state_t *s, int n, double lambda, double *out);
FBR_EXPORT fb_status_t fb_rng_c_poisson(fb_rng_state_t *s, int n, float _Complex lambda, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_poisson(fb_rng_state_t *s, int n, double _Complex lambda, double _Complex *out);

/* Binomial: output-last */
FBR_EXPORT fb_status_t fb_rng_s_binomial(fb_rng_state_t *s, int n, int n_trials, float p, float *out);
FBR_EXPORT fb_status_t fb_rng_d_binomial(fb_rng_state_t *s, int n, int n_trials, double p, double *out);
FBR_EXPORT fb_status_t fb_rng_c_binomial(fb_rng_state_t *s, int n, int n_trials, float _Complex p, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_binomial(fb_rng_state_t *s, int n, int n_trials, double _Complex p,
                                         double _Complex *out);

/* Bernoulli: output-last */
FBR_EXPORT fb_status_t fb_rng_s_bernoulli(fb_rng_state_t *s, int n, float p, float *out);
FBR_EXPORT fb_status_t fb_rng_d_bernoulli(fb_rng_state_t *s, int n, double p, double *out);
FBR_EXPORT fb_status_t fb_rng_c_bernoulli(fb_rng_state_t *s, int n, float _Complex p, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_bernoulli(fb_rng_state_t *s, int n, double _Complex p, double _Complex *out);

/* -------------------------------------------------------------------------
 * Generic convenience aliases (appendix symbols)
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_rng_uniform(fb_rng_state_t *s, int n, float *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_gaussian(fb_rng_state_t *s, int n, float *x, float mean, float sigma);
FBR_EXPORT fb_status_t fb_rng_lognormal(fb_rng_state_t *s, int n, float *x, float mean, float sigma);
FBR_EXPORT fb_status_t fb_rng_exponential(fb_rng_state_t *s, int n, float *x, float lambda);
FBR_EXPORT fb_status_t fb_rng_cauchy(fb_rng_state_t *s, int n, float *x, float x0, float gamma2);
FBR_EXPORT fb_status_t fb_rng_beta(fb_rng_state_t *s, int n, float *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_gamma(fb_rng_state_t *s, int n, float *x, float a, float b);
FBR_EXPORT fb_status_t fb_rng_poisson(fb_rng_state_t *s, int n, float *x, double lambda);
FBR_EXPORT fb_status_t fb_rng_binomial(fb_rng_state_t *s, int n, float *x, int n_trials, double p);
FBR_EXPORT fb_status_t fb_rng_bernoulli(fb_rng_state_t *s, int n, float *x, double p);

#ifdef __cplusplus
}
#endif

#endif /* FB_RNG_H */
