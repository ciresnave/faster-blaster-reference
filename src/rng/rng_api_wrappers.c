/*
 * rng_api_wrappers.c — Adapts internal fb_rng_{s|d|c|z}_{distribution} names
 * and parameter order (output at end) to the public API declared in fb_rng.h:
 *   fb_rng_{s|d|c|z}{distribution}(state, n, *out, params...)
 */
#include "fb_rng.h"

/* =========================================================================
 * Forward declarations of the internal implementations
 * ========================================================================= */

/* --- continuous --- */
FBR_EXPORT fb_status_t fb_rng_s_uniform(fb_rng_state_t *s, int n, float a, float b, float *out);
FBR_EXPORT fb_status_t fb_rng_d_uniform(fb_rng_state_t *s, int n, double a, double b, double *out);
FBR_EXPORT fb_status_t fb_rng_c_uniform(fb_rng_state_t *s, int n, float _Complex a, float _Complex b, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_uniform(fb_rng_state_t *s, int n, double _Complex a, double _Complex b, double _Complex *out);

FBR_EXPORT fb_status_t fb_rng_s_gaussian(fb_rng_state_t *s, int n, float mu, float sigma, float *out);
FBR_EXPORT fb_status_t fb_rng_d_gaussian(fb_rng_state_t *s, int n, double mu, double sigma, double *out);
FBR_EXPORT fb_status_t fb_rng_c_gaussian(fb_rng_state_t *s, int n, float _Complex mu, float _Complex sigma, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_gaussian(fb_rng_state_t *s, int n, double _Complex mu, double _Complex sigma,
                              double _Complex *out);

FBR_EXPORT fb_status_t fb_rng_s_lognormal(fb_rng_state_t *s, int n, float mu, float sigma, float *out);
FBR_EXPORT fb_status_t fb_rng_d_lognormal(fb_rng_state_t *s, int n, double mu, double sigma, double *out);
FBR_EXPORT fb_status_t fb_rng_c_lognormal(fb_rng_state_t *s, int n, float _Complex mu, float _Complex sigma, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_lognormal(fb_rng_state_t *s, int n, double _Complex mu, double _Complex sigma,
                               double _Complex *out);

FBR_EXPORT fb_status_t fb_rng_s_exponential(fb_rng_state_t *s, int n, float lambda, float *out);
FBR_EXPORT fb_status_t fb_rng_d_exponential(fb_rng_state_t *s, int n, double lambda, double *out);
FBR_EXPORT fb_status_t fb_rng_c_exponential(fb_rng_state_t *s, int n, float _Complex lambda, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_exponential(fb_rng_state_t *s, int n, double _Complex lambda, double _Complex *out);

FBR_EXPORT fb_status_t fb_rng_s_cauchy(fb_rng_state_t *s, int n, float x0, float gamma, float *out);
FBR_EXPORT fb_status_t fb_rng_d_cauchy(fb_rng_state_t *s, int n, double x0, double gamma, double *out);
FBR_EXPORT fb_status_t fb_rng_c_cauchy(fb_rng_state_t *s, int n, float _Complex x0, float _Complex gamma, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_cauchy(fb_rng_state_t *s, int n, double _Complex x0, double _Complex gamma, double _Complex *out);

FBR_EXPORT fb_status_t fb_rng_s_beta(fb_rng_state_t *s, int n, float alpha, float beta, float *out);
FBR_EXPORT fb_status_t fb_rng_d_beta(fb_rng_state_t *s, int n, double alpha, double beta_p, double *out);
FBR_EXPORT fb_status_t fb_rng_c_beta(fb_rng_state_t *s, int n, float _Complex alpha, float _Complex beta, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_beta(fb_rng_state_t *s, int n, double _Complex alpha, double _Complex beta, double _Complex *out);

FBR_EXPORT fb_status_t fb_rng_s_gamma_dist(fb_rng_state_t *s, int n, float shape, float scale, float *out);
FBR_EXPORT fb_status_t fb_rng_d_gamma_dist(fb_rng_state_t *s, int n, double shape, double scale, double *out);
FBR_EXPORT fb_status_t fb_rng_c_gamma_dist(fb_rng_state_t *s, int n, float _Complex shape, float _Complex scale,
                                float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_gamma_dist(fb_rng_state_t *s, int n, double _Complex shape, double _Complex scale,
                                double _Complex *out);

/* --- discrete --- */
FBR_EXPORT fb_status_t fb_rng_s_poisson(fb_rng_state_t *s, int n, float lambda, float *out);
FBR_EXPORT fb_status_t fb_rng_d_poisson(fb_rng_state_t *s, int n, double lambda, double *out);
FBR_EXPORT fb_status_t fb_rng_c_poisson(fb_rng_state_t *s, int n, float _Complex lambda, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_poisson(fb_rng_state_t *s, int n, double _Complex lambda, double _Complex *out);

FBR_EXPORT fb_status_t fb_rng_s_binomial(fb_rng_state_t *s, int n, int n_trials, float p, float *out);
FBR_EXPORT fb_status_t fb_rng_d_binomial(fb_rng_state_t *s, int n, int n_trials, double p, double *out);
FBR_EXPORT fb_status_t fb_rng_c_binomial(fb_rng_state_t *s, int n, int n_trials, float _Complex p, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_binomial(fb_rng_state_t *s, int n, int n_trials, double _Complex p, double _Complex *out);

FBR_EXPORT fb_status_t fb_rng_s_bernoulli(fb_rng_state_t *s, int n, float p, float *out);
FBR_EXPORT fb_status_t fb_rng_d_bernoulli(fb_rng_state_t *s, int n, double p, double *out);
FBR_EXPORT fb_status_t fb_rng_c_bernoulli(fb_rng_state_t *s, int n, float _Complex p, float _Complex *out);
FBR_EXPORT fb_status_t fb_rng_z_bernoulli(fb_rng_state_t *s, int n, double _Complex p, double _Complex *out);

/* =========================================================================
 * Public API wrappers — continuous distributions
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_rng_suniform(fb_rng_state_t *s, int n, float *x, float a, float b) {
    return fb_rng_s_uniform(s, n, a, b, x);
}
FBR_EXPORT fb_status_t fb_rng_duniform(fb_rng_state_t *s, int n, double *x, double a, double b) {
    return fb_rng_d_uniform(s, n, a, b, x);
}
FBR_EXPORT fb_status_t fb_rng_cuniform(fb_rng_state_t *s, int n, float _Complex *x, float a, float b) {
    return fb_rng_c_uniform(s, n, (float _Complex)a, (float _Complex)b, x);
}
FBR_EXPORT fb_status_t fb_rng_zuniform(fb_rng_state_t *s, int n, double _Complex *x, double a, double b) {
    return fb_rng_z_uniform(s, n, (double _Complex)a, (double _Complex)b, x);
}

FBR_EXPORT fb_status_t fb_rng_sgaussian(fb_rng_state_t *s, int n, float *x, float mean, float sigma) {
    return fb_rng_s_gaussian(s, n, mean, sigma, x);
}
FBR_EXPORT fb_status_t fb_rng_dgaussian(fb_rng_state_t *s, int n, double *x, double mean, double sigma) {
    return fb_rng_d_gaussian(s, n, mean, sigma, x);
}
FBR_EXPORT fb_status_t fb_rng_cgaussian(fb_rng_state_t *s, int n, float _Complex *x, float mean, float sigma) {
    return fb_rng_c_gaussian(s, n, (float _Complex)mean, (float _Complex)sigma, x);
}
FBR_EXPORT fb_status_t fb_rng_zgaussian(fb_rng_state_t *s, int n, double _Complex *x, double mean, double sigma) {
    return fb_rng_z_gaussian(s, n, (double _Complex)mean, (double _Complex)sigma, x);
}

FBR_EXPORT fb_status_t fb_rng_slognormal(fb_rng_state_t *s, int n, float *x, float mean, float sigma) {
    return fb_rng_s_lognormal(s, n, mean, sigma, x);
}
FBR_EXPORT fb_status_t fb_rng_dlognormal(fb_rng_state_t *s, int n, double *x, double mean, double sigma) {
    return fb_rng_d_lognormal(s, n, mean, sigma, x);
}
FBR_EXPORT fb_status_t fb_rng_clognormal(fb_rng_state_t *s, int n, float _Complex *x, float mean, float sigma) {
    return fb_rng_c_lognormal(s, n, (float _Complex)mean, (float _Complex)sigma, x);
}
FBR_EXPORT fb_status_t fb_rng_zlognormal(fb_rng_state_t *s, int n, double _Complex *x, double mean, double sigma) {
    return fb_rng_z_lognormal(s, n, (double _Complex)mean, (double _Complex)sigma, x);
}

FBR_EXPORT fb_status_t fb_rng_sexponential(fb_rng_state_t *s, int n, float *x, float lambda) {
    return fb_rng_s_exponential(s, n, lambda, x);
}
FBR_EXPORT fb_status_t fb_rng_dexponential(fb_rng_state_t *s, int n, double *x, double lambda) {
    return fb_rng_d_exponential(s, n, lambda, x);
}
FBR_EXPORT fb_status_t fb_rng_cexponential(fb_rng_state_t *s, int n, float _Complex *x, float lambda) {
    return fb_rng_c_exponential(s, n, (float _Complex)lambda, x);
}
FBR_EXPORT fb_status_t fb_rng_zexponential(fb_rng_state_t *s, int n, double _Complex *x, double lambda) {
    return fb_rng_z_exponential(s, n, (double _Complex)lambda, x);
}

FBR_EXPORT fb_status_t fb_rng_scauchy(fb_rng_state_t *s, int n, float *x, float x0, float gamma2) {
    return fb_rng_s_cauchy(s, n, x0, gamma2, x);
}
FBR_EXPORT fb_status_t fb_rng_dcauchy(fb_rng_state_t *s, int n, double *x, double x0, double gamma2) {
    return fb_rng_d_cauchy(s, n, x0, gamma2, x);
}
FBR_EXPORT fb_status_t fb_rng_ccauchy(fb_rng_state_t *s, int n, float _Complex *x, float x0, float gamma2) {
    return fb_rng_c_cauchy(s, n, (float _Complex)x0, (float _Complex)gamma2, x);
}
FBR_EXPORT fb_status_t fb_rng_zcauchy(fb_rng_state_t *s, int n, double _Complex *x, double x0, double gamma2) {
    return fb_rng_z_cauchy(s, n, (double _Complex)x0, (double _Complex)gamma2, x);
}

FBR_EXPORT fb_status_t fb_rng_sbeta(fb_rng_state_t *s, int n, float *x, float a, float b) {
    return fb_rng_s_beta(s, n, a, b, x);
}
FBR_EXPORT fb_status_t fb_rng_dbeta(fb_rng_state_t *s, int n, double *x, double a, double b) {
    return fb_rng_d_beta(s, n, a, b, x);
}
FBR_EXPORT fb_status_t fb_rng_cbeta(fb_rng_state_t *s, int n, float _Complex *x, float a, float b) {
    return fb_rng_c_beta(s, n, (float _Complex)a, (float _Complex)b, x);
}
FBR_EXPORT fb_status_t fb_rng_zbeta(fb_rng_state_t *s, int n, double _Complex *x, double a, double b) {
    return fb_rng_z_beta(s, n, (double _Complex)a, (double _Complex)b, x);
}

FBR_EXPORT fb_status_t fb_rng_sgamma_dist(fb_rng_state_t *s, int n, float *x, float a, float b) {
    return fb_rng_s_gamma_dist(s, n, a, b, x);
}
FBR_EXPORT fb_status_t fb_rng_dgamma_dist(fb_rng_state_t *s, int n, double *x, double a, double b) {
    return fb_rng_d_gamma_dist(s, n, a, b, x);
}
FBR_EXPORT fb_status_t fb_rng_cgamma_dist(fb_rng_state_t *s, int n, float _Complex *x, float a, float b) {
    return fb_rng_c_gamma_dist(s, n, (float _Complex)a, (float _Complex)b, x);
}
FBR_EXPORT fb_status_t fb_rng_zgamma_dist(fb_rng_state_t *s, int n, double _Complex *x, double a, double b) {
    return fb_rng_z_gamma_dist(s, n, (double _Complex)a, (double _Complex)b, x);
}

/* Spec-name aliases: fb_rng_sgamma == fb_rng_sgamma_dist */
FBR_EXPORT fb_status_t fb_rng_sgamma(fb_rng_state_t *s, int n, float *x, float a, float b) {
    return fb_rng_sgamma_dist(s, n, x, a, b);
}
FBR_EXPORT fb_status_t fb_rng_dgamma(fb_rng_state_t *s, int n, double *x, double a, double b) {
    return fb_rng_dgamma_dist(s, n, x, a, b);
}
FBR_EXPORT fb_status_t fb_rng_cgamma(fb_rng_state_t *s, int n, float _Complex *x, float a, float b) {
    return fb_rng_cgamma_dist(s, n, x, a, b);
}
FBR_EXPORT fb_status_t fb_rng_zgamma(fb_rng_state_t *s, int n, double _Complex *x, double a, double b) {
    return fb_rng_zgamma_dist(s, n, x, a, b);
}

/* =========================================================================
 * Public API wrappers — discrete distributions
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_rng_spoisson(fb_rng_state_t *s, int n, float *x, double lambda) {
    return fb_rng_s_poisson(s, n, (float)lambda, x);
}
FBR_EXPORT fb_status_t fb_rng_dpoisson(fb_rng_state_t *s, int n, double *x, double lambda) {
    return fb_rng_d_poisson(s, n, lambda, x);
}
FBR_EXPORT fb_status_t fb_rng_cpoisson(fb_rng_state_t *s, int n, float _Complex *x, double lambda) {
    return fb_rng_c_poisson(s, n, (float _Complex)lambda, x);
}
FBR_EXPORT fb_status_t fb_rng_zpoisson(fb_rng_state_t *s, int n, double _Complex *x, double lambda) {
    return fb_rng_z_poisson(s, n, (double _Complex)lambda, x);
}

FBR_EXPORT fb_status_t fb_rng_sbinomial(fb_rng_state_t *s, int n, float *x, int n_trials, double p) {
    return fb_rng_s_binomial(s, n, n_trials, (float)p, x);
}
FBR_EXPORT fb_status_t fb_rng_dbinomial(fb_rng_state_t *s, int n, double *x, int n_trials, double p) {
    return fb_rng_d_binomial(s, n, n_trials, p, x);
}
FBR_EXPORT fb_status_t fb_rng_cbinomial(fb_rng_state_t *s, int n, float _Complex *x, int n_trials, double p) {
    return fb_rng_c_binomial(s, n, n_trials, (float _Complex)p, x);
}
FBR_EXPORT fb_status_t fb_rng_zbinomial(fb_rng_state_t *s, int n, double _Complex *x, int n_trials, double p) {
    return fb_rng_z_binomial(s, n, n_trials, (double _Complex)p, x);
}

FBR_EXPORT fb_status_t fb_rng_sbernoulli(fb_rng_state_t *s, int n, float *x, double p) {
    return fb_rng_s_bernoulli(s, n, (float)p, x);
}
FBR_EXPORT fb_status_t fb_rng_dbernoulli(fb_rng_state_t *s, int n, double *x, double p) {
    return fb_rng_d_bernoulli(s, n, p, x);
}
FBR_EXPORT fb_status_t fb_rng_cbernoulli(fb_rng_state_t *s, int n, float _Complex *x, double p) {
    return fb_rng_c_bernoulli(s, n, (float _Complex)p, x);
}
FBR_EXPORT fb_status_t fb_rng_zbernoulli(fb_rng_state_t *s, int n, double _Complex *x, double p) {
    return fb_rng_z_bernoulli(s, n, (double _Complex)p, x);
}

/* =========================================================================
 * Generic convenience aliases (appendix symbols)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_rng_uniform(fb_rng_state_t *s, int n, float *x, float a, float b) {
    return fb_rng_suniform(s, n, x, a, b);
}

FBR_EXPORT fb_status_t fb_rng_gaussian(fb_rng_state_t *s, int n, float *x, float mean, float sigma) {
    return fb_rng_sgaussian(s, n, x, mean, sigma);
}

FBR_EXPORT fb_status_t fb_rng_lognormal(fb_rng_state_t *s, int n, float *x, float mean, float sigma) {
    return fb_rng_slognormal(s, n, x, mean, sigma);
}

FBR_EXPORT fb_status_t fb_rng_exponential(fb_rng_state_t *s, int n, float *x, float lambda) {
    return fb_rng_sexponential(s, n, x, lambda);
}

FBR_EXPORT fb_status_t fb_rng_cauchy(fb_rng_state_t *s, int n, float *x, float x0, float gamma2) {
    return fb_rng_scauchy(s, n, x, x0, gamma2);
}

FBR_EXPORT fb_status_t fb_rng_beta(fb_rng_state_t *s, int n, float *x, float a, float b) {
    return fb_rng_sbeta(s, n, x, a, b);
}

FBR_EXPORT fb_status_t fb_rng_gamma(fb_rng_state_t *s, int n, float *x, float a, float b) {
    return fb_rng_sgamma(s, n, x, a, b);
}

FBR_EXPORT fb_status_t fb_rng_poisson(fb_rng_state_t *s, int n, float *x, double lambda) {
    return fb_rng_spoisson(s, n, x, lambda);
}

FBR_EXPORT fb_status_t fb_rng_binomial(fb_rng_state_t *s, int n, float *x, int n_trials, double p) {
    return fb_rng_sbinomial(s, n, x, n_trials, p);
}

FBR_EXPORT fb_status_t fb_rng_bernoulli(fb_rng_state_t *s, int n, float *x, double p) {
    return fb_rng_sbernoulli(s, n, x, p);
}
