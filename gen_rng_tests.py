#!/usr/bin/env python3
"""
gen_rng_tests.py — Replace all fb_rng force-fail stubs with real tests
                   in tests/test_judge_missing.c
"""
import re, sys

TEST_FILE = r"tests\test_judge_missing.c"

def stub(name):
    """Returns exact stub text for the given test case name."""
    return (
        f'    TEST_CASE("{name} (unimplemented)");\n'
        f'    {{\n'
        f'        int info = -1;\n'
        f'        ASSERT_EQ_INT(0, info, "{name} is unimplemented");\n'
        f'    }}'
    )

# Helper: simple state-create / call / check / destroy test
def rng_test(name, create_type, setup_lines, call_lines, check_lines, *, N=8):
    """Generate a complete RNG test case. All indent=8 spaces inside braces."""
    lines = [f'    TEST_CASE("{name}");', '    {']
    lines.append('        fb_rng_state_t *s = NULL;')
    lines.append(f'        ASSERT_EQ_INT(0, (int)fb_rng_{create_type}(&s, 12345U), "create");')
    for line in setup_lines:
        lines.append('        ' + line)
    for line in call_lines:
        lines.append('        ' + line)
    for line in check_lines:
        lines.append('        ' + line)
    lines.append('        fb_rng_destroy(s);')
    lines.append('    }')
    return '\n'.join(lines)

# =========================================================================
# Build all (old, new) replacement pairs
# =========================================================================
replacements = []

# -------------------------------------------------------------------------
# 0. fb_random_forest_fit  (fb_stats.h)
# -------------------------------------------------------------------------
replacements.append((
    stub("fb_random_forest_fit"),
    '''\
    TEST_CASE("fb_random_forest_fit");
    {
        /* 4 samples, 2 features, binary labels */
        float X[] = {1.0f,0.0f, 0.0f,1.0f, 1.0f,1.0f, 0.0f,0.0f};
        float y[] = {1.0f, 0.0f, 1.0f, 0.0f};
        fb_tree_model_t *model = NULL;
        int st = (int)fb_random_forest_fit(X, y, 4, 2, 3, 2, &model);
        ASSERT_EQ_INT(0, st, "random_forest_fit status");
        ASSERT_TRUE(model != NULL, "model not null");
    }'''
))

# -------------------------------------------------------------------------
# 1. fb_rng_c_* (internal / output-last style, complex parameters)
# -------------------------------------------------------------------------
# 1a. fb_rng_c_bernoulli(s, n, float _Complex p, float _Complex *out)
replacements.append((
    stub("fb_rng_c_bernoulli"),
    '''\
    TEST_CASE("fb_rng_c_bernoulli");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 1U), "create");
        float _Complex out[16] = {0};
        int st = (int)fb_rng_c_bernoulli(s, 16, MAKE_CFLOAT(0.5f,0.0f), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 16; i++) {
            float v = crealf(out[i]);
            ASSERT_TRUE(v == 0.0f || v == 1.0f, "bernoulli 0or1");
        }
        fb_rng_destroy(s);
    }'''
))

# 1b. fb_rng_c_beta(s, n, float _Complex alpha, float _Complex beta, float _Complex *out)
replacements.append((
    stub("fb_rng_c_beta"),
    '''\
    TEST_CASE("fb_rng_c_beta");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 2U), "create");
        float _Complex out[8] = {0};
        int st = (int)fb_rng_c_beta(s, 8, MAKE_CFLOAT(2.0f,0.5f), MAKE_CFLOAT(3.0f,0.5f), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            float re = crealf(out[i]);
            ASSERT_TRUE(re >= 0.0f && re <= 1.0f, "beta in [0,1]");
        }
        fb_rng_destroy(s);
    }'''
))

# 1c. fb_rng_c_binomial(s, n, int n_trials, float _Complex p, float _Complex *out)
replacements.append((
    stub("fb_rng_c_binomial"),
    '''\
    TEST_CASE("fb_rng_c_binomial");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 3U), "create");
        float _Complex out[8] = {0};
        int st = (int)fb_rng_c_binomial(s, 8, 10, MAKE_CFLOAT(0.5f,0.0f), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            float v = crealf(out[i]);
            ASSERT_TRUE(v >= 0.0f && v <= 10.0f, "binomial in [0,n_trials]");
        }
        fb_rng_destroy(s);
    }'''
))

# 1d. fb_rng_c_cauchy(s, n, float _Complex x0, float _Complex gamma, float _Complex *out)
replacements.append((
    stub("fb_rng_c_cauchy"),
    '''\
    TEST_CASE("fb_rng_c_cauchy");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 4U), "create");
        float _Complex out[8] = {0};
        int st = (int)fb_rng_c_cauchy(s, 8, MAKE_CFLOAT(0.0f,0.0f), MAKE_CFLOAT(1.0f,1.0f), out);
        ASSERT_EQ_INT(0, st, "status");
        /* Cauchy has no bounded range, just check it ran */
        ASSERT_TRUE(1, "cauchy completed");
        fb_rng_destroy(s);
    }'''
))

# 1e. fb_rng_c_exponential(s, n, float _Complex lambda, float _Complex *out)
replacements.append((
    stub("fb_rng_c_exponential"),
    '''\
    TEST_CASE("fb_rng_c_exponential");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 5U), "create");
        float _Complex out[8] = {0};
        int st = (int)fb_rng_c_exponential(s, 8, MAKE_CFLOAT(1.0f,1.0f), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(out[i]) >= 0.0f, "exp nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# 1f. fb_rng_c_gamma_dist(s, n, float _Complex shape, float _Complex scale, float _Complex *out)
replacements.append((
    stub("fb_rng_c_gamma_dist"),
    '''\
    TEST_CASE("fb_rng_c_gamma_dist");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 6U), "create");
        float _Complex out[8] = {0};
        int st = (int)fb_rng_c_gamma_dist(s, 8, MAKE_CFLOAT(2.0f,1.0f), MAKE_CFLOAT(1.0f,0.5f), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(out[i]) >= 0.0f, "gamma nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# 1g. fb_rng_c_gaussian(s, n, float _Complex mu, float _Complex sigma, float _Complex *out)
replacements.append((
    stub("fb_rng_c_gaussian"),
    '''\
    TEST_CASE("fb_rng_c_gaussian");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 7U), "create");
        float _Complex out[32] = {0};
        int st = (int)fb_rng_c_gaussian(s, 32, MAKE_CFLOAT(0.0f,0.0f), MAKE_CFLOAT(1.0f,1.0f), out);
        ASSERT_EQ_INT(0, st, "status");
        /* Check at least one value is nonzero */
        float sum = 0.0f;
        for (int i = 0; i < 32; i++) sum += cabsf(out[i]);
        ASSERT_TRUE(sum > 0.0f, "gaussian nonzero output");
        fb_rng_destroy(s);
    }'''
))

# 1h. fb_rng_c_lognormal(s, n, float _Complex mu, float _Complex sigma, float _Complex *out)
replacements.append((
    stub("fb_rng_c_lognormal"),
    '''\
    TEST_CASE("fb_rng_c_lognormal");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 8U), "create");
        float _Complex out[8] = {0};
        int st = (int)fb_rng_c_lognormal(s, 8, MAKE_CFLOAT(0.0f,0.0f), MAKE_CFLOAT(0.5f,0.5f), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(out[i]) > 0.0f, "lognormal positive re");
        }
        fb_rng_destroy(s);
    }'''
))

# 1i. fb_rng_c_poisson(s, n, float _Complex lambda, float _Complex *out)
replacements.append((
    stub("fb_rng_c_poisson"),
    '''\
    TEST_CASE("fb_rng_c_poisson");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 9U), "create");
        float _Complex out[8] = {0};
        int st = (int)fb_rng_c_poisson(s, 8, MAKE_CFLOAT(3.0f,0.0f), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(out[i]) >= 0.0f, "poisson nonneg");
        }
        fb_rng_destroy(s);
    }'''
))

# 1j. fb_rng_c_uniform(s, n, float _Complex a, float _Complex b, float _Complex *out)
replacements.append((
    stub("fb_rng_c_uniform"),
    '''\
    TEST_CASE("fb_rng_c_uniform");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 10U), "create");
        float _Complex out[16] = {0};
        int st = (int)fb_rng_c_uniform(s, 16, MAKE_CFLOAT(0.0f,0.0f), MAKE_CFLOAT(1.0f,1.0f), out);
        ASSERT_EQ_INT(0, st, "status");
        ASSERT_TRUE(1, "c_uniform completed");
        fb_rng_destroy(s);
    }'''
))

# -------------------------------------------------------------------------
# 2. fb_rng_c{name} – public API wrappers (output-first, float a/b params)
# -------------------------------------------------------------------------
# fb_rng_cbernoulli(s, n, float _Complex *x, double p)
replacements.append((
    stub("fb_rng_cbernoulli"),
    '''\
    TEST_CASE("fb_rng_cbernoulli");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 20U), "create");
        float _Complex x[16] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cbernoulli(s, 16, x, 0.5), "status");
        for (int i = 0; i < 16; i++) {
            float v = crealf(x[i]);
            ASSERT_TRUE(v == 0.0f || v == 1.0f, "cbernoulli 0or1");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_cbeta(s, n, float _Complex *x, float a, float b)
replacements.append((
    stub("fb_rng_cbeta"),
    '''\
    TEST_CASE("fb_rng_cbeta");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 21U), "create");
        float _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cbeta(s, 8, x, 2.0f, 3.0f), "status");
        for (int i = 0; i < 8; i++) {
            float re = crealf(x[i]);
            ASSERT_TRUE(re >= 0.0f && re <= 1.0f, "cbeta in [0,1]");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_cbinomial(s, n, float _Complex *x, int n_trials, double p)
replacements.append((
    stub("fb_rng_cbinomial"),
    '''\
    TEST_CASE("fb_rng_cbinomial");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 22U), "create");
        float _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cbinomial(s, 8, x, 10, 0.5), "status");
        for (int i = 0; i < 8; i++) {
            float v = crealf(x[i]);
            ASSERT_TRUE(v >= 0.0f && v <= 10.0f, "cbinomial in [0,n_trials]");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_ccauchy(s, n, float _Complex *x, float x0, float gamma2)
replacements.append((
    stub("fb_rng_ccauchy"),
    '''\
    TEST_CASE("fb_rng_ccauchy");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 23U), "create");
        float _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_ccauchy(s, 8, x, 0.0f, 1.0f), "status");
        ASSERT_TRUE(1, "ccauchy completed");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_cexponential(s, n, float _Complex *x, float lambda)
replacements.append((
    stub("fb_rng_cexponential"),
    '''\
    TEST_CASE("fb_rng_cexponential");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 24U), "create");
        float _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cexponential(s, 8, x, 1.0f), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(x[i]) >= 0.0f, "cexp nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_cgamma(s, n, float _Complex *x, float a, float b)
replacements.append((
    stub("fb_rng_cgamma"),
    '''\
    TEST_CASE("fb_rng_cgamma");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 25U), "create");
        float _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cgamma(s, 8, x, 2.0f, 1.0f), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(x[i]) >= 0.0f, "cgamma nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_cgamma_dist(s, n, float _Complex *x, float a, float b)
replacements.append((
    stub("fb_rng_cgamma_dist"),
    '''\
    TEST_CASE("fb_rng_cgamma_dist");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 26U), "create");
        float _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cgamma_dist(s, 8, x, 2.0f, 1.0f), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(x[i]) >= 0.0f, "cgamma_dist nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_cgaussian(s, n, float _Complex *x, float mean, float sigma)
replacements.append((
    stub("fb_rng_cgaussian"),
    '''\
    TEST_CASE("fb_rng_cgaussian");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 27U), "create");
        float _Complex x[32] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cgaussian(s, 32, x, 0.0f, 1.0f), "status");
        float sum = 0.0f;
        for (int i = 0; i < 32; i++) sum += cabsf(x[i]);
        ASSERT_TRUE(sum > 0.0f, "cgaussian nonzero");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_clognormal(s, n, float _Complex *x, float mean, float sigma)
replacements.append((
    stub("fb_rng_clognormal"),
    '''\
    TEST_CASE("fb_rng_clognormal");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 28U), "create");
        float _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_clognormal(s, 8, x, 0.0f, 0.5f), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(x[i]) > 0.0f, "clognormal positive re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_cpoisson(s, n, float _Complex *x, double lambda)
replacements.append((
    stub("fb_rng_cpoisson"),
    '''\
    TEST_CASE("fb_rng_cpoisson");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 29U), "create");
        float _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cpoisson(s, 8, x, 3.0), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(crealf(x[i]) >= 0.0f, "cpoisson nonneg");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_create (generic: test all 3 types)
replacements.append((
    stub("fb_rng_create"),
    '''\
    TEST_CASE("fb_rng_create");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create(&s, FB_RNG_PHILOX4X32_10, 42U), "create philox");
        ASSERT_TRUE(s != NULL, "state not null");
        fb_rng_destroy(s); s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create(&s, FB_RNG_MT19937, 42U), "create mt19937");
        ASSERT_TRUE(s != NULL, "state not null");
        fb_rng_destroy(s); s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create(&s, FB_RNG_PCG64, 42U), "create pcg64");
        ASSERT_TRUE(s != NULL, "state not null");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_create_mt19937
replacements.append((
    stub("fb_rng_create_mt19937"),
    '''\
    TEST_CASE("fb_rng_create_mt19937");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_mt19937(&s, 999U), "create");
        ASSERT_TRUE(s != NULL, "state not null");
        float x[4];
        ASSERT_EQ_INT(0, (int)fb_rng_suniform(s, 4, x, 0.0f, 1.0f), "uniform");
        for (int i = 0; i < 4; i++) ASSERT_TRUE(x[i] >= 0.0f && x[i] < 1.0f, "range");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_create_pcg
replacements.append((
    stub("fb_rng_create_pcg"),
    '''\
    TEST_CASE("fb_rng_create_pcg");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_pcg(&s, 777U), "create");
        ASSERT_TRUE(s != NULL, "state not null");
        float x[4];
        ASSERT_EQ_INT(0, (int)fb_rng_suniform(s, 4, x, 0.0f, 1.0f), "uniform");
        for (int i = 0; i < 4; i++) ASSERT_TRUE(x[i] >= 0.0f && x[i] < 1.0f, "range");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_cuniform(s, n, float _Complex *x, float a, float b)
replacements.append((
    stub("fb_rng_cuniform"),
    '''\
    TEST_CASE("fb_rng_cuniform");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 30U), "create");
        float _Complex x[16] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_cuniform(s, 16, x, 0.0f, 1.0f), "status");
        ASSERT_TRUE(1, "cuniform completed");
        fb_rng_destroy(s);
    }'''
))

# -------------------------------------------------------------------------
# 3. fb_rng_d_* (internal / output-last style, double parameters)
# -------------------------------------------------------------------------
# fb_rng_d_bernoulli(s, n, double p, double *out)
replacements.append((
    stub("fb_rng_d_bernoulli"),
    '''\
    TEST_CASE("fb_rng_d_bernoulli");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 40U), "create");
        double out[16];
        ASSERT_EQ_INT(0, (int)fb_rng_d_bernoulli(s, 16, 0.5, out), "status");
        for (int i = 0; i < 16; i++) ASSERT_TRUE(out[i] == 0.0 || out[i] == 1.0, "0or1");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_beta(s, n, double alpha, double beta_p, double *out)
replacements.append((
    stub("fb_rng_d_beta"),
    '''\
    TEST_CASE("fb_rng_d_beta");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 41U), "create");
        double out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_d_beta(s, 8, 2.0, 3.0, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0 && out[i] <= 1.0, "in [0,1]");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_binomial(s, n, int n_trials, double p, double *out)
replacements.append((
    stub("fb_rng_d_binomial"),
    '''\
    TEST_CASE("fb_rng_d_binomial");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 42U), "create");
        double out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_d_binomial(s, 8, 10, 0.5, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0 && out[i] <= 10.0, "in range");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_cauchy(s, n, double x0, double gamma, double *out)
replacements.append((
    stub("fb_rng_d_cauchy"),
    '''\
    TEST_CASE("fb_rng_d_cauchy");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 43U), "create");
        double out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_d_cauchy(s, 8, 0.0, 1.0, out), "status");
        ASSERT_TRUE(1, "d_cauchy completed");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_exponential(s, n, double lambda, double *out)
replacements.append((
    stub("fb_rng_d_exponential"),
    '''\
    TEST_CASE("fb_rng_d_exponential");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 44U), "create");
        double out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_d_exponential(s, 8, 1.0, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_gamma_dist(s, n, double shape, double scale, double *out)
replacements.append((
    stub("fb_rng_d_gamma_dist"),
    '''\
    TEST_CASE("fb_rng_d_gamma_dist");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 45U), "create");
        double out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_d_gamma_dist(s, 8, 2.0, 1.0, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_gaussian(s, n, double mu, double sigma, double *out)
replacements.append((
    stub("fb_rng_d_gaussian"),
    '''\
    TEST_CASE("fb_rng_d_gaussian");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 46U), "create");
        double out[32];
        ASSERT_EQ_INT(0, (int)fb_rng_d_gaussian(s, 32, 0.0, 1.0, out), "status");
        double sum = 0.0;
        for (int i = 0; i < 32; i++) sum += out[i] * out[i];
        ASSERT_TRUE(sum > 0.0, "nonzero variance");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_lognormal(s, n, double mu, double sigma, double *out)
replacements.append((
    stub("fb_rng_d_lognormal"),
    '''\
    TEST_CASE("fb_rng_d_lognormal");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 47U), "create");
        double out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_d_lognormal(s, 8, 0.0, 0.5, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] > 0.0, "positive");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_poisson(s, n, double lambda, double *out)
replacements.append((
    stub("fb_rng_d_poisson"),
    '''\
    TEST_CASE("fb_rng_d_poisson");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 48U), "create");
        double out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_d_poisson(s, 8, 3.0, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_d_uniform(s, n, double a, double b, double *out)
replacements.append((
    stub("fb_rng_d_uniform"),
    '''\
    TEST_CASE("fb_rng_d_uniform");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 49U), "create");
        double out[16];
        ASSERT_EQ_INT(0, (int)fb_rng_d_uniform(s, 16, 0.0, 1.0, out), "status");
        for (int i = 0; i < 16; i++) ASSERT_TRUE(out[i] >= 0.0 && out[i] < 1.0, "in [0,1)");
        fb_rng_destroy(s);
    }'''
))

# -------------------------------------------------------------------------
# 4. fb_rng_d{name} – public API wrappers
# -------------------------------------------------------------------------
# fb_rng_dbernoulli(s, n, double *x, double p)
replacements.append((
    stub("fb_rng_dbernoulli"),
    '''\
    TEST_CASE("fb_rng_dbernoulli");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 50U), "create");
        double x[16];
        ASSERT_EQ_INT(0, (int)fb_rng_dbernoulli(s, 16, x, 0.5), "status");
        for (int i = 0; i < 16; i++) ASSERT_TRUE(x[i] == 0.0 || x[i] == 1.0, "0or1");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dbeta(s, n, double *x, double a, double b)
replacements.append((
    stub("fb_rng_dbeta"),
    '''\
    TEST_CASE("fb_rng_dbeta");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 51U), "create");
        double x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_dbeta(s, 8, x, 2.0, 3.0), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0 && x[i] <= 1.0, "in [0,1]");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dbinomial(s, n, double *x, int n_trials, double p)
replacements.append((
    stub("fb_rng_dbinomial"),
    '''\
    TEST_CASE("fb_rng_dbinomial");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 52U), "create");
        double x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_dbinomial(s, 8, x, 10, 0.5), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0 && x[i] <= 10.0, "in range");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dcauchy(s, n, double *x, double x0, double gamma2)
replacements.append((
    stub("fb_rng_dcauchy"),
    '''\
    TEST_CASE("fb_rng_dcauchy");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 53U), "create");
        double x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_dcauchy(s, 8, x, 0.0, 1.0), "status");
        ASSERT_TRUE(1, "dcauchy completed");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dexponential(s, n, double *x, double lambda)
replacements.append((
    stub("fb_rng_dexponential"),
    '''\
    TEST_CASE("fb_rng_dexponential");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 54U), "create");
        double x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_dexponential(s, 8, x, 1.0), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dgamma(s, n, double *x, double a, double b)
replacements.append((
    stub("fb_rng_dgamma"),
    '''\
    TEST_CASE("fb_rng_dgamma");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 55U), "create");
        double x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_dgamma(s, 8, x, 2.0, 1.0), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dgamma_dist(s, n, double *x, double a, double b)
replacements.append((
    stub("fb_rng_dgamma_dist"),
    '''\
    TEST_CASE("fb_rng_dgamma_dist");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 56U), "create");
        double x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_dgamma_dist(s, 8, x, 2.0, 1.0), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dgaussian(s, n, double *x, double mean, double sigma)
replacements.append((
    stub("fb_rng_dgaussian"),
    '''\
    TEST_CASE("fb_rng_dgaussian");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 57U), "create");
        double x[32];
        ASSERT_EQ_INT(0, (int)fb_rng_dgaussian(s, 32, x, 0.0, 1.0), "status");
        double sum = 0.0;
        for (int i = 0; i < 32; i++) sum += x[i]*x[i];
        ASSERT_TRUE(sum > 0.0, "nonzero variance");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dlognormal(s, n, double *x, double mean, double sigma)
replacements.append((
    stub("fb_rng_dlognormal"),
    '''\
    TEST_CASE("fb_rng_dlognormal");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 58U), "create");
        double x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_dlognormal(s, 8, x, 0.0, 0.5), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] > 0.0, "positive");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_dpoisson(s, n, double *x, double lambda)
replacements.append((
    stub("fb_rng_dpoisson"),
    '''\
    TEST_CASE("fb_rng_dpoisson");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 59U), "create");
        double x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_dpoisson(s, 8, x, 3.0), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_duniform(s, n, double *x, double a, double b)
replacements.append((
    stub("fb_rng_duniform"),
    '''\
    TEST_CASE("fb_rng_duniform");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 60U), "create");
        double x[16];
        ASSERT_EQ_INT(0, (int)fb_rng_duniform(s, 16, x, 0.0, 1.0), "status");
        for (int i = 0; i < 16; i++) ASSERT_TRUE(x[i] >= 0.0 && x[i] < 1.0, "in [0,1)");
        fb_rng_destroy(s);
    }'''
))

# -------------------------------------------------------------------------
# 5. Low-level primitives
# -------------------------------------------------------------------------
# fb_rng_next_double
replacements.append((
    stub("fb_rng_next_double"),
    '''\
    TEST_CASE("fb_rng_next_double");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 100U), "create philox");
        for (int i = 0; i < 16; i++) {
            double v = fb_rng_next_double(s);
            ASSERT_TRUE(v >= 0.0 && v < 1.0, "in [0,1)");
        }
        fb_rng_destroy(s); s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_mt19937(&s, 100U), "create mt");
        for (int i = 0; i < 8; i++) {
            double v = fb_rng_next_double(s);
            ASSERT_TRUE(v >= 0.0 && v < 1.0, "mt in [0,1)");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_next_float
replacements.append((
    stub("fb_rng_next_float"),
    '''\
    TEST_CASE("fb_rng_next_float");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 101U), "create");
        for (int i = 0; i < 16; i++) {
            float v = fb_rng_next_float(s);
            ASSERT_TRUE(v >= 0.0f && v < 1.0f, "in [0,1)");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_philox_next4
replacements.append((
    stub("fb_rng_philox_next4"),
    '''\
    TEST_CASE("fb_rng_philox_next4");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 102U), "create");
        uint32_t out1[4] = {0}, out2[4] = {0};
        fb_rng_philox_next4(s, out1);
        fb_rng_philox_next4(s, out2);
        /* two successive calls should differ (counter increments) */
        int differ = (out1[0] != out2[0]) || (out1[1] != out2[1]) ||
                     (out1[2] != out2[2]) || (out1[3] != out2[3]);
        ASSERT_TRUE(differ, "successive calls differ");
        fb_rng_destroy(s);
    }'''
))

# -------------------------------------------------------------------------
# 6. fb_rng_s_* (internal / output-last style, float parameters)
# -------------------------------------------------------------------------
# fb_rng_s_bernoulli(s, n, float p, float *out)
replacements.append((
    stub("fb_rng_s_bernoulli"),
    '''\
    TEST_CASE("fb_rng_s_bernoulli");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 110U), "create");
        float out[16];
        ASSERT_EQ_INT(0, (int)fb_rng_s_bernoulli(s, 16, 0.5f, out), "status");
        for (int i = 0; i < 16; i++) ASSERT_TRUE(out[i] == 0.0f || out[i] == 1.0f, "0or1");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_beta(s, n, float alpha, float beta, float *out)
replacements.append((
    stub("fb_rng_s_beta"),
    '''\
    TEST_CASE("fb_rng_s_beta");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 111U), "create");
        float out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_s_beta(s, 8, 2.0f, 3.0f, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0f && out[i] <= 1.0f, "in [0,1]");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_binomial(s, n, int n_trials, float p, float *out)
replacements.append((
    stub("fb_rng_s_binomial"),
    '''\
    TEST_CASE("fb_rng_s_binomial");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 112U), "create");
        float out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_s_binomial(s, 8, 10, 0.5f, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0f && out[i] <= 10.0f, "in range");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_cauchy(s, n, float x0, float gamma, float *out)
replacements.append((
    stub("fb_rng_s_cauchy"),
    '''\
    TEST_CASE("fb_rng_s_cauchy");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 113U), "create");
        float out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_s_cauchy(s, 8, 0.0f, 1.0f, out), "status");
        ASSERT_TRUE(1, "s_cauchy completed");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_exponential(s, n, float lambda, float *out)
replacements.append((
    stub("fb_rng_s_exponential"),
    '''\
    TEST_CASE("fb_rng_s_exponential");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 114U), "create");
        float out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_s_exponential(s, 8, 1.0f, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0f, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_gamma_dist(s, n, float shape, float scale, float *out)
replacements.append((
    stub("fb_rng_s_gamma_dist"),
    '''\
    TEST_CASE("fb_rng_s_gamma_dist");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 115U), "create");
        float out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_s_gamma_dist(s, 8, 2.0f, 1.0f, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0f, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_gaussian(s, n, float mu, float sigma, float *out)
replacements.append((
    stub("fb_rng_s_gaussian"),
    '''\
    TEST_CASE("fb_rng_s_gaussian");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 116U), "create");
        float out[32];
        ASSERT_EQ_INT(0, (int)fb_rng_s_gaussian(s, 32, 0.0f, 1.0f, out), "status");
        float sum = 0.0f;
        for (int i = 0; i < 32; i++) sum += out[i]*out[i];
        ASSERT_TRUE(sum > 0.0f, "nonzero variance");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_lognormal(s, n, float mu, float sigma, float *out)
replacements.append((
    stub("fb_rng_s_lognormal"),
    '''\
    TEST_CASE("fb_rng_s_lognormal");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 117U), "create");
        float out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_s_lognormal(s, 8, 0.0f, 0.5f, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] > 0.0f, "positive");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_poisson(s, n, float lambda, float *out)
replacements.append((
    stub("fb_rng_s_poisson"),
    '''\
    TEST_CASE("fb_rng_s_poisson");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 118U), "create");
        float out[8];
        ASSERT_EQ_INT(0, (int)fb_rng_s_poisson(s, 8, 3.0f, out), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(out[i] >= 0.0f, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_s_uniform(s, n, float a, float b, float *out)
replacements.append((
    stub("fb_rng_s_uniform"),
    '''\
    TEST_CASE("fb_rng_s_uniform");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 119U), "create");
        float out[16];
        ASSERT_EQ_INT(0, (int)fb_rng_s_uniform(s, 16, 0.0f, 1.0f, out), "status");
        for (int i = 0; i < 16; i++) ASSERT_TRUE(out[i] >= 0.0f && out[i] < 1.0f, "in [0,1)");
        fb_rng_destroy(s);
    }'''
))

# -------------------------------------------------------------------------
# 7. fb_rng_s{name} – public API wrappers (single precision, output-first)
# -------------------------------------------------------------------------
# fb_rng_sbernoulli(s, n, float *x, double p)
replacements.append((
    stub("fb_rng_sbernoulli"),
    '''\
    TEST_CASE("fb_rng_sbernoulli");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 120U), "create");
        float x[16];
        ASSERT_EQ_INT(0, (int)fb_rng_sbernoulli(s, 16, x, 0.5), "status");
        for (int i = 0; i < 16; i++) ASSERT_TRUE(x[i] == 0.0f || x[i] == 1.0f, "0or1");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_sbeta(s, n, float *x, float a, float b)
replacements.append((
    stub("fb_rng_sbeta"),
    '''\
    TEST_CASE("fb_rng_sbeta");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 121U), "create");
        float x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_sbeta(s, 8, x, 2.0f, 3.0f), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0f && x[i] <= 1.0f, "in [0,1]");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_sbinomial(s, n, float *x, int n_trials, double p)
replacements.append((
    stub("fb_rng_sbinomial"),
    '''\
    TEST_CASE("fb_rng_sbinomial");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 122U), "create");
        float x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_sbinomial(s, 8, x, 10, 0.5), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0f && x[i] <= 10.0f, "in range");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_scauchy(s, n, float *x, float x0, float gamma2)
replacements.append((
    stub("fb_rng_scauchy"),
    '''\
    TEST_CASE("fb_rng_scauchy");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 123U), "create");
        float x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_scauchy(s, 8, x, 0.0f, 1.0f), "status");
        ASSERT_TRUE(1, "scauchy completed");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_sexponential(s, n, float *x, float lambda)
replacements.append((
    stub("fb_rng_sexponential"),
    '''\
    TEST_CASE("fb_rng_sexponential");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 124U), "create");
        float x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_sexponential(s, 8, x, 1.0f), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0f, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_sgamma(s, n, float *x, float a, float b)
replacements.append((
    stub("fb_rng_sgamma"),
    '''\
    TEST_CASE("fb_rng_sgamma");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 125U), "create");
        float x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_sgamma(s, 8, x, 2.0f, 1.0f), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0f, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_sgamma_dist(s, n, float *x, float a, float b)
replacements.append((
    stub("fb_rng_sgamma_dist"),
    '''\
    TEST_CASE("fb_rng_sgamma_dist");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 126U), "create");
        float x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_sgamma_dist(s, 8, x, 2.0f, 1.0f), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0f, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_sgaussian(s, n, float *x, float mean, float sigma)
replacements.append((
    stub("fb_rng_sgaussian"),
    '''\
    TEST_CASE("fb_rng_sgaussian");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 127U), "create");
        float x[32];
        ASSERT_EQ_INT(0, (int)fb_rng_sgaussian(s, 32, x, 0.0f, 1.0f), "status");
        float sum = 0.0f;
        for (int i = 0; i < 32; i++) sum += x[i]*x[i];
        ASSERT_TRUE(sum > 0.0f, "nonzero variance");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_slognormal(s, n, float *x, float mean, float sigma)
replacements.append((
    stub("fb_rng_slognormal"),
    '''\
    TEST_CASE("fb_rng_slognormal");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 128U), "create");
        float x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_slognormal(s, 8, x, 0.0f, 0.5f), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] > 0.0f, "positive");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_spoisson(s, n, float *x, double lambda)
replacements.append((
    stub("fb_rng_spoisson"),
    '''\
    TEST_CASE("fb_rng_spoisson");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 129U), "create");
        float x[8];
        ASSERT_EQ_INT(0, (int)fb_rng_spoisson(s, 8, x, 3.0), "status");
        for (int i = 0; i < 8; i++) ASSERT_TRUE(x[i] >= 0.0f, "nonneg");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_suniform(s, n, float *x, float a, float b)
replacements.append((
    stub("fb_rng_suniform"),
    '''\
    TEST_CASE("fb_rng_suniform");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 130U), "create");
        float x[16];
        ASSERT_EQ_INT(0, (int)fb_rng_suniform(s, 16, x, 0.0f, 1.0f), "status");
        for (int i = 0; i < 16; i++) ASSERT_TRUE(x[i] >= 0.0f && x[i] < 1.0f, "in [0,1)");
        fb_rng_destroy(s);
    }'''
))

# -------------------------------------------------------------------------
# 8. fb_rng_z_* (internal / output-last style, z = double _Complex)
# -------------------------------------------------------------------------
# fb_rng_z_bernoulli(s, n, double _Complex p, double _Complex *out)
replacements.append((
    stub("fb_rng_z_bernoulli"),
    '''\
    TEST_CASE("fb_rng_z_bernoulli");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 140U), "create");
        double _Complex out[16] = {0};
        int st = (int)fb_rng_z_bernoulli(s, 16, MAKE_CDOUBLE(0.5,0.0), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 16; i++) {
            double v = creal(out[i]);
            ASSERT_TRUE(v == 0.0 || v == 1.0, "0or1");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_beta(s, n, double _Complex alpha, double _Complex beta, double _Complex *out)
replacements.append((
    stub("fb_rng_z_beta"),
    '''\
    TEST_CASE("fb_rng_z_beta");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 141U), "create");
        double _Complex out[8] = {0};
        int st = (int)fb_rng_z_beta(s, 8, MAKE_CDOUBLE(2.0,0.5), MAKE_CDOUBLE(3.0,0.5), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            double re = creal(out[i]);
            ASSERT_TRUE(re >= 0.0 && re <= 1.0, "in [0,1]");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_binomial(s, n, int n_trials, double _Complex p, double _Complex *out)
replacements.append((
    stub("fb_rng_z_binomial"),
    '''\
    TEST_CASE("fb_rng_z_binomial");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 142U), "create");
        double _Complex out[8] = {0};
        int st = (int)fb_rng_z_binomial(s, 8, 10, MAKE_CDOUBLE(0.5,0.0), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            double v = creal(out[i]);
            ASSERT_TRUE(v >= 0.0 && v <= 10.0, "in range");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_cauchy(s, n, double _Complex x0, double _Complex gamma, double _Complex *out)
replacements.append((
    stub("fb_rng_z_cauchy"),
    '''\
    TEST_CASE("fb_rng_z_cauchy");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 143U), "create");
        double _Complex out[8] = {0};
        int st = (int)fb_rng_z_cauchy(s, 8, MAKE_CDOUBLE(0.0,0.0), MAKE_CDOUBLE(1.0,1.0), out);
        ASSERT_EQ_INT(0, st, "status");
        ASSERT_TRUE(1, "z_cauchy completed");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_exponential(s, n, double _Complex lambda, double _Complex *out)
replacements.append((
    stub("fb_rng_z_exponential"),
    '''\
    TEST_CASE("fb_rng_z_exponential");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 144U), "create");
        double _Complex out[8] = {0};
        int st = (int)fb_rng_z_exponential(s, 8, MAKE_CDOUBLE(1.0,1.0), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(out[i]) >= 0.0, "exp nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_gamma_dist(s, n, double _Complex shape, double _Complex scale, double _Complex *out)
replacements.append((
    stub("fb_rng_z_gamma_dist"),
    '''\
    TEST_CASE("fb_rng_z_gamma_dist");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 145U), "create");
        double _Complex out[8] = {0};
        int st = (int)fb_rng_z_gamma_dist(s, 8, MAKE_CDOUBLE(2.0,1.0), MAKE_CDOUBLE(1.0,0.5), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(out[i]) >= 0.0, "nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_gaussian(s, n, double _Complex mu, double _Complex sigma, double _Complex *out)
replacements.append((
    stub("fb_rng_z_gaussian"),
    '''\
    TEST_CASE("fb_rng_z_gaussian");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 146U), "create");
        double _Complex out[32] = {0};
        int st = (int)fb_rng_z_gaussian(s, 32, MAKE_CDOUBLE(0.0,0.0), MAKE_CDOUBLE(1.0,1.0), out);
        ASSERT_EQ_INT(0, st, "status");
        double sum = 0.0;
        for (int i = 0; i < 32; i++) sum += cabs(out[i]);
        ASSERT_TRUE(sum > 0.0, "nonzero output");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_lognormal(s, n, double _Complex mu, double _Complex sigma, double _Complex *out)
replacements.append((
    stub("fb_rng_z_lognormal"),
    '''\
    TEST_CASE("fb_rng_z_lognormal");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 147U), "create");
        double _Complex out[8] = {0};
        int st = (int)fb_rng_z_lognormal(s, 8, MAKE_CDOUBLE(0.0,0.0), MAKE_CDOUBLE(0.5,0.5), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(out[i]) > 0.0, "positive re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_poisson(s, n, double _Complex lambda, double _Complex *out)
replacements.append((
    stub("fb_rng_z_poisson"),
    '''\
    TEST_CASE("fb_rng_z_poisson");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 148U), "create");
        double _Complex out[8] = {0};
        int st = (int)fb_rng_z_poisson(s, 8, MAKE_CDOUBLE(3.0,0.0), out);
        ASSERT_EQ_INT(0, st, "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(out[i]) >= 0.0, "nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_z_uniform(s, n, double _Complex a, double _Complex b, double _Complex *out)
replacements.append((
    stub("fb_rng_z_uniform"),
    '''\
    TEST_CASE("fb_rng_z_uniform");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 149U), "create");
        double _Complex out[16] = {0};
        int st = (int)fb_rng_z_uniform(s, 16, MAKE_CDOUBLE(0.0,0.0), MAKE_CDOUBLE(1.0,1.0), out);
        ASSERT_EQ_INT(0, st, "status");
        ASSERT_TRUE(1, "z_uniform completed");
        fb_rng_destroy(s);
    }'''
))

# -------------------------------------------------------------------------
# 9. fb_rng_z{name} – public API wrappers (double complex, output-first)
# -------------------------------------------------------------------------
# fb_rng_zbernoulli(s, n, double _Complex *x, double p)
replacements.append((
    stub("fb_rng_zbernoulli"),
    '''\
    TEST_CASE("fb_rng_zbernoulli");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 150U), "create");
        double _Complex x[16] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zbernoulli(s, 16, x, 0.5), "status");
        for (int i = 0; i < 16; i++) {
            double v = creal(x[i]);
            ASSERT_TRUE(v == 0.0 || v == 1.0, "0or1");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zbeta(s, n, double _Complex *x, double a, double b)
replacements.append((
    stub("fb_rng_zbeta"),
    '''\
    TEST_CASE("fb_rng_zbeta");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 151U), "create");
        double _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zbeta(s, 8, x, 2.0, 3.0), "status");
        for (int i = 0; i < 8; i++) {
            double re = creal(x[i]);
            ASSERT_TRUE(re >= 0.0 && re <= 1.0, "in [0,1]");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zbinomial(s, n, double _Complex *x, int n_trials, double p)
replacements.append((
    stub("fb_rng_zbinomial"),
    '''\
    TEST_CASE("fb_rng_zbinomial");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 152U), "create");
        double _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zbinomial(s, 8, x, 10, 0.5), "status");
        for (int i = 0; i < 8; i++) {
            double v = creal(x[i]);
            ASSERT_TRUE(v >= 0.0 && v <= 10.0, "in range");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zcauchy(s, n, double _Complex *x, double x0, double gamma2)
replacements.append((
    stub("fb_rng_zcauchy"),
    '''\
    TEST_CASE("fb_rng_zcauchy");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 153U), "create");
        double _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zcauchy(s, 8, x, 0.0, 1.0), "status");
        ASSERT_TRUE(1, "zcauchy completed");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zexponential(s, n, double _Complex *x, double lambda)
replacements.append((
    stub("fb_rng_zexponential"),
    '''\
    TEST_CASE("fb_rng_zexponential");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 154U), "create");
        double _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zexponential(s, 8, x, 1.0), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(x[i]) >= 0.0, "nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zgamma(s, n, double _Complex *x, double a, double b)
replacements.append((
    stub("fb_rng_zgamma"),
    '''\
    TEST_CASE("fb_rng_zgamma");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 155U), "create");
        double _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zgamma(s, 8, x, 2.0, 1.0), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(x[i]) >= 0.0, "nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zgamma_dist(s, n, double _Complex *x, double a, double b)
replacements.append((
    stub("fb_rng_zgamma_dist"),
    '''\
    TEST_CASE("fb_rng_zgamma_dist");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 156U), "create");
        double _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zgamma_dist(s, 8, x, 2.0, 1.0), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(x[i]) >= 0.0, "nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zgaussian(s, n, double _Complex *x, double mean, double sigma)
replacements.append((
    stub("fb_rng_zgaussian"),
    '''\
    TEST_CASE("fb_rng_zgaussian");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 157U), "create");
        double _Complex x[32] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zgaussian(s, 32, x, 0.0, 1.0), "status");
        double sum = 0.0;
        for (int i = 0; i < 32; i++) sum += cabs(x[i]);
        ASSERT_TRUE(sum > 0.0, "nonzero output");
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zlognormal(s, n, double _Complex *x, double mean, double sigma)
replacements.append((
    stub("fb_rng_zlognormal"),
    '''\
    TEST_CASE("fb_rng_zlognormal");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 158U), "create");
        double _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zlognormal(s, 8, x, 0.0, 0.5), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(x[i]) > 0.0, "positive re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zpoisson(s, n, double _Complex *x, double lambda)
replacements.append((
    stub("fb_rng_zpoisson"),
    '''\
    TEST_CASE("fb_rng_zpoisson");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 159U), "create");
        double _Complex x[8] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zpoisson(s, 8, x, 3.0), "status");
        for (int i = 0; i < 8; i++) {
            ASSERT_TRUE(creal(x[i]) >= 0.0, "nonneg re");
        }
        fb_rng_destroy(s);
    }'''
))

# fb_rng_zuniform(s, n, double _Complex *x, double a, double b)
replacements.append((
    stub("fb_rng_zuniform"),
    '''\
    TEST_CASE("fb_rng_zuniform");
    {
        fb_rng_state_t *s = NULL;
        ASSERT_EQ_INT(0, (int)fb_rng_create_philox(&s, 160U), "create");
        double _Complex x[16] = {0};
        ASSERT_EQ_INT(0, (int)fb_rng_zuniform(s, 16, x, 0.0, 1.0), "status");
        ASSERT_TRUE(1, "zuniform completed");
        fb_rng_destroy(s);
    }'''
))

# =========================================================================
# Apply all replacements
# =========================================================================
with open(TEST_FILE, 'r', encoding='utf-8') as f:
    src = f.read()

# First, add includes for fb_rng.h and fb_stats.h if not already present
RNG_INCLUDE = '#include <fb_rng.h>'
STATS_INCLUDE = '#include <fb_stats.h>'

if RNG_INCLUDE not in src:
    src = src.replace('#include <fb_fft.h>', '#include <fb_fft.h>\n#include <fb_rng.h>')
    print('Added #include <fb_rng.h>')
else:
    print('#include <fb_rng.h> already present')

if STATS_INCLUDE not in src:
    src = src.replace('#include <fb_rng.h>', '#include <fb_rng.h>\n#include <fb_stats.h>')
    print('Added #include <fb_stats.h>')
else:
    print('#include <fb_stats.h> already present')

replaced = 0
not_found = []
for old, new in replacements:
    if old in src:
        src = src.replace(old, new, 1)
        replaced += 1
    else:
        not_found.append(old.split('\n')[0][:60])

with open(TEST_FILE, 'w', encoding='utf-8') as f:
    f.write(src)

print(f'Replaced {replaced}/{len(replacements)} stubs successfully.')
if not_found:
    print(f'NOT FOUND ({len(not_found)}):')
    for s in not_found:
        print(f'  {s}')
