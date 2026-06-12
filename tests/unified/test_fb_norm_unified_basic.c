/*
 * test_fb_norm_unified_basic.c — layer norm on [1,2,3,4]
 */
#include "fb_unified.h"
#include "test_common.h"
#include "complex_math_builtins.h"

#include <stdio.h>

static void assert_float_vector_close(const float *actual, const float *expected, size_t n, float tol,
                                      const char *name) {
    for (size_t i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%zu]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void assert_double_vector_close(const double *actual, const double *expected, size_t n, double tol,
                                       const char *name) {
    for (size_t i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%zu]", name, i);
        ASSERT_EQ_DBL(actual[i], expected[i], tol, label);
    }
}

int main(void) {
    printf("=== fb_norm_unified tests ===\n");

    /* Layer norm on [1,2,3,4] (1 row, 4 cols)
     * mean=2.5, var=1.25, std=sqrt(1.25)
     * normalised: (x-2.5)/sqrt(1.25+1e-6)
     */
    float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[4] = {0.0f};
    float mean_stats[1] = {-1.0f};
    float var_stats[1] = {-1.0f};
    float eps = 1e-6f;

    fb_status_t st =
        fb_norm_unified(FB_NORM_LAYER, FB_PREC_FP32, x, y, 1, 4, 1, eps, NULL, NULL, mean_stats, var_stats);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "layer_norm status");

    /* Expected values */
    float mean = 2.5f;
    float std_val = sqrtf(1.25f + eps);
    float e0 = (1.0f - mean) / std_val;
    float e1 = (2.0f - mean) / std_val;
    float e2 = (3.0f - mean) / std_val;
    float e3 = (4.0f - mean) / std_val;

    ASSERT_EQ_FLT(y[0], e0, 1e-5f, "norm[0]");
    ASSERT_EQ_FLT(y[1], e1, 1e-5f, "norm[1]");
    ASSERT_EQ_FLT(y[2], e2, 1e-5f, "norm[2]");
    ASSERT_EQ_FLT(y[3], e3, 1e-5f, "norm[3]");
    ASSERT_EQ_FLT(mean_stats[0], mean, 1e-6f, "layer mean stats[0]");
    ASSERT_EQ_FLT(var_stats[0], 1.25f, 1e-6f, "layer var stats[0]");

    /* Z-score with 2 rows x 2 cols */
    float x2[4] = {0.0f, 2.0f, 1.0f, 3.0f};
    float y2[4] = {0.0f};
    float zscore_var = -1.0f;
    st = fb_norm_unified(FB_NORM_ZSCORE, FB_PREC_FP32, x2, y2, 2, 2, 1, eps, NULL, NULL, NULL, &zscore_var);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "zscore status");
    {
        float std_z = sqrtf(1.25f + eps);
        float expected_z[4] = {
            (0.0f - 1.5f) / std_z,
            (2.0f - 1.5f) / std_z,
            (1.0f - 1.5f) / std_z,
            (3.0f - 1.5f) / std_z,
        };
        assert_float_vector_close(y2, expected_z, 4, 1e-5f, "fp32 zscore");
        ASSERT_EQ_FLT(zscore_var, 1.25f, 1e-6f, "fp32 zscore var only");
    }

    /* FP32 batch norm populates per-column statistics */
    {
        float xb[6] = {1.0f, 2.0f, 4.0f, 5.0f, 6.0f, 8.0f};
        float yb[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float batch_mean[3] = {-1.0f, -1.0f, -1.0f};
        float batch_var[3] = {-1.0f, -1.0f, -1.0f};
        float expected[6] = {-1.0f, -1.0f, -1.0f, 1.0f, 1.0f, 1.0f};
        float expected_mean[3] = {3.0f, 4.0f, 6.0f};
        float expected_var[3] = {4.0f, 4.0f, 4.0f};

        st = fb_norm_unified(FB_NORM_BATCH, FB_PREC_FP32, xb, yb, 2, 3, 1, eps, NULL, NULL, batch_mean, batch_var);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp32 batch stats status");
        assert_float_vector_close(yb, expected, 6, 1e-5f, "fp32 batch stats output");
        assert_float_vector_close(batch_mean, expected_mean, 3, 1e-6f, "fp32 batch mean");
        assert_float_vector_close(batch_var, expected_var, 3, 1e-6f, "fp32 batch var");
    }

    /* FP32 layer norm accepts mean_out without requiring var_out */
    {
        float xl[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
        float yl[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float layer_mean[2] = {-1.0f, -1.0f};
        float inv = 1.0f / sqrtf((2.0f / 3.0f) + eps);
        float expected[6] = {
            -inv, 0.0f, inv, -inv, 0.0f, inv,
        };
        float expected_mean[2] = {2.0f, 5.0f};

        st = fb_norm_unified(FB_NORM_LAYER, FB_PREC_FP32, xl, yl, 2, 3, 1, eps, NULL, NULL, layer_mean, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp32 layer mean-only status");
        assert_float_vector_close(yl, expected, 6, 1e-5f, "fp32 layer mean-only output");
        assert_float_vector_close(layer_mean, expected_mean, 2, 1e-6f, "fp32 layer mean-only");
    }

    /* FP64 batch norm with scale and bias */
    {
        double xb[4] = {1.0, 2.0, 3.0, 6.0};
        double yb[4] = {0.0, 0.0, 0.0, 0.0};
        double gamma[2] = {2.0, 0.5};
        double beta[2] = {10.0, -1.0};
        double inv0 = 1.0 / sqrt(1.0 + eps);
        double inv1 = 1.0 / sqrt(4.0 + eps);
        double expected[4] = {
            gamma[0] * (xb[0] - 2.0) * inv0 + beta[0],
            gamma[1] * (xb[1] - 4.0) * inv1 + beta[1],
            gamma[0] * (xb[2] - 2.0) * inv0 + beta[0],
            gamma[1] * (xb[3] - 4.0) * inv1 + beta[1],
        };

        st = fb_norm_unified(FB_NORM_BATCH, FB_PREC_FP64, xb, yb, 2, 2, 1, eps, gamma, beta, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 batch norm status");
        assert_double_vector_close(yb, expected, 4, 1e-12, "fp64 batch norm");
    }

    /* FP64 instance norm degenerates to beta when spatial=1 */
    {
        double xi[6] = {5.0, 7.0, 9.0, 11.0, 13.0, 15.0};
        double yi[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double mean_stats[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double var_stats[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        double gamma[3] = {2.0, 3.0, 4.0};
        double beta[3] = {10.0, 20.0, 30.0};
        double expected[6] = {10.0, 20.0, 30.0, 10.0, 20.0, 30.0};
        double expected_var[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        st = fb_norm_unified(FB_NORM_INSTANCE, FB_PREC_FP64, xi, yi, 2, 3, 1, eps, gamma, beta, mean_stats, var_stats);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 instance norm status");
        assert_double_vector_close(yi, expected, 6, 1e-12, "fp64 instance norm");
        assert_double_vector_close(mean_stats, xi, 6, 1e-12, "fp64 instance mean stats");
        assert_double_vector_close(var_stats, expected_var, 6, 1e-12, "fp64 instance var stats");
    }

    /* FP64 group norm over two channel groups */
    {
        double xg[4] = {1.0, 3.0, 5.0, 7.0};
        double yg[4] = {0.0, 0.0, 0.0, 0.0};
        double mean_stats[2] = {-1.0, -1.0};
        double var_stats[2] = {-1.0, -1.0};
        double inv = 1.0 / sqrt(1.0 + eps);
        double expected[4] = {-inv, inv, -inv, inv};
        double expected_mean[2] = {2.0, 6.0};
        double expected_var[2] = {1.0, 1.0};

        st = fb_norm_unified(FB_NORM_GROUP, FB_PREC_FP64, xg, yg, 1, 4, 2, eps, NULL, NULL, mean_stats, var_stats);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 group norm status");
        assert_double_vector_close(yg, expected, 4, 1e-12, "fp64 group norm");
        assert_double_vector_close(mean_stats, expected_mean, 2, 1e-12, "fp64 group mean stats");
        assert_double_vector_close(var_stats, expected_var, 2, 1e-12, "fp64 group var stats");
    }

    /* FP64 RMS norm is applied per row */
    {
        double xr[6] = {1.0, 2.0, 2.0, 0.0, 3.0, 4.0};
        double yr[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double inv0 = 1.0 / sqrt(3.0 + eps);
        double inv1 = 1.0 / sqrt((25.0 / 3.0) + eps);
        double expected[6] = {
            xr[0] * inv0, xr[1] * inv0, xr[2] * inv0, xr[3] * inv1, xr[4] * inv1, xr[5] * inv1,
        };

        st = fb_norm_unified(FB_NORM_RMS, FB_PREC_FP64, xr, yr, 2, 3, 1, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 rms norm status");
        assert_double_vector_close(yr, expected, 6, 1e-12, "fp64 rms norm");
    }

    /* FP64 L1 normalization and zero-vector edge case */
    {
        double xl1[3] = {-1.0, 2.0, -3.0};
        double yl1[3] = {0.0, 0.0, 0.0};
        double expected[3] = {-1.0 / 6.0, 2.0 / 6.0, -3.0 / 6.0};
        double xzero[3] = {0.0, 0.0, 0.0};
        double yzero[3] = {1.0, 1.0, 1.0};
        double zero_expected[3] = {0.0, 0.0, 0.0};

        st = fb_norm_unified(FB_NORM_L1, FB_PREC_FP64, xl1, yl1, 1, 3, 1, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 l1 norm status");
        assert_double_vector_close(yl1, expected, 3, 1e-12, "fp64 l1 norm");

        st = fb_norm_unified(FB_NORM_L1, FB_PREC_FP64, xzero, yzero, 1, 3, 1, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 l1 zero status");
        assert_double_vector_close(yzero, zero_expected, 3, 1e-12, "fp64 l1 zero");
    }

    /* FP64 max norm and zero-vector edge case */
    {
        double xm64[4] = {-2.0, 1.0, 4.0, -3.0};
        double ym64[4] = {0.0, 0.0, 0.0, 0.0};
        double expected[4] = {-0.5, 0.25, 1.0, -0.75};
        double xzero[2] = {0.0, 0.0};
        double yzero[2] = {1.0, 1.0};
        double zero_expected[2] = {0.0, 0.0};

        st = fb_norm_unified(FB_NORM_MAX, FB_PREC_FP64, xm64, ym64, 1, 4, 1, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 max norm status");
        assert_double_vector_close(ym64, expected, 4, 1e-12, "fp64 max norm");

        st = fb_norm_unified(FB_NORM_MAX, FB_PREC_FP64, xzero, yzero, 1, 2, 1, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 max zero status");
        assert_double_vector_close(yzero, zero_expected, 2, 1e-12, "fp64 max zero");
    }

    /* Existing FP64 variants still behave correctly */
    {
        double xz[4] = {0.0, 2.0, 1.0, 3.0};
        double yz[4] = {0.0, 0.0, 0.0, 0.0};
        double mean_z = -1.0;
        double var_z = -1.0;
        double std_z = sqrt(1.25 + eps);
        double expected_z[4] = {
            (0.0 - 1.5) / std_z,
            (2.0 - 1.5) / std_z,
            (1.0 - 1.5) / std_z,
            (3.0 - 1.5) / std_z,
        };
        double xl2[3] = {2.0, 3.0, 6.0};
        double yl2[3] = {0.0, 0.0, 0.0};
        double untouched_mean[2] = {111.0, 222.0};
        double untouched_var[2] = {333.0, 444.0};
        double expected_untouched_mean[2] = {111.0, 222.0};
        double expected_untouched_var[2] = {333.0, 444.0};
        double l2_norm = sqrt(49.0);
        double expected_l2[3] = {2.0 / l2_norm, 3.0 / l2_norm, 6.0 / l2_norm};
        double xminmax[3] = {2.0, 4.0, 6.0};
        double yminmax[3] = {0.0, 0.0, 0.0};
        double expected_minmax[3] = {0.0, 0.5, 1.0};
        double xflat[3] = {7.0, 7.0, 7.0};
        double yflat[3] = {1.0, 1.0, 1.0};
        double flat_expected[3] = {0.0, 0.0, 0.0};

        st = fb_norm_unified(FB_NORM_ZSCORE, FB_PREC_FP64, xz, yz, 2, 2, 1, eps, NULL, NULL, &mean_z, &var_z);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 zscore status");
        assert_double_vector_close(yz, expected_z, 4, 1e-12, "fp64 zscore");
        ASSERT_EQ_DBL(mean_z, 1.5, 1e-12, "fp64 zscore mean");
        ASSERT_EQ_DBL(var_z, 1.25, 1e-12, "fp64 zscore var");

        st = fb_norm_unified(FB_NORM_L2, FB_PREC_FP64, xl2, yl2, 1, 3, 1, eps, NULL, NULL, untouched_mean,
                             untouched_var);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 l2 status");
        assert_double_vector_close(yl2, expected_l2, 3, 1e-12, "fp64 l2");
        assert_double_vector_close(untouched_mean, expected_untouched_mean, 2, 1e-12, "fp64 l2 mean untouched");
        assert_double_vector_close(untouched_var, expected_untouched_var, 2, 1e-12, "fp64 l2 var untouched");

        st = fb_norm_unified(FB_NORM_MINMAX, FB_PREC_FP64, xminmax, yminmax, 1, 3, 1, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 minmax status");
        assert_double_vector_close(yminmax, expected_minmax, 3, 1e-12, "fp64 minmax");

        st = fb_norm_unified(FB_NORM_MINMAX, FB_PREC_FP64, xflat, yflat, 1, 3, 1, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 flat minmax status");
        assert_double_vector_close(yflat, flat_expected, 3, 1e-12, "fp64 flat minmax");
    }

    /* Guard paths */
    {
        double xbad[3] = {1.0, 2.0, 3.0};
        double ybad[3] = {0.0, 0.0, 0.0};
        double one = 1.0;
        double out = 0.0;

        st = fb_norm_unified(FB_NORM_GROUP, FB_PREC_FP64, xbad, ybad, 1, 3, 2, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "invalid group count status");

        st = fb_norm_unified(FB_NORM_L2, FB_PREC_FP64, &one, &out, 0, 1, 1, eps, NULL, NULL, NULL, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "zero rows status");
    }

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
