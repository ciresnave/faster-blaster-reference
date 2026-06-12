/*
 * test_fb_reduction_unified_basic.c — sum reduction = n*(n+1)/2
 */
#include "fb_unified.h"
#include "test_common.h"

#include <stdio.h>

static void check_axis_reduce_f(fb_reduce_op_t op, const float *input, size_t rows, size_t cols, int axis,
                                const float *expected, float tol, const char *name) {
    float out[8] = {0.0f};
    size_t out_n = (axis == 0) ? cols : rows;
    fb_status_t st = fb_reduction_unified(op, FB_PREC_FP32, input, rows * cols, out, axis, rows, cols);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, name);
    for (size_t i = 0; i < out_n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%zu]", name, i);
        ASSERT_EQ_FLT(out[i], expected[i], tol, label);
    }
}

static void check_axis_reduce_d(fb_reduce_op_t op, const double *input, size_t rows, size_t cols, int axis,
                                const double *expected, double tol, const char *name) {
    double out[8] = {0.0};
    size_t out_n = (axis == 0) ? cols : rows;
    fb_status_t st = fb_reduction_unified(op, FB_PREC_FP64, input, rows * cols, out, axis, rows, cols);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, name);
    for (size_t i = 0; i < out_n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%zu]", name, i);
        ASSERT_EQ_DBL(out[i], expected[i], tol, label);
    }
}

int main(void) {
    printf("=== fb_reduction_unified tests ===\n");

    /* Sum of 1..10 = 55 */
    int N = 10;
    float xs[10] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
    float result = 0.0f;

    fb_status_t st = fb_reduction_unified(FB_REDUCE_SUM, FB_PREC_FP32, xs, (size_t)N, &result, -1, 1, (size_t)N);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_sum status");
    ASSERT_EQ_FLT(result, 55.0f, 1e-4f, "sum(1..10)=55");

    /* Max of [3,1,4,1,5,9,2,6] = 9 */
    float xm[8] = {3, 1, 4, 1, 5, 9, 2, 6};
    float res_max = 0.0f;
    st = fb_reduction_unified(FB_REDUCE_MAX, FB_PREC_FP32, xm, 8, &res_max, -1, 1, 8);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_max status");
    ASSERT_EQ_FLT(res_max, 9.0f, 1e-4f, "max=9");

    /* Double sum */
    double xd[5] = {10, 20, 30, 40, 50};
    double r_d = 0.0;
    st = fb_reduction_unified(FB_REDUCE_SUM, FB_PREC_FP64, xd, 5, &r_d, -1, 1, 5);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "double reduce_sum status");
    ASSERT_EQ_DBL(r_d, 150.0, 1e-12, "dbl sum=150");

    /* Full FP64: previously missing norminf/all_reduce variants */
    {
        double xn[4] = {-3.0, 5.0, -4.0, 2.0};
        double r = 0.0;
        st = fb_reduction_unified(FB_REDUCE_NORMINF, FB_PREC_FP64, xn, 4, &r, -1, 1, 4);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "double reduce_norminf status");
        ASSERT_EQ_DBL(r, 5.0, 1e-12, "dbl norminf=5");

        st = fb_reduction_unified(FB_REDUCE_ALL_REDUCE, FB_PREC_FP64, xn, 4, &r, -1, 1, 4);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "double all_reduce status");
        ASSERT_EQ_DBL(r, 0.0, 1e-12, "dbl all_reduce=sum");
    }

    /* Axis-wise reductions for new/incorrectly-handled operations */
    {
        float xf[6] = {1.0f, -2.0f, 3.0f, 4.0f, 0.0f, -6.0f};
        float axis0_sumsq[3] = {17.0f, 4.0f, 45.0f};
        float axis0_norm1[3] = {5.0f, 2.0f, 9.0f};
        float axis0_norm2[3] = {4.1231055f, 2.0f, 6.7082038f};
        float axis0_norminf[3] = {4.0f, 2.0f, 6.0f};
        float axis0_var[3] = {2.25f, 1.0f, 20.25f};
        float axis0_std[3] = {1.5f, 1.0f, 4.5f};
        float axis0_allreduce[3] = {5.0f, -2.0f, -3.0f};
        float axis1_sumsq[2] = {14.0f, 52.0f};
        float axis1_norm1[2] = {6.0f, 10.0f};
        float axis1_norm2[2] = {3.7416575f, 7.2111025f};
        float axis1_norminf[2] = {3.0f, 6.0f};
        float axis1_var[2] = {4.2222223f, 16.888889f};
        float axis1_std[2] = {2.0548048f, 4.1096096f};
        float axis1_allreduce[2] = {2.0f, -2.0f};

        check_axis_reduce_f(FB_REDUCE_SUMSQ, xf, 2, 3, 0, axis0_sumsq, 1e-4f, "fp32 axis0 sumsq");
        check_axis_reduce_f(FB_REDUCE_NORM1, xf, 2, 3, 0, axis0_norm1, 1e-4f, "fp32 axis0 norm1");
        check_axis_reduce_f(FB_REDUCE_NORM2, xf, 2, 3, 0, axis0_norm2, 1e-4f, "fp32 axis0 norm2");
        check_axis_reduce_f(FB_REDUCE_NORMINF, xf, 2, 3, 0, axis0_norminf, 1e-4f, "fp32 axis0 norminf");
        check_axis_reduce_f(FB_REDUCE_VAR, xf, 2, 3, 0, axis0_var, 1e-4f, "fp32 axis0 var");
        check_axis_reduce_f(FB_REDUCE_STD, xf, 2, 3, 0, axis0_std, 1e-4f, "fp32 axis0 std");
        check_axis_reduce_f(FB_REDUCE_ALL_REDUCE, xf, 2, 3, 0, axis0_allreduce, 1e-4f, "fp32 axis0 all_reduce");

        check_axis_reduce_f(FB_REDUCE_SUMSQ, xf, 2, 3, 1, axis1_sumsq, 1e-4f, "fp32 axis1 sumsq");
        check_axis_reduce_f(FB_REDUCE_NORM1, xf, 2, 3, 1, axis1_norm1, 1e-4f, "fp32 axis1 norm1");
        check_axis_reduce_f(FB_REDUCE_NORM2, xf, 2, 3, 1, axis1_norm2, 1e-4f, "fp32 axis1 norm2");
        check_axis_reduce_f(FB_REDUCE_NORMINF, xf, 2, 3, 1, axis1_norminf, 1e-4f, "fp32 axis1 norminf");
        check_axis_reduce_f(FB_REDUCE_VAR, xf, 2, 3, 1, axis1_var, 1e-4f, "fp32 axis1 var");
        check_axis_reduce_f(FB_REDUCE_STD, xf, 2, 3, 1, axis1_std, 1e-4f, "fp32 axis1 std");
        check_axis_reduce_f(FB_REDUCE_ALL_REDUCE, xf, 2, 3, 1, axis1_allreduce, 1e-4f, "fp32 axis1 all_reduce");
    }

    {
        double xd_axis[6] = {1.0, -2.0, 3.0, 4.0, 0.0, -6.0};
        double axis0_sumsq[3] = {17.0, 4.0, 45.0};
        double axis0_norm1[3] = {5.0, 2.0, 9.0};
        double axis0_norm2[3] = {4.123105625617661, 2.0, 6.708203932499369};
        double axis0_norminf[3] = {4.0, 2.0, 6.0};
        double axis0_var[3] = {2.25, 1.0, 20.25};
        double axis0_std[3] = {1.5, 1.0, 4.5};
        double axis0_allreduce[3] = {5.0, -2.0, -3.0};
        double axis1_sumsq[2] = {14.0, 52.0};
        double axis1_norm1[2] = {6.0, 10.0};
        double axis1_norm2[2] = {3.7416573867739413, 7.211102550927978};
        double axis1_norminf[2] = {3.0, 6.0};
        double axis1_var[2] = {4.222222222222222, 16.88888888888889};
        double axis1_std[2] = {2.0548046676563256, 4.109609335312651};
        double axis1_allreduce[2] = {2.0, -2.0};

        check_axis_reduce_d(FB_REDUCE_SUMSQ, xd_axis, 2, 3, 0, axis0_sumsq, 1e-12, "fp64 axis0 sumsq");
        check_axis_reduce_d(FB_REDUCE_NORM1, xd_axis, 2, 3, 0, axis0_norm1, 1e-12, "fp64 axis0 norm1");
        check_axis_reduce_d(FB_REDUCE_NORM2, xd_axis, 2, 3, 0, axis0_norm2, 1e-12, "fp64 axis0 norm2");
        check_axis_reduce_d(FB_REDUCE_NORMINF, xd_axis, 2, 3, 0, axis0_norminf, 1e-12, "fp64 axis0 norminf");
        check_axis_reduce_d(FB_REDUCE_VAR, xd_axis, 2, 3, 0, axis0_var, 1e-12, "fp64 axis0 var");
        check_axis_reduce_d(FB_REDUCE_STD, xd_axis, 2, 3, 0, axis0_std, 1e-12, "fp64 axis0 std");
        check_axis_reduce_d(FB_REDUCE_ALL_REDUCE, xd_axis, 2, 3, 0, axis0_allreduce, 1e-12, "fp64 axis0 all_reduce");

        check_axis_reduce_d(FB_REDUCE_SUMSQ, xd_axis, 2, 3, 1, axis1_sumsq, 1e-12, "fp64 axis1 sumsq");
        check_axis_reduce_d(FB_REDUCE_NORM1, xd_axis, 2, 3, 1, axis1_norm1, 1e-12, "fp64 axis1 norm1");
        check_axis_reduce_d(FB_REDUCE_NORM2, xd_axis, 2, 3, 1, axis1_norm2, 1e-12, "fp64 axis1 norm2");
        check_axis_reduce_d(FB_REDUCE_NORMINF, xd_axis, 2, 3, 1, axis1_norminf, 1e-12, "fp64 axis1 norminf");
        check_axis_reduce_d(FB_REDUCE_VAR, xd_axis, 2, 3, 1, axis1_var, 1e-12, "fp64 axis1 var");
        check_axis_reduce_d(FB_REDUCE_STD, xd_axis, 2, 3, 1, axis1_std, 1e-12, "fp64 axis1 std");
        check_axis_reduce_d(FB_REDUCE_ALL_REDUCE, xd_axis, 2, 3, 1, axis1_allreduce, 1e-12, "fp64 axis1 all_reduce");
    }

    /* Edge case: constant row should have zero variance and std */
    {
        float xc[6] = {7.0f, 7.0f, 7.0f, 1.0f, 2.0f, 3.0f};
        float expect_var[2] = {0.0f, 0.6666667f};
        float expect_std[2] = {0.0f, 0.8164966f};
        check_axis_reduce_f(FB_REDUCE_VAR, xc, 2, 3, 1, expect_var, 1e-4f, "fp32 constant-row var");
        check_axis_reduce_f(FB_REDUCE_STD, xc, 2, 3, 1, expect_std, 1e-4f, "fp32 constant-row std");
    }

    /* Invalid axis should fail */
    {
        float xi[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float out = 0.0f;
        st = fb_reduction_unified(FB_REDUCE_SUM, FB_PREC_FP32, xi, 4, &out, 2, 2, 2);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "invalid axis status");
    }

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
