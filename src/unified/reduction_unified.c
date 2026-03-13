/*
 * reduction_unified.c — fb_reduction_unified() reference implementation
 *
 * Supports sum, mean, min, max, prod, sumsq, norm1, norm2, norminf,
 * var, std, all_reduce (treated same as reduce over whole tensor).
 * axis=-1: full reduction.  axis=0: per-column.  axis=1: per-row.
 */
#include "fb_unified.h"
#include "prec_convert.h"  /* BF16/FP16 ↔ FP32 helpers */
#include <float.h>

FBR_EXPORT fb_status_t fb_reduction_unified(fb_reduce_op_t op, fb_precision_t precision, const void *input, size_t n, void *result,
                                 int axis, size_t rows, size_t cols) {
    const void *x = input;
    void *y = result;
    int irows = (int)rows;
    int icols = (int)cols;

    if (!x || !y)
        return FB_STATUS_INVALID_ARG;

    /* BF16/FP16: expand to FP32, run FP32 path, compress scalar/vector output back */
    if (precision == FB_PREC_BF16 || precision == FB_PREC_FP16) {
        int ntotal = (int)n;
        int is_bf16 = (precision == FB_PREC_BF16);
        float *in_f = is_bf16 ? expand_bf16(x, ntotal) : expand_fp16(x, ntotal);
        int out_n = (axis == -1) ? 1 : (axis == 0) ? icols : irows;
        float *out_f = (float *)malloc((size_t)out_n * sizeof(float));
        if (!in_f || !out_f) { free(in_f); free(out_f); return FB_STATUS_ALLOC_FAILED; }
        fb_status_t st = fb_reduction_unified(op, FB_PREC_FP32, in_f, n, out_f, axis, rows, cols);
        if (st == FB_STATUS_SUCCESS) {
            if (is_bf16) compress_bf16(out_f, y, out_n);
            else         compress_fp16(out_f, y, out_n);
        }
        free(in_f); free(out_f);
        return st;
    }

    if (precision != FB_PREC_FP32 && precision != FB_PREC_FP64)
        return FB_STATUS_NOT_SUPPORTED;

    int total = (int)n;

    /* ------------------------------------------------------------------ */
    /* Helper lambdas (function macros) for FP32 and FP64                  */
    /* ------------------------------------------------------------------ */
#define REDUCE_FULL_S(INIT, OP_BODY, FINAL)                                                                            \
    do {                                                                                                               \
        const float *p = (const float *)x;                                                                             \
        float *q = (float *)y;                                                                                         \
        double acc = (INIT);                                                                                           \
        for (int i = 0; i < total; ++i)                                                                                \
            OP_BODY;                                                                                                   \
        *q = (float)(FINAL);                                                                                           \
    } while (0)

#define REDUCE_FULL_D(INIT, OP_BODY, FINAL)                                                                            \
    do {                                                                                                               \
        const double *p = (const double *)x;                                                                           \
        double *q = (double *)y;                                                                                       \
        double acc = (INIT);                                                                                           \
        for (int i = 0; i < total; ++i)                                                                                \
            OP_BODY;                                                                                                   \
        *q = (FINAL);                                                                                                  \
    } while (0)

    if (axis == -1) {
        /* Full reduction → scalar */
        if (precision == FB_PREC_FP32) {
            switch (op) {
            case FB_REDUCE_SUM:
                REDUCE_FULL_S(0.0, acc += p[i], acc);
                break;
            case FB_REDUCE_MEAN:
                REDUCE_FULL_S(0.0, acc += p[i], acc / total);
                break;
            case FB_REDUCE_MIN: {
                const float *p = (const float *)x;
                float *q = (float *)y;
                float mn = p[0];
                for (int i = 1; i < total; ++i)
                    if (p[i] < mn)
                        mn = p[i];
                *q = mn;
            } break;
            case FB_REDUCE_MAX: {
                const float *p = (const float *)x;
                float *q = (float *)y;
                float mx = p[0];
                for (int i = 1; i < total; ++i)
                    if (p[i] > mx)
                        mx = p[i];
                *q = mx;
            } break;
            case FB_REDUCE_PROD:
                REDUCE_FULL_S(1.0, acc *= p[i], acc);
                break;
            case FB_REDUCE_SUMSQ:
                REDUCE_FULL_S(0.0, acc += (double)p[i] * p[i], acc);
                break;
            case FB_REDUCE_NORM1:
                REDUCE_FULL_S(0.0, acc += fabs(p[i]), acc);
                break;
            case FB_REDUCE_NORM2:
                REDUCE_FULL_S(0.0, acc += (double)p[i] * p[i], sqrt(acc));
                break;
            case FB_REDUCE_NORMINF: {
                const float *p = (const float *)x;
                float *q = (float *)y;
                float mx = 0.0f;
                for (int i = 0; i < total; ++i)
                    if (fabsf(p[i]) > mx)
                        mx = fabsf(p[i]);
                *q = mx;
            } break;
            case FB_REDUCE_VAR: {
                const float *p = (const float *)x;
                float *q = (float *)y;
                double s = 0.0, s2 = 0.0;
                for (int i = 0; i < total; ++i) {
                    s += p[i];
                    s2 += (double)p[i] * p[i];
                }
                double mu = s / total;
                *q = (float)(s2 / total - mu * mu);
            } break;
            case FB_REDUCE_STD: {
                const float *p = (const float *)x;
                float *q = (float *)y;
                double s = 0.0, s2 = 0.0;
                for (int i = 0; i < total; ++i) {
                    s += p[i];
                    s2 += (double)p[i] * p[i];
                }
                double mu = s / total;
                *q = (float)sqrt(s2 / total - mu * mu);
            } break;
            case FB_REDUCE_ALL_REDUCE:
                REDUCE_FULL_S(0.0, acc += p[i], acc);
                break;
            default:
                return FB_STATUS_NOT_SUPPORTED;
            }
            return FB_STATUS_SUCCESS;
        }

        /* FP64 */
        switch (op) {
        case FB_REDUCE_SUM:
            REDUCE_FULL_D(0.0, acc += p[i], acc);
            break;
        case FB_REDUCE_MEAN:
            REDUCE_FULL_D(0.0, acc += p[i], acc / total);
            break;
        case FB_REDUCE_MIN: {
            const double *p = (const double *)x;
            double *q = (double *)y;
            double mn = p[0];
            for (int i = 1; i < total; ++i)
                if (p[i] < mn)
                    mn = p[i];
            *q = mn;
        } break;
        case FB_REDUCE_MAX: {
            const double *p = (const double *)x;
            double *q = (double *)y;
            double mx = p[0];
            for (int i = 1; i < total; ++i)
                if (p[i] > mx)
                    mx = p[i];
            *q = mx;
        } break;
        case FB_REDUCE_PROD:
            REDUCE_FULL_D(1.0, acc *= p[i], acc);
            break;
        case FB_REDUCE_SUMSQ:
            REDUCE_FULL_D(0.0, acc += p[i] * p[i], acc);
            break;
        case FB_REDUCE_NORM2:
            REDUCE_FULL_D(0.0, acc += p[i] * p[i], sqrt(acc));
            break;
        case FB_REDUCE_NORM1:
            REDUCE_FULL_D(0.0, acc += fabs(p[i]), acc);
            break;
        case FB_REDUCE_VAR: {
            const double *p = (const double *)x;
            double *q = (double *)y;
            double s = 0.0, s2 = 0.0;
            for (int i = 0; i < total; ++i) {
                s += p[i];
                s2 += p[i] * p[i];
            }
            double mu = s / total;
            *q = s2 / total - mu * mu;
        } break;
        case FB_REDUCE_STD: {
            const double *p = (const double *)x;
            double *q = (double *)y;
            double s = 0.0, s2 = 0.0;
            for (int i = 0; i < total; ++i) {
                s += p[i];
                s2 += p[i] * p[i];
            }
            double mu = s / total;
            *q = sqrt(s2 / total - mu * mu);
        } break;
        default:
            return FB_STATUS_NOT_SUPPORTED;
        }
        return FB_STATUS_SUCCESS;
    }

    /* ------------------------------------------------------------------ */
    /* Axis 0: reduce over irows → output length icols                       */
    if (axis == 0) {
        if (precision == FB_PREC_FP32) {
            const float *p = (const float *)x;
            float *q = (float *)y;
            for (int c = 0; c < icols; ++c) {
                double acc = (op == FB_REDUCE_PROD) ? 1.0 : 0.0;
                for (int r = 0; r < irows; ++r) {
                    float v = p[r * icols + c];
                    switch (op) {
                    case FB_REDUCE_SUM:
                        acc += v;
                        break;
                    case FB_REDUCE_MEAN:
                        acc += v;
                        break;
                    case FB_REDUCE_MIN:
                        if (r == 0 || v < acc)
                            acc = v;
                        break;
                    case FB_REDUCE_MAX:
                        if (r == 0 || v > acc)
                            acc = v;
                        break;
                    case FB_REDUCE_PROD:
                        acc *= v;
                        break;
                    default:
                        acc += v;
                        break;
                    }
                }
                q[c] = (float)(op == FB_REDUCE_MEAN ? acc / irows : acc);
            }
        } else {
            const double *p = (const double *)x;
            double *q = (double *)y;
            for (int c = 0; c < icols; ++c) {
                double acc = (op == FB_REDUCE_PROD) ? 1.0 : 0.0;
                for (int r = 0; r < irows; ++r) {
                    double v = p[r * icols + c];
                    switch (op) {
                    case FB_REDUCE_SUM:
                        acc += v;
                        break;
                    case FB_REDUCE_MEAN:
                        acc += v;
                        break;
                    case FB_REDUCE_MIN:
                        if (r == 0 || v < acc)
                            acc = v;
                        break;
                    case FB_REDUCE_MAX:
                        if (r == 0 || v > acc)
                            acc = v;
                        break;
                    case FB_REDUCE_PROD:
                        acc *= v;
                        break;
                    default:
                        acc += v;
                        break;
                    }
                }
                q[c] = (op == FB_REDUCE_MEAN ? acc / irows : acc);
            }
        }
        return FB_STATUS_SUCCESS;
    }

    /* ------------------------------------------------------------------ */
    /* Axis 1: reduce over icols → output length irows                       */
    if (axis == 1) {
        if (precision == FB_PREC_FP32) {
            const float *p = (const float *)x;
            float *q = (float *)y;
            for (int r = 0; r < irows; ++r) {
                double acc = (op == FB_REDUCE_PROD) ? 1.0 : 0.0;
                for (int c = 0; c < icols; ++c) {
                    float v = p[r * icols + c];
                    switch (op) {
                    case FB_REDUCE_SUM:
                        acc += v;
                        break;
                    case FB_REDUCE_MEAN:
                        acc += v;
                        break;
                    case FB_REDUCE_MIN:
                        if (c == 0 || v < acc)
                            acc = v;
                        break;
                    case FB_REDUCE_MAX:
                        if (c == 0 || v > acc)
                            acc = v;
                        break;
                    case FB_REDUCE_PROD:
                        acc *= v;
                        break;
                    default:
                        acc += v;
                        break;
                    }
                }
                q[r] = (float)(op == FB_REDUCE_MEAN ? acc / icols : acc);
            }
        } else {
            const double *p = (const double *)x;
            double *q = (double *)y;
            for (int r = 0; r < irows; ++r) {
                double acc = (op == FB_REDUCE_PROD) ? 1.0 : 0.0;
                for (int c = 0; c < icols; ++c) {
                    double v = p[r * icols + c];
                    switch (op) {
                    case FB_REDUCE_SUM:
                        acc += v;
                        break;
                    case FB_REDUCE_MEAN:
                        acc += v;
                        break;
                    case FB_REDUCE_MIN:
                        if (c == 0 || v < acc)
                            acc = v;
                        break;
                    case FB_REDUCE_MAX:
                        if (c == 0 || v > acc)
                            acc = v;
                        break;
                    case FB_REDUCE_PROD:
                        acc *= v;
                        break;
                    default:
                        acc += v;
                        break;
                    }
                }
                q[r] = (op == FB_REDUCE_MEAN ? acc / icols : acc);
            }
        }
        return FB_STATUS_SUCCESS;
    }

    return FB_STATUS_INVALID_ARG;
}

#undef REDUCE_FULL_S
#undef REDUCE_FULL_D
