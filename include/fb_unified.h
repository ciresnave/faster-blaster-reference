/**
 * fb_unified.h — Unified Linear Algebra Operations
 *
 * Single implementation covering 82+ GEMM variants, 30+ normalization
 * variants, and 24+ reduction variants through enum-driven dispatch.
 * BLAS section aliases (sgemm, cblas_sgemm_batch_strided, etc.) map here.
 */
#ifndef FB_UNIFIED_H
#define FB_UNIFIED_H

#include "fbr_export.h"

#include "blas_c23.h"
#include "fb_rng.h" /* reuse fb_status_t */
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * Enumerations
 * ------------------------------------------------------------------------- */

typedef enum {
    FB_PREC_FP64,
    FB_PREC_FP32,
    FB_PREC_C64,
    FB_PREC_C32,
    FB_PREC_BF16,
    FB_PREC_FP16,
    FB_PREC_FP8_E4M3,
    FB_PREC_FP8_E5M2,
    FB_PREC_INT8,
    FB_PREC_INT4,
    FB_PREC_COUNT
} fb_precision_t;

typedef enum {
    FB_BATCH_SINGLE, /**< Single matrix operation */
    FB_BATCH_ARRAY,  /**< Array of pointers (non-contiguous) */
    FB_BATCH_STRIDED /**< Fixed stride (contiguous) */
} fb_batch_mode_t;

typedef enum {
    FB_FUSION_NONE,
    FB_FUSION_RELU,
    FB_FUSION_GELU,
    FB_FUSION_SILU,
    FB_FUSION_SWISH, /**< Same as SILU */
    FB_FUSION_MISH,
    FB_FUSION_TANH,
    FB_FUSION_SIGMOID,
    FB_FUSION_BIAS,
    FB_FUSION_RESIDUAL,
    FB_FUSION_LAYERNORM
} fb_fusion_t;

typedef enum { FB_LAYOUT_ROW_MAJOR, FB_LAYOUT_COL_MAJOR } fb_layout_t;

typedef enum { FB_TRANS_NO, FB_TRANS_YES, FB_TRANS_CONJ } fb_transpose_t;

/** Optional fusion parameters struct */
typedef struct {
    const void *bias;     /**< Bias vector, length = n */
    const void *residual; /**< Residual matrix, same shape as C */
    float eps;            /**< LayerNorm epsilon */
    const void *gamma;    /**< LayerNorm scale */
    const void *beta_ln;  /**< LayerNorm shift */
} fb_fusion_params_t;

/* -------------------------------------------------------------------------
 * Normalization type enumeration
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_NORM_BATCH,    /**< Batch normalization */
    FB_NORM_LAYER,    /**< Layer normalization */
    FB_NORM_INSTANCE, /**< Instance normalization */
    FB_NORM_GROUP,    /**< Group normalization */
    FB_NORM_RMS,      /**< RMS normalization */
    FB_NORM_L1,       /**< L1 normalization */
    FB_NORM_L2,       /**< L2 normalization */
    FB_NORM_MAX,      /**< Max normalization */
    FB_NORM_MINMAX,   /**< Min-max normalization */
    FB_NORM_ZSCORE    /**< Z-score / standardization */
} fb_norm_type_t;

/* -------------------------------------------------------------------------
 * Reduction operation enumeration
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_REDUCE_SUM,
    FB_REDUCE_MEAN,
    FB_REDUCE_MIN,
    FB_REDUCE_MAX,
    FB_REDUCE_PROD,
    FB_REDUCE_SUMSQ,     /**< Sum of squares */
    FB_REDUCE_NORM1,     /**< L1 norm */
    FB_REDUCE_NORM2,     /**< L2 norm (Frobenius for matrices) */
    FB_REDUCE_NORMINF,   /**< Linf norm */
    FB_REDUCE_VAR,       /**< Variance */
    FB_REDUCE_STD,       /**< Standard deviation */
    FB_REDUCE_ALL_REDUCE /**< Collective AllReduce (single-node reference) */
} fb_reduce_op_t;

/* -------------------------------------------------------------------------
 * Operation 1: Unified GEMM (3 precisions + batching + fusion)
 * ------------------------------------------------------------------------- */

/**
 * fb_gemm_unified — single entry-point for all GEMM variants.
 *
 * Internally dispatches to the appropriate sgemm_/dgemm_ etc.
 * Unsupported combinations (e.g. FP8, INT4) return FB_STATUS_NOT_SUPPORTED
 * in this reference implementation.
 *
 * @param precision   Data type
 * @param batch_mode  SINGLE / ARRAY / STRIDED
 * @param batch_count Number of GEMMs (1 for SINGLE)
 * @param fusion      Primary post-op (activation)
 * @param fusion2     Secondary post-op (bias / residual / layernorm)
 * @param layout      ROW_MAJOR or COL_MAJOR
 * @param trans_a     Transpose A
 * @param trans_b     Transpose B
 * @param m,n,k       Dimensions
 * @param alpha       Scaling factor (pointer, type per precision)
 * @param a_data      A matrix data (or array of pointers for ARRAY mode)
 * @param lda         Leading dimension of A (stride for STRIDED mode)
 * @param stride_a    Matrix stride (STRIDED mode only)
 * @param b_data,ldb,stride_b  B matrix
 * @param beta        Scaling factor for C
 * @param c_data,ldc,stride_c  C matrix (output)
 * @param fparams     Optional fused operation parameters (may be NULL)
 */
FBR_EXPORT fb_status_t fb_gemm_unified(fb_precision_t precision, fb_batch_mode_t batch_mode, size_t batch_count,
                            fb_fusion_t fusion, fb_fusion_t fusion2, fb_layout_t layout, fb_transpose_t trans_a,
                            fb_transpose_t trans_b, size_t m, size_t n, size_t k, const void *alpha, const void *a_data,
                            size_t lda, size_t stride_a, const void *b_data, size_t ldb, size_t stride_b,
                            const void *beta, void *c_data, size_t ldc, size_t stride_c,
                            const fb_fusion_params_t *fparams);

/* -------------------------------------------------------------------------
 * Operation 2: Unified Normalization
 * ------------------------------------------------------------------------- */

/**
 * fb_norm_unified — single entry-point for all normalization variants.
 *
 * @param norm_type   Type of normalization
 * @param precision   Data type
 * @param input       Input tensor (flat row-major)
 * @param output      Output tensor (same shape as input, may alias input)
 * @param rows        Number of rows (batch × spatial dims)
 * @param cols        Number of columns (feature / channel dimension)
 * @param num_groups  Groups for GROUP normalization (ignored otherwise)
 * @param eps         Small value added to variance denominator
 * @param gamma       Optional scale parameter (length cols), may be NULL
 * @param beta_p      Optional bias parameter (length cols), may be NULL
 * @param mean_out    Optional output for computed mean (may be NULL)
 *                    Uses accumulation precision: float for FP32/BF16/FP16,
 *                    double for FP64. Populated for BATCH (cols entries),
 *                    LAYER (rows), INSTANCE (rows * cols), GROUP
 *                    (rows * num_groups), and ZSCORE (1).
 * @param var_out     Optional output for computed variance (same layout as
 *                    mean_out). RMS/L1/L2/MAX/MINMAX do not populate either
 *                    stats buffer in this reference implementation.
 */
FBR_EXPORT fb_status_t fb_norm_unified(fb_norm_type_t norm_type, fb_precision_t precision, const void *input, void *output,
                            size_t rows, size_t cols, size_t num_groups, float eps, const void *gamma,
                            const void *beta_p, void *mean_out, void *var_out);

/* -------------------------------------------------------------------------
 * Operation 3: Unified Reduction
 * ------------------------------------------------------------------------- */

/**
 * fb_reduction_unified — single entry-point for all reduction variants.
 *
 * @param op          Reduction operation
 * @param precision   Data type
 * @param input       Input array
 * @param n           Number of elements
 * @param result      Output scalar (or array for per-row/per-col reductions)
 * @param axis        Reduction axis: -1 = full array, 0 = rows, 1 = cols
 * @param rows        Number of rows (for matrix reductions)
 * @param cols        Number of columns (for matrix reductions)
 */
FBR_EXPORT fb_status_t fb_reduction_unified(fb_reduce_op_t op, fb_precision_t precision, const void *input, size_t n, void *result,
                                 int axis, size_t rows, size_t cols);

#ifdef __cplusplus
}
#endif

#endif /* FB_UNIFIED_H */
