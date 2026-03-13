/**
 * fb_tensor.h — Tensor Operations (Section 10)
 *
 * Reference implementations for multi-dimensional tensor contractions,
 * permutations, element-wise operations, and reshaping.  These correspond
 * to the hipTensor / cuTENSOR API surface but run sequentially on the CPU
 * without any accelerator dependency.
 *
 * "Mode" arrays use the Einstein / numpy convention: mode[i] gives the
 * index-label (integer) attached to the i-th dimension.
 */
#ifndef FB_TENSOR_H
#define FB_TENSOR_H

#include "fbr_export.h"

#include <stddef.h>
#include <stdint.h>

#include "fb_rng.h" /* fb_status_t */

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * 10.1 Core Tensor Contractions
 * ========================================================================= */

/**
 * fb_tensor_contract — general Einstein-notation contraction.
 *
 * Computes  C = alpha * (A contracted over shared modes with B) + beta * C.
 * @param ndim_A   number of dimensions of A
 * @param shape_A  shape array for A (length ndim_A)
 * @param A        data pointer for A (float)
 * @param ndim_B   number of dimensions of B
 * @param shape_B  shape array for B
 * @param B        data pointer for B
 * @param ndim_C   number of dimensions of C
 * @param shape_C  shape array for C
 * @param C        data pointer for C (in/out)
 * @param alpha    scaling factor for A*B
 * @param beta     scaling factor for C
 * @param modes_A  mode labels for A dimensions (length ndim_A)
 * @param modes_B  mode labels for B dimensions (length ndim_B)
 * @param modes_C  mode labels for C dimensions (length ndim_C)
 */
FBR_EXPORT fb_status_t fb_tensor_contract(
    int ndim_A, const int *shape_A, const float *A,
    int ndim_B, const int *shape_B, const float *B,
    int ndim_C, const int *shape_C, float *C,
    float alpha, float beta,
    const int *modes_A, const int *modes_B, const int *modes_C);

/** Double-precision variant */
FBR_EXPORT fb_status_t fb_tensor_contract_d(
    int ndim_A, const int *shape_A, const double *A,
    int ndim_B, const int *shape_B, const double *B,
    int ndim_C, const int *shape_C, double *C,
    double alpha, double beta,
    const int *modes_A, const int *modes_B, const int *modes_C);

/**
 * fb_tensor_gemm — 2-D matrix contraction (special case of fb_tensor_contract).
 * C = alpha*A*B + beta*C  (all row-major, M×K, K×N → M×N)
 */
FBR_EXPORT fb_status_t fb_tensor_gemm(int M, int K, int N,
                            float alpha, const float *A, const float *B,
                            float beta, float *C);
FBR_EXPORT fb_status_t fb_tensor_gemm_d(int M, int K, int N,
                              double alpha, const double *A, const double *B,
                              double beta, double *C);

/**
 * fb_tensor_ttm — tensor-times-matrix mode product.
 * C = alpha * (A ×_mode M) + beta * C
 * @param ndim   number of dimensions of A (and C)
 * @param shape  shape of A; C has the same shape except shape[mode] = cols_M
 * @param A      source tensor
 * @param M      matrix to apply (rows = shape[mode], cols = new_dim)
 * @param mode   which dimension to contract
 * @param new_dim number of columns in M (output size in that mode)
 * @param C      output tensor
 */
FBR_EXPORT fb_status_t fb_tensor_ttm(int ndim, const int *shape,
                           float alpha, const float *A,
                           const float *M, int mode, int new_dim,
                           float beta, float *C);
FBR_EXPORT fb_status_t fb_tensor_ttm_d(int ndim, const int *shape,
                              double alpha, const double *A,
                              const double *M, int mode, int new_dim,
                              double beta, double *C);

/**
 * fb_tensor_ttv — tensor-times-vector mode product.
 * C = alpha * (A contracted along mode with v) + beta * C
 * Result C has one fewer dimension than A.
 */
FBR_EXPORT fb_status_t fb_tensor_ttv(int ndim, const int *shape,
                           float alpha, const float *A,
                           const float *v, int mode,
                           float beta, float *C);
FBR_EXPORT fb_status_t fb_tensor_ttv_d(int ndim, const int *shape,
                              double alpha, const double *A,
                              const double *v, int mode,
                              double beta, double *C);

/**
 * fb_tensor_mttkrp — Matricized Tensor Times Khatri-Rao Product.
 * output = A_(mode) * (matrices[N-1] khatri_rao ... khatri_rao matrices[0])
 * where A_(mode) is the mode-n unfolding of A.
 * @param ndim    number of dimensions of A
 * @param shape   shape of A
 * @param A       source tensor
 * @param matrices array of factor matrices (ndim pointers); matrices[mode] is skipped
 * @param rank    number of columns in each factor matrix
 * @param mode    target mode (output matrix rows = shape[mode], cols = rank)
 * @param output  output matrix (shape[mode] × rank)
 */
FBR_EXPORT fb_status_t fb_tensor_mttkrp(int ndim, const int *shape,
                              const float *A,
                              const float *const *matrices,
                              int rank, int mode,
                              float *output);

/**
 * fb_tensor_hadamard — element-wise multiplication.
 * C = alpha*A ⊙ B + beta*C   (all tensors same shape)
 */
FBR_EXPORT fb_status_t fb_tensor_hadamard(int ndim, const int *shape,
                                float alpha, const float *A, const float *B,
                                float beta, float *C);
FBR_EXPORT fb_status_t fb_tensor_hadamard_d(int ndim, const int *shape,
                                  double alpha, const double *A, const double *B,
                                  double beta, double *C);

/* =========================================================================
 * 10.2 Tensor Permutation (transpose)
 * ========================================================================= */

/**
 * fb_tensor_permute — rearrange axes of a tensor.
 * output[perm[0], perm[1], ...] = input[0, 1, ...]
 * @param ndim   number of dimensions
 * @param shape  shape of input tensor
 * @param input  source data
 * @param perm   permutation array (length ndim); perm[i] = source axis for output axis i
 * @param output destination buffer (same total elements, reordered shape)
 */
FBR_EXPORT fb_status_t fb_tensor_permute(int ndim, const int *shape,
                               const float *input, const int *perm,
                               float *output);
FBR_EXPORT fb_status_t fb_tensor_permute_d(int ndim, const int *shape,
                                 const double *input, const int *perm,
                                 double *output);

/**
 * fb_tensor_transpose — swap two dimensions dim1 and dim2.
 */
FBR_EXPORT fb_status_t fb_tensor_transpose(int ndim, const int *shape,
                                 const float *input, int dim1, int dim2,
                                 float *output);
FBR_EXPORT fb_status_t fb_tensor_transpose_d(int ndim, const int *shape,
                                   const double *input, int dim1, int dim2,
                                   double *output);

/* =========================================================================
 * 10.3 Tensor Reductions (aliases to fb_reduce_unified in the dispatcher)
 * ========================================================================= */

/**
 * fb_tensor_reduce_sum — sum elements along specified axes.
 * @param ndim     number of dimensions of input
 * @param shape    shape of input
 * @param input    source data
 * @param n_axes   number of axes to reduce over (0 = reduce all → scalar)
 * @param axes     axis indices to reduce (length n_axes)
 * @param output   result buffer (shape with reduced axes removed / set to 1)
 */
FBR_EXPORT fb_status_t fb_tensor_reduce_sum(int ndim, const int *shape,
                                  const float *input,
                                  int n_axes, const int *axes,
                                  float *output);
FBR_EXPORT fb_status_t fb_tensor_reduce_sum_d(int ndim, const int *shape,
                                    const double *input,
                                    int n_axes, const int *axes,
                                    double *output);

/** fb_tensor_reduce_max — per-axis maximum */
FBR_EXPORT fb_status_t fb_tensor_reduce_max(int ndim, const int *shape,
                                  const float *input,
                                  int n_axes, const int *axes,
                                  float *output);

/** fb_tensor_reduce_min — per-axis minimum */
FBR_EXPORT fb_status_t fb_tensor_reduce_min(int ndim, const int *shape,
                                  const float *input,
                                  int n_axes, const int *axes,
                                  float *output);

/** fb_tensor_reduce_norm — per-axis L2 norm */
FBR_EXPORT fb_status_t fb_tensor_reduce_norm(int ndim, const int *shape,
                                   const float *input,
                                   int n_axes, const int *axes,
                                   float *output);

/* =========================================================================
 * 10.4 Element-wise Operations
 * ========================================================================= */

/** fb_tensor_scale — A ← alpha * A  (in-place) */
FBR_EXPORT fb_status_t fb_tensor_scale(int ndim, const int *shape, float alpha, float *A);
FBR_EXPORT fb_status_t fb_tensor_scale_d(int ndim, const int *shape, double alpha, double *A);

/** fb_tensor_add — C = alpha*A + beta*B */
FBR_EXPORT fb_status_t fb_tensor_add(int ndim, const int *shape,
                           float alpha, const float *A,
                           float beta,  const float *B,
                           float *C);
FBR_EXPORT fb_status_t fb_tensor_add_d(int ndim, const int *shape,
                              double alpha, const double *A,
                              double beta,  const double *B,
                              double *C);

/** fb_tensor_copy — deep copy src → dst (total_elements inferred from shape) */
FBR_EXPORT fb_status_t fb_tensor_copy(int ndim, const int *shape,
                            const float *src, float *dst);
FBR_EXPORT fb_status_t fb_tensor_copy_d(int ndim, const int *shape,
                               const double *src, double *dst);

/* =========================================================================
 * 10.5 Reshaping / View
 * ========================================================================= */

/**
 * fb_tensor_reshape — change shape while preserving total element count.
 * Data is physically copied with new logical shape.
 * @param total   total number of elements
 * @param src     source buffer
 * @param dst     destination buffer  (may equal src for in-place if ndim_out
 *                differs only in shape interpretation)
 * Returns FB_STATUS_INVALID_ARG if product(new_shape) != total.
 */
FBR_EXPORT fb_status_t fb_tensor_reshape(size_t total, const float *src, float *dst,
                               int ndim_out, const int *new_shape);

/**
 * fb_tensor_view — zero-copy logical reinterpretation (reference: validates shape).
 * In the reference implementation this simply checks compatibility and
 * returns FB_STATUS_SUCCESS — no data movement is performed.
 */
FBR_EXPORT fb_status_t fb_tensor_view(size_t total, int ndim_out, const int *new_shape);

/* =========================================================================
 * Generic convenience aliases (appendix symbols)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_einsum(
    int ndim_A, const int *shape_A, const float *A,
    int ndim_B, const int *shape_B, const float *B,
    int ndim_C, const int *shape_C, float *C,
    const int *modes_A, const int *modes_B, const int *modes_C);

FBR_EXPORT fb_status_t fb_tensor_contract_batched(
    int batch,
    int ndim_A, const int *shape_A, const float *A, size_t stride_A,
    int ndim_B, const int *shape_B, const float *B, size_t stride_B,
    int ndim_C, const int *shape_C, float *C, size_t stride_C,
    const int *modes_A, const int *modes_B, const int *modes_C,
    float alpha, float beta);

FBR_EXPORT fb_status_t fb_tensor_transpose_scale(int ndim, const int *shape,
                                       const float *input, int dim1, int dim2,
                                       float scale, float *output);

FBR_EXPORT fb_status_t fb_einsum_d(
    int ndim_A, const int *shape_A, const double *A,
    int ndim_B, const int *shape_B, const double *B,
    int ndim_C, const int *shape_C, double *C,
    const int *modes_A, const int *modes_B, const int *modes_C);

FBR_EXPORT fb_status_t fb_tensor_contract_batched_d(
    int batch,
    int ndim_A, const int *shape_A, const double *A, size_t stride_A,
    int ndim_B, const int *shape_B, const double *B, size_t stride_B,
    int ndim_C, const int *shape_C, double *C, size_t stride_C,
    const int *modes_A, const int *modes_B, const int *modes_C,
    double alpha, double beta);

FBR_EXPORT fb_status_t fb_tensor_transpose_scale_d(int ndim, const int *shape,
                                         const double *input, int dim1, int dim2,
                                         double scale, double *output);

/* =========================================================================
 * Unified reduce alias (used by tensor reduce wrappers and prim aliases)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_reduce_unified(int ndim, const int *shape,
                               const float *input,
                               int n_axes, const int *axes,
                               int reduce_op,   /* fb_reduce_op_t */
                               float *output);

/* =========================================================================
 * Phase 8.4: CP and Tucker Tensor Decompositions
 * ========================================================================= */

/**
 * CP (CANDECOMP/PARAFAC) decomposition — float, 3-D tensor
 * T ≈ sum_{r=1}^R  factors[0][:,r] ⊗ factors[1][:,r] ⊗ factors[2][:,r]
 * Uses alternating least squares (ALS).
 * @param tensor   input I×J×K tensor (row-major)
 * @param shape    {I, J, K}
 * @param rank     number of CP components R
 * @param max_iter maximum ALS iterations
 * @param tol      relative residual convergence threshold (0 = no check)
 * @param factors  preallocated factor matrices: factors[d] has shape[d]*rank floats
 */
FBR_EXPORT fb_status_t fb_tensor_cp_decomp(
    const float *tensor, const int *shape, int rank,
    int max_iter, float tol, float **factors);

/** Double-precision variant of fb_tensor_cp_decomp */
FBR_EXPORT fb_status_t fb_tensor_cp_decomp_d(
    const double *tensor, const int *shape, int rank,
    int max_iter, double tol, double **factors);

/**
 * Tucker decomposition via HOSVD — float, 3-D tensor
 * T ≈ core ×1 factors[0] ×2 factors[1] ×3 factors[2]
 * Uses power iteration to find factor matrices.
 * @param tensor   input I×J×K tensor
 * @param shape    {I, J, K}
 * @param ranks    {R1, R2, R3} target Tucker multilinear rank
 * @param core     preallocated R1×R2×R3 core tensor
 * @param factors  preallocated factor matrices: factors[d] has shape[d]*ranks[d] floats
 */
FBR_EXPORT fb_status_t fb_tensor_tucker_decomp(
    const float *tensor, const int *shape, const int *ranks,
    float *core, float **factors);

/** Double-precision variant of fb_tensor_tucker_decomp */
FBR_EXPORT fb_status_t fb_tensor_tucker_decomp_d(
    const double *tensor, const int *shape, const int *ranks,
    double *core, double **factors);

#ifdef __cplusplus
}
#endif

#endif /* FB_TENSOR_H */
