/**
 * fb_fft.h — Fast Fourier Transform (Plan-Based Interface)
 *
 * FFTW-style plan API for portability.  The reference implementation uses
 * a pure-C Cooley-Tukey radix-2 DIT algorithm over powers of two; non-power-
 * of-two sizes are zero-padded internally to the next fast size.
 *
 * Supports: 1D/2D/3D, complex-to-complex (C2C), real-to-complex (R2C),
 *           complex-to-real (C2R), batch, and split (real/imag pointer) modes.
 */
#ifndef FB_FFT_H
#define FB_FFT_H

#include "fbr_export.h"

#include "fb_rng.h" /* fb_status_t */
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * Enumerations
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_FFT_FORWARD = -1, /**< Standard DFT  X[k] = Σ x[n] e^{-2πi·kn/N} */
    FB_FFT_BACKWARD = 1  /**< Inverse DFT (un-normalised)                 */
} fb_fft_direction_t;

typedef enum {
    FB_FFT_ESTIMATE,  /**< Quick plan, no measurement (reference always uses this) */
    FB_FFT_MEASURE,   /**< Select fastest algorithm by measurement             */
    FB_FFT_EXHAUSTIVE /**< Try all algorithms                                  */
} fb_fft_plan_mode_t;

typedef enum {
    FB_FFT_NORMALISE_NONE, /**< Raw output (inverse NOT normalised)           */
    FB_FFT_NORMALISE_FULL, /**< Divide by N on backward transform             */
    FB_FFT_NORMALISE_ORTHO /**< Divide by sqrt(N) on both directions          */
} fb_fft_normalise_t;

/** Opaque FFT plan handle */
typedef struct fb_fft_plan fb_fft_plan_t;

/* -------------------------------------------------------------------------
 * Plan creation — single-precision (float _Complex)
 * ------------------------------------------------------------------------- */

/* 1D plans */
fb_fft_plan_t *fb_ffts_plan_c2c_1d(int n, float _Complex *in, float _Complex *out, fb_fft_direction_t dir,
                                   fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_ffts_plan_r2c_1d(int n, float *in, float _Complex *out, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_ffts_plan_c2r_1d(int n, float _Complex *in, float *out, fb_fft_plan_mode_t mode);

/* 2D plans */
fb_fft_plan_t *fb_ffts_plan_c2c_2d(int ny, int nx, float _Complex *in, float _Complex *out, fb_fft_direction_t dir,
                                   fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_ffts_plan_r2c_2d(int ny, int nx, float *in, float _Complex *out, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_ffts_plan_c2r_2d(int ny, int nx, float _Complex *in, float *out, fb_fft_plan_mode_t mode);

/* 3D plans */
fb_fft_plan_t *fb_ffts_plan_c2c_3d(int nz, int ny, int nx, float _Complex *in, float _Complex *out,
                                   fb_fft_direction_t dir, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_ffts_plan_r2c_3d(int nz, int ny, int nx, float *in, float _Complex *out, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_ffts_plan_c2r_3d(int nz, int ny, int nx, float _Complex *in, float *out, fb_fft_plan_mode_t mode);

/* Batched 1D plan: batch_count transforms of size n, stride between each */
fb_fft_plan_t *fb_ffts_plan_c2c_1d_batch(int n, int batch_count, float _Complex *in, int in_stride, float _Complex *out,
                                         int out_stride, fb_fft_direction_t dir, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_ffts_plan_r2c_1d_batch(int n, int batch_count, float *in, int in_stride, float _Complex *out,
                                         int out_stride, fb_fft_plan_mode_t mode);

/* -------------------------------------------------------------------------
 * Plan creation — double-precision (double _Complex)
 * ------------------------------------------------------------------------- */

/* 1D plans */
fb_fft_plan_t *fb_fft_plan_c2c_1d(int n, double _Complex *in, double _Complex *out, fb_fft_direction_t dir,
                                  fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_fft_plan_r2c_1d(int n, double *in, double _Complex *out, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_fft_plan_c2r_1d(int n, double _Complex *in, double *out, fb_fft_plan_mode_t mode);

/* 2D plans */
fb_fft_plan_t *fb_fft_plan_c2c_2d(int ny, int nx, double _Complex *in, double _Complex *out, fb_fft_direction_t dir,
                                  fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_fft_plan_r2c_2d(int ny, int nx, double *in, double _Complex *out, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_fft_plan_c2r_2d(int ny, int nx, double _Complex *in, double *out, fb_fft_plan_mode_t mode);

/* 3D plans */
fb_fft_plan_t *fb_fft_plan_c2c_3d(int nz, int ny, int nx, double _Complex *in, double _Complex *out,
                                  fb_fft_direction_t dir, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_fft_plan_r2c_3d(int nz, int ny, int nx, double *in, double _Complex *out, fb_fft_plan_mode_t mode);
fb_fft_plan_t *fb_fft_plan_c2r_3d(int nz, int ny, int nx, double _Complex *in, double *out, fb_fft_plan_mode_t mode);

/* Batched 1D plans (double) */
fb_fft_plan_t *fb_fft_plan_c2c_1d_batch(int n, int batch_count, double _Complex *in, int in_stride,
                                        double _Complex *out, int out_stride, fb_fft_direction_t dir,
                                        fb_fft_plan_mode_t mode);

/* -------------------------------------------------------------------------
 * Plan execution
 * ------------------------------------------------------------------------- */

/** Execute plan with the arrays bound at plan-creation time */
FBR_EXPORT fb_status_t fb_fft_execute(fb_fft_plan_t *plan);

/** Execute plan but override input/output arrays */
FBR_EXPORT fb_status_t fb_ffts_execute_c2c(fb_fft_plan_t *plan, float _Complex *in, float _Complex *out);
FBR_EXPORT fb_status_t fb_fft_execute_c2c(fb_fft_plan_t *plan, double _Complex *in, double _Complex *out);
FBR_EXPORT fb_status_t fb_ffts_execute_r2c(fb_fft_plan_t *plan, float *in, float _Complex *out);
FBR_EXPORT fb_status_t fb_fft_execute_r2c(fb_fft_plan_t *plan, double *in, double _Complex *out);
FBR_EXPORT fb_status_t fb_ffts_execute_c2r(fb_fft_plan_t *plan, float _Complex *in, float *out);
FBR_EXPORT fb_status_t fb_fft_execute_c2r(fb_fft_plan_t *plan, double _Complex *in, double *out);

/* Set normalisation policy (can be changed between executions) */
FBR_EXPORT fb_status_t fb_fft_set_normalise(fb_fft_plan_t *plan, fb_fft_normalise_t norm);

/* Override per-element strides for non-contiguous batched input/output.
 * Call before fb_fft_execute().  input_stride=0 means contiguous (default). */
FBR_EXPORT fb_status_t fb_fft_set_stride(fb_fft_plan_t *plan, int input_stride, int output_stride);

/* Destroy plan and free work memory */
FBR_EXPORT void fb_fft_plan_destroy(fb_fft_plan_t *plan);

/* -------------------------------------------------------------------------
 * Utility
 * ------------------------------------------------------------------------- */

/** Return the smallest fast size ≥ n (power of 2 for reference impl) */
FBR_EXPORT int fb_fft_next_fast_size(int n);

/**
 * Direct (plan-free) 1D FFT for convenience — allocates/frees work internally.
 * Not suitable for repeated transforms (use plans instead).
 */
FBR_EXPORT fb_status_t fb_ffts_c2c_1d(int n, float _Complex *inout, fb_fft_direction_t dir, fb_fft_normalise_t norm);
FBR_EXPORT fb_status_t fb_fft_c2c_1d(int n, double _Complex *inout, fb_fft_direction_t dir, fb_fft_normalise_t norm);

/**
 * Power-spectrum (magnitude squared) from FFT of real input.
 * output length: n/2+1 (one-sided)
 */
FBR_EXPORT fb_status_t fb_ffts_power_spectrum(int n, const float *x, float *power_out);
FBR_EXPORT fb_status_t fb_fft_power_spectrum(int n, const double *x, double *power_out);

/* -------------------------------------------------------------------------
 * APPENDIX GENERIC ALIASES
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_FFT_TRANSFORM_C2C = 0,
    FB_FFT_TRANSFORM_R2C = 1,
    FB_FFT_TRANSFORM_C2R = 2,
    FB_FFT_TRANSFORM_D2Z = 3,
    FB_FFT_TRANSFORM_Z2D = 4,
    FB_FFT_TRANSFORM_Z2Z = 5
} fb_fft_transform_t;

typedef enum {
    FB_FFT_PRECISION_SINGLE = 0,
    FB_FFT_PRECISION_DOUBLE = 1
} fb_fft_precision_t;

FBR_EXPORT fb_fft_plan_t *fb_fft_create_plan_1d(int n, int transform_type, int precision);
FBR_EXPORT fb_fft_plan_t *fb_fft_create_plan_2d(int ny, int nx, int transform_type, int precision);
FBR_EXPORT fb_fft_plan_t *fb_fft_create_plan_3d(int nz, int ny, int nx, int transform_type, int precision);
FBR_EXPORT fb_fft_plan_t *fb_fft_create_plan_many(int rank, const int *dims, int batch_count, int transform_type, int precision);
FBR_EXPORT fb_fft_plan_t *fb_fft_plan(int n, int transform_type, int precision);

FBR_EXPORT fb_status_t fb_fft_commit(fb_fft_plan_t *plan);
FBR_EXPORT void fb_fft_destroy(fb_fft_plan_t *plan);

FBR_EXPORT fb_status_t fb_fft_estimate_workspace_1d(int n, int precision, size_t *workspace_bytes);
FBR_EXPORT fb_status_t fb_fft_get_workspace_size(fb_fft_plan_t *plan, size_t *workspace_bytes);

FBR_EXPORT fb_status_t fb_fft_execute_forward_c2c(fb_fft_plan_t *plan, const double _Complex *in, double _Complex *out);
FBR_EXPORT fb_status_t fb_fft_execute_backward_c2c(fb_fft_plan_t *plan, const double _Complex *in, double _Complex *out);
FBR_EXPORT fb_status_t fb_fft_execute_forward_r2c(fb_fft_plan_t *plan, const double *in_real, double _Complex *out_complex);
FBR_EXPORT fb_status_t fb_fft_execute_backward_c2r(fb_fft_plan_t *plan, const double _Complex *in_complex, double *out_real);
FBR_EXPORT fb_status_t fb_fft_execute_forward_d2z(fb_fft_plan_t *plan, const double *in_real, double _Complex *out_complex);
FBR_EXPORT fb_status_t fb_fft_execute_backward_z2d(fb_fft_plan_t *plan, const double _Complex *in_complex, double *out_real);
FBR_EXPORT fb_status_t fb_fft_execute_forward_z2z(fb_fft_plan_t *plan, const double _Complex *in, double _Complex *out);
FBR_EXPORT fb_status_t fb_fft_execute_backward_z2z(fb_fft_plan_t *plan, const double _Complex *in, double _Complex *out);
FBR_EXPORT fb_status_t fb_fft_execute_multi_gpu(fb_fft_plan_t *plan);
FBR_EXPORT fb_status_t fb_fft_execute_round_trip_r2c2r(int n, const double *in_real, double *out_real);
FBR_EXPORT fb_status_t fb_fft_execute_round_trip_d2z2d(int n, const double *in_real, double *out_real);

FBR_EXPORT const char *fb_fft_get_backend_name(void);
FBR_EXPORT const char *fb_fft_get_version(void);
FBR_EXPORT int fb_fft_get_max_dimensions(void);
FBR_EXPORT const char *fb_fft_get_supported_transforms(void);
FBR_EXPORT int fb_fft_get_optimal_size(int n);
FBR_EXPORT int fb_fft_is_size_optimal(int n);

FBR_EXPORT void *fb_fft_malloc_distributed(size_t bytes);
FBR_EXPORT void fb_fft_free_distributed(void *ptr);

FBR_EXPORT fb_status_t fb_fft_set_gpus(fb_fft_plan_t *plan, const int *gpu_ids, int num_gpus);
FBR_EXPORT fb_status_t fb_fft_set_load_callback(fb_fft_plan_t *plan, void *callback_fn, void *user_data);
FBR_EXPORT fb_status_t fb_fft_set_store_callback(fb_fft_plan_t *plan, void *callback_fn, void *user_data);
FBR_EXPORT fb_status_t fb_fft_clear_callbacks(fb_fft_plan_t *plan);

FBR_EXPORT fb_status_t fb_fft_set_normalization(fb_fft_plan_t *plan, int norm_mode);
FBR_EXPORT fb_status_t fb_fft_set_parameter(fb_fft_plan_t *plan, const char *key, const void *value);
FBR_EXPORT fb_status_t fb_fft_set_placement(fb_fft_plan_t *plan, int placement_mode);
FBR_EXPORT fb_status_t fb_fft_set_scale(fb_fft_plan_t *plan, double scale);
FBR_EXPORT fb_status_t fb_fft_set_stream(fb_fft_plan_t *plan, void *stream_handle);
FBR_EXPORT fb_status_t fb_fft_wait_stream(fb_fft_plan_t *plan);

/* -------------------------------------------------------------------------
 * Phase 8.3 Extensions
 * ------------------------------------------------------------------------- */

/* Bluestein's algorithm — correct for any length (not just powers of two) */
FBR_EXPORT fb_status_t fb_fft_bluestein_c2c(int n, double _Complex *inout, fb_fft_direction_t dir, fb_fft_normalise_t norm);
FBR_EXPORT fb_status_t fb_ffts_bluestein_c2c(int n, float _Complex *inout, fb_fft_direction_t dir, fb_fft_normalise_t norm);
FBR_EXPORT fb_status_t fb_fft_bluestein_r2c(int n, const double *in, double _Complex *out);
FBR_EXPORT fb_status_t fb_ffts_bluestein_r2c(int n, const float *in, float _Complex *out);

/* Chirp-Z transform — generalised DFT at arbitrary frequencies */
FBR_EXPORT fb_status_t fb_fft_chirpz(int n, int m, double _Complex w, const double _Complex *input, double _Complex *output);
FBR_EXPORT fb_status_t fb_ffts_chirpz(int n, int m, float _Complex w, const float _Complex *input, float _Complex *output);

/* N-D plan constructors (arbitrary dimensionality, for ndim > 3) */
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2c_nd(int ndim, const int *sizes, double _Complex *in, double _Complex *out, fb_fft_direction_t dir, fb_fft_plan_mode_t mode);
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2c_nd(int ndim, const int *sizes, float _Complex *in, float _Complex *out, fb_fft_direction_t dir, fb_fft_plan_mode_t mode);
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_r2c_nd(int ndim, const int *sizes, double *in, double _Complex *out, fb_fft_plan_mode_t mode);
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2r_nd(int ndim, const int *sizes, double _Complex *in, double *out, fb_fft_plan_mode_t mode);
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_r2c_nd(int ndim, const int *sizes, float *in, float _Complex *out, fb_fft_plan_mode_t mode);
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2r_nd(int ndim, const int *sizes, float _Complex *in, float *out, fb_fft_plan_mode_t mode);

/* FFT-based signal processing utilities */
FBR_EXPORT fb_status_t fb_fft_convolve(int nx, const double *x, int nh, const double *h, double *y);
FBR_EXPORT fb_status_t fb_ffts_convolve(int nx, const float *x, int nh, const float *h, float *y);
FBR_EXPORT fb_status_t fb_fft_autocorrelation(int n, const double *x, double *result);
FBR_EXPORT fb_status_t fb_ffts_autocorrelation(int n, const float *x, float *result);
FBR_EXPORT fb_status_t fb_fft_cross_correlation(int n, const double *x, const double *y, double *result);
FBR_EXPORT fb_status_t fb_ffts_cross_correlation(int n, const float *x, const float *y, float *result);

#ifdef __cplusplus
}
#endif

#endif /* FB_FFT_H */
