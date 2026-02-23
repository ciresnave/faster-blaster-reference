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

/* Batched 1D plans (double) */
fb_fft_plan_t *fb_fft_plan_c2c_1d_batch(int n, int batch_count, double _Complex *in, int in_stride,
                                        double _Complex *out, int out_stride, fb_fft_direction_t dir,
                                        fb_fft_plan_mode_t mode);

/* -------------------------------------------------------------------------
 * Plan execution
 * ------------------------------------------------------------------------- */

/** Execute plan with the arrays bound at plan-creation time */
fb_status_t fb_fft_execute(fb_fft_plan_t *plan);

/** Execute plan but override input/output arrays */
fb_status_t fb_ffts_execute_c2c(fb_fft_plan_t *plan, float _Complex *in, float _Complex *out);
fb_status_t fb_fft_execute_c2c(fb_fft_plan_t *plan, double _Complex *in, double _Complex *out);
fb_status_t fb_ffts_execute_r2c(fb_fft_plan_t *plan, float *in, float _Complex *out);
fb_status_t fb_fft_execute_r2c(fb_fft_plan_t *plan, double *in, double _Complex *out);
fb_status_t fb_ffts_execute_c2r(fb_fft_plan_t *plan, float _Complex *in, float *out);
fb_status_t fb_fft_execute_c2r(fb_fft_plan_t *plan, double _Complex *in, double *out);

/* Set normalisation policy (can be changed between executions) */
fb_status_t fb_fft_set_normalise(fb_fft_plan_t *plan, fb_fft_normalise_t norm);

/* Override per-element strides for non-contiguous batched input/output.
 * Call before fb_fft_execute().  input_stride=0 means contiguous (default). */
fb_status_t fb_fft_set_stride(fb_fft_plan_t *plan, int input_stride, int output_stride);

/* Destroy plan and free work memory */
void fb_fft_plan_destroy(fb_fft_plan_t *plan);

/* -------------------------------------------------------------------------
 * Utility
 * ------------------------------------------------------------------------- */

/** Return the smallest fast size ≥ n (power of 2 for reference impl) */
int fb_fft_next_fast_size(int n);

/**
 * Direct (plan-free) 1D FFT for convenience — allocates/frees work internally.
 * Not suitable for repeated transforms (use plans instead).
 */
fb_status_t fb_ffts_c2c_1d(int n, float _Complex *inout, fb_fft_direction_t dir, fb_fft_normalise_t norm);
fb_status_t fb_fft_c2c_1d(int n, double _Complex *inout, fb_fft_direction_t dir, fb_fft_normalise_t norm);

/**
 * Power-spectrum (magnitude squared) from FFT of real input.
 * output length: n/2+1 (one-sided)
 */
fb_status_t fb_ffts_power_spectrum(int n, const float *x, float *power_out);
fb_status_t fb_fft_power_spectrum(int n, const double *x, double *power_out);

#ifdef __cplusplus
}
#endif

#endif /* FB_FFT_H */
