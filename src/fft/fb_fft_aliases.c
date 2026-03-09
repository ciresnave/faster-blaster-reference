#include <stdint.h>
#include "fb_fft.h"

#include <stdlib.h>
#include <string.h>

typedef enum { FFT_C2C_D_A, FFT_C2C_S_A, FFT_R2C_D_A, FFT_R2C_S_A, FFT_C2R_D_A, FFT_C2R_S_A } fb_fft_kind_a_t;

struct fb_fft_plan {
    fb_fft_kind_a_t kind;
    fb_fft_direction_t dir;
    fb_fft_normalise_t norm;
    int ndim;
    int sizes[3];
    int padded[3];
    int batch_count;
    int in_stride, out_stride;
    void *in_ptr;
    void *out_ptr;
    void *work;
    size_t work_size;
};

static struct fb_fft_plan *fb_fft_alias_plan_mut(fb_fft_plan_t *plan) {
    return (struct fb_fft_plan *)plan;
}

static const struct fb_fft_plan *fb_fft_alias_plan_const(const fb_fft_plan_t *plan) {
    return (const struct fb_fft_plan *)plan;
}

FBR_EXPORT fb_fft_plan_t *fb_fft_create_plan_1d(int n, int transform_type, int precision) {
    if (n <= 0) {
        return NULL;
    }

    if (precision == FB_FFT_PRECISION_SINGLE) {
        switch (transform_type) {
        case FB_FFT_TRANSFORM_C2C:
            return fb_ffts_plan_c2c_1d(n, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
        case FB_FFT_TRANSFORM_R2C:
            return fb_ffts_plan_r2c_1d(n, NULL, NULL, FB_FFT_ESTIMATE);
        case FB_FFT_TRANSFORM_C2R:
            return fb_ffts_plan_c2r_1d(n, NULL, NULL, FB_FFT_ESTIMATE);
        default:
            return NULL;
        }
    }

    switch (transform_type) {
    case FB_FFT_TRANSFORM_C2C:
    case FB_FFT_TRANSFORM_Z2Z:
        return fb_fft_plan_c2c_1d(n, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    case FB_FFT_TRANSFORM_R2C:
    case FB_FFT_TRANSFORM_D2Z:
        return fb_fft_plan_r2c_1d(n, NULL, NULL, FB_FFT_ESTIMATE);
    case FB_FFT_TRANSFORM_C2R:
    case FB_FFT_TRANSFORM_Z2D:
        return fb_fft_plan_c2r_1d(n, NULL, NULL, FB_FFT_ESTIMATE);
    default:
        return NULL;
    }
}

FBR_EXPORT fb_fft_plan_t *fb_fft_create_plan_2d(int ny, int nx, int transform_type, int precision) {
    if (ny <= 0 || nx <= 0) {
        return NULL;
    }

    if (precision == FB_FFT_PRECISION_SINGLE) {
        switch (transform_type) {
        case FB_FFT_TRANSFORM_C2C:
            return fb_ffts_plan_c2c_2d(ny, nx, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
        case FB_FFT_TRANSFORM_R2C:
            return fb_ffts_plan_r2c_2d(ny, nx, NULL, NULL, FB_FFT_ESTIMATE);
        case FB_FFT_TRANSFORM_C2R:
            return fb_ffts_plan_c2r_2d(ny, nx, NULL, NULL, FB_FFT_ESTIMATE);
        default:
            return NULL;
        }
    }

    switch (transform_type) {
    case FB_FFT_TRANSFORM_C2C:
    case FB_FFT_TRANSFORM_Z2Z:
        return fb_fft_plan_c2c_2d(ny, nx, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    case FB_FFT_TRANSFORM_R2C:
    case FB_FFT_TRANSFORM_D2Z:
        return fb_fft_plan_r2c_2d(ny, nx, NULL, NULL, FB_FFT_ESTIMATE);
    case FB_FFT_TRANSFORM_C2R:
    case FB_FFT_TRANSFORM_Z2D:
        return fb_fft_plan_c2r_2d(ny, nx, NULL, NULL, FB_FFT_ESTIMATE);
    default:
        return NULL;
    }
}

FBR_EXPORT fb_fft_plan_t *fb_fft_create_plan_3d(int nz, int ny, int nx, int transform_type, int precision) {
    if (nz <= 0 || ny <= 0 || nx <= 0) {
        return NULL;
    }

    if (precision == FB_FFT_PRECISION_SINGLE) {
        if (transform_type != FB_FFT_TRANSFORM_C2C) {
            return NULL;
        }
        return fb_ffts_plan_c2c_3d(nz, ny, nx, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    }

    if (transform_type == FB_FFT_TRANSFORM_C2C || transform_type == FB_FFT_TRANSFORM_Z2Z) {
        return fb_fft_plan_c2c_3d(nz, ny, nx, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    }

    return NULL;
}

FBR_EXPORT fb_fft_plan_t *fb_fft_create_plan_many(int rank, const int *dims, int batch_count, int transform_type, int precision) {
    if (!dims || rank <= 0 || batch_count <= 0) {
        return NULL;
    }

    if (rank == 1) {
        int n = dims[0];
        if (n <= 0) {
            return NULL;
        }

        if (precision == FB_FFT_PRECISION_SINGLE) {
            if (transform_type == FB_FFT_TRANSFORM_C2C) {
                return fb_ffts_plan_c2c_1d_batch(n, batch_count, NULL, n, NULL, n, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
            }
            if (transform_type == FB_FFT_TRANSFORM_R2C) {
                return fb_ffts_plan_r2c_1d_batch(n, batch_count, NULL, n, NULL, n, FB_FFT_ESTIMATE);
            }
            return fb_fft_create_plan_1d(n, transform_type, precision);
        }

        if (transform_type == FB_FFT_TRANSFORM_C2C || transform_type == FB_FFT_TRANSFORM_Z2Z) {
            return fb_fft_plan_c2c_1d_batch(n, batch_count, NULL, n, NULL, n, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
        }
        return fb_fft_create_plan_1d(n, transform_type, precision);
    }

    if (rank == 2) {
        return fb_fft_create_plan_2d(dims[0], dims[1], transform_type, precision);
    }
    if (rank == 3) {
        return fb_fft_create_plan_3d(dims[0], dims[1], dims[2], transform_type, precision);
    }

    return NULL;
}

FBR_EXPORT fb_fft_plan_t *fb_fft_plan(int n, int transform_type, int precision) {
    return fb_fft_create_plan_1d(n, transform_type, precision);
}

FBR_EXPORT fb_status_t fb_fft_commit(fb_fft_plan_t *plan) {
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT void fb_fft_destroy(fb_fft_plan_t *plan) {
    fb_fft_plan_destroy(plan);
}

FBR_EXPORT fb_status_t fb_fft_estimate_workspace_1d(int n, int precision, size_t *workspace_bytes) {
    if (n <= 0 || !workspace_bytes) {
        return FB_STATUS_INVALID_ARG;
    }

    int pn = fb_fft_next_fast_size(n);
    size_t elem_size = (precision == FB_FFT_PRECISION_SINGLE) ? sizeof(float _Complex) : sizeof(double _Complex);
    *workspace_bytes = (size_t)pn * elem_size;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_fft_get_workspace_size(fb_fft_plan_t *plan, size_t *workspace_bytes) {
    if (!plan || !workspace_bytes) {
        return FB_STATUS_INVALID_ARG;
    }
    *workspace_bytes = fb_fft_alias_plan_const(plan)->work_size;
    return FB_STATUS_SUCCESS;
}

static fb_status_t fb_fft_alias_set_dir(fb_fft_plan_t *plan, fb_fft_direction_t dir) {
    if (!plan) {
        return FB_STATUS_INVALID_ARG;
    }
    struct fb_fft_plan *p = fb_fft_alias_plan_mut(plan);
    if (p->kind != FFT_C2C_D_A && p->kind != FFT_C2C_S_A) {
        return FB_STATUS_NOT_SUPPORTED;
    }
    p->dir = dir;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_fft_execute_forward_c2c(fb_fft_plan_t *plan, const double _Complex *in, double _Complex *out) {
    fb_status_t status = fb_fft_alias_set_dir(plan, FB_FFT_FORWARD);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }
    return fb_fft_execute_c2c(plan, (double _Complex *)in, out);
}

FBR_EXPORT fb_status_t fb_fft_execute_backward_c2c(fb_fft_plan_t *plan, const double _Complex *in, double _Complex *out) {
    fb_status_t status = fb_fft_alias_set_dir(plan, FB_FFT_BACKWARD);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }
    return fb_fft_execute_c2c(plan, (double _Complex *)in, out);
}

FBR_EXPORT fb_status_t fb_fft_execute_forward_r2c(fb_fft_plan_t *plan, const double *in_real, double _Complex *out_complex) {
    if (!plan || !in_real || !out_complex) {
        return FB_STATUS_INVALID_ARG;
    }
    if (fb_fft_alias_plan_const(plan)->kind != FFT_R2C_D_A) {
        return FB_STATUS_NOT_SUPPORTED;
    }
    return fb_fft_execute_r2c(plan, (double *)in_real, out_complex);
}

FBR_EXPORT fb_status_t fb_fft_execute_backward_c2r(fb_fft_plan_t *plan, const double _Complex *in_complex, double *out_real) {
    if (!plan || !in_complex || !out_real) {
        return FB_STATUS_INVALID_ARG;
    }
    if (fb_fft_alias_plan_const(plan)->kind != FFT_C2R_D_A) {
        return FB_STATUS_NOT_SUPPORTED;
    }
    return fb_fft_execute_c2r(plan, (double _Complex *)in_complex, out_real);
}

FBR_EXPORT fb_status_t fb_fft_execute_forward_d2z(fb_fft_plan_t *plan, const double *in_real, double _Complex *out_complex) {
    return fb_fft_execute_forward_r2c(plan, in_real, out_complex);
}

FBR_EXPORT fb_status_t fb_fft_execute_backward_z2d(fb_fft_plan_t *plan, const double _Complex *in_complex, double *out_real) {
    return fb_fft_execute_backward_c2r(plan, in_complex, out_real);
}

FBR_EXPORT fb_status_t fb_fft_execute_forward_z2z(fb_fft_plan_t *plan, const double _Complex *in, double _Complex *out) {
    return fb_fft_execute_forward_c2c(plan, in, out);
}

FBR_EXPORT fb_status_t fb_fft_execute_backward_z2z(fb_fft_plan_t *plan, const double _Complex *in, double _Complex *out) {
    return fb_fft_execute_backward_c2c(plan, in, out);
}

FBR_EXPORT fb_status_t fb_fft_execute_multi_gpu(fb_fft_plan_t *plan) {
    return fb_fft_execute(plan);
}

FBR_EXPORT fb_status_t fb_fft_execute_round_trip_r2c2r(int n, const double *in_real, double *out_real) {
    if (n <= 0 || !in_real || !out_real) {
        return FB_STATUS_INVALID_ARG;
    }

    int half = (n / 2) + 1;
    double *in_copy = (double *)malloc((size_t)n * sizeof(double));
    double _Complex *spec = (double _Complex *)malloc((size_t)half * sizeof(double _Complex));
    if (!in_copy || !spec) {
        free(in_copy);
        free(spec);
        return FB_STATUS_ALLOC_FAILED;
    }

    memcpy(in_copy, in_real, (size_t)n * sizeof(double));

    fb_fft_plan_t *forward = fb_fft_plan_r2c_1d(n, in_copy, spec, FB_FFT_ESTIMATE);
    if (!forward) {
        free(in_copy);
        free(spec);
        return FB_STATUS_ALLOC_FAILED;
    }

    fb_status_t status = fb_fft_execute(forward);
    fb_fft_plan_destroy(forward);
    if (status != FB_STATUS_SUCCESS) {
        free(in_copy);
        free(spec);
        return status;
    }

    fb_fft_plan_t *backward = fb_fft_plan_c2r_1d(n, spec, out_real, FB_FFT_ESTIMATE);
    if (!backward) {
        free(in_copy);
        free(spec);
        return FB_STATUS_ALLOC_FAILED;
    }

    status = fb_fft_execute(backward);
    fb_fft_plan_destroy(backward);

    free(in_copy);
    free(spec);
    return status;
}

FBR_EXPORT fb_status_t fb_fft_execute_round_trip_d2z2d(int n, const double *in_real, double *out_real) {
    return fb_fft_execute_round_trip_r2c2r(n, in_real, out_real);
}

FBR_EXPORT const char *fb_fft_get_backend_name(void) {
    return "reference-radix2";
}

FBR_EXPORT const char *fb_fft_get_version(void) {
    return "1.0";
}

FBR_EXPORT int fb_fft_get_max_dimensions(void) {
    return 3;
}

FBR_EXPORT const char *fb_fft_get_supported_transforms(void) {
    return "c2c,r2c,c2r,d2z,z2d,z2z";
}

FBR_EXPORT int fb_fft_get_optimal_size(int n) {
    return fb_fft_next_fast_size(n);
}

FBR_EXPORT int fb_fft_is_size_optimal(int n) {
    if (n <= 0) {
        return 0;
    }
    return n == fb_fft_next_fast_size(n);
}

FBR_EXPORT void *fb_fft_malloc_distributed(size_t bytes) {
    return malloc(bytes);
}

FBR_EXPORT void fb_fft_free_distributed(void *ptr) {
    free(ptr);
}

FBR_EXPORT fb_status_t fb_fft_set_gpus(fb_fft_plan_t *plan, const int *gpu_ids, int num_gpus) {
    (void)gpu_ids;
    (void)num_gpus;
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT fb_status_t fb_fft_set_load_callback(fb_fft_plan_t *plan, void *callback_fn, void *user_data) {
    (void)callback_fn;
    (void)user_data;
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT fb_status_t fb_fft_set_store_callback(fb_fft_plan_t *plan, void *callback_fn, void *user_data) {
    (void)callback_fn;
    (void)user_data;
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT fb_status_t fb_fft_clear_callbacks(fb_fft_plan_t *plan) {
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT fb_status_t fb_fft_set_normalization(fb_fft_plan_t *plan, int norm_mode) {
    if (!plan) {
        return FB_STATUS_INVALID_ARG;
    }
    if (norm_mode < FB_FFT_NORMALISE_NONE || norm_mode > FB_FFT_NORMALISE_ORTHO) {
        return FB_STATUS_INVALID_ARG;
    }
    return fb_fft_set_normalise(plan, (fb_fft_normalise_t)norm_mode);
}

FBR_EXPORT fb_status_t fb_fft_set_parameter(fb_fft_plan_t *plan, const char *key, const void *value) {
    (void)key;
    (void)value;
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT fb_status_t fb_fft_set_placement(fb_fft_plan_t *plan, int placement_mode) {
    (void)placement_mode;
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT fb_status_t fb_fft_set_scale(fb_fft_plan_t *plan, double scale) {
    (void)scale;
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT fb_status_t fb_fft_set_stream(fb_fft_plan_t *plan, void *stream_handle) {
    (void)stream_handle;
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

FBR_EXPORT fb_status_t fb_fft_wait_stream(fb_fft_plan_t *plan) {
    return plan ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}
