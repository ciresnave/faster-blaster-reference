#include <blas_reference.h>

extern void *malloc(size_t size);
extern void free(void *ptr);

typedef enum {
    FB_JIT_KIND_SGEMM = 0,
    FB_JIT_KIND_DGEMM = 1,
    FB_JIT_KIND_CGEMM = 2,
    FB_JIT_KIND_ZGEMM = 3
} fb_jit_kind_t;

typedef struct {
    fb_jit_kind_t kind;
    char transa;
    char transb;
    int m;
    int n;
    int k;
    int lda;
    int ldb;
    int ldc;
    union {
        struct {
            float alpha;
            float beta;
        } s;
        struct {
            double alpha;
            double beta;
        } d;
        struct {
            float _Complex alpha;
            float _Complex beta;
        } c;
        struct {
            double _Complex alpha;
            double _Complex beta;
        } z;
    } scalars;
} fb_mkl_jit_gemm_t;

static int fb_jit_gemm_common_init(fb_mkl_jit_gemm_t **jitter, fb_jit_kind_t kind, char transa, char transb, int m,
                                   int n, int k, int lda, int ldb, int ldc) {
    if (!jitter || m <= 0 || n <= 0 || k <= 0 || lda <= 0 || ldb <= 0 || ldc <= 0) {
        return -1;
    }

    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) malloc(sizeof(fb_mkl_jit_gemm_t));
    if (!handle) {
        return -1;
    }

    handle->kind = kind;
    handle->transa = transa;
    handle->transb = transb;
    handle->m = m;
    handle->n = n;
    handle->k = k;
    handle->lda = lda;
    handle->ldb = ldb;
    handle->ldc = ldc;
    *jitter = handle;

    return 0;
}

typedef void (*fb_jit_sgemm_kernel_t)(void *jitter, const float *a, const float *b, float *c);
typedef void (*fb_jit_dgemm_kernel_t)(void *jitter, const double *a, const double *b, double *c);
typedef void (*fb_jit_cgemm_kernel_t)(void *jitter, const float _Complex *a, const float _Complex *b,
                                      float _Complex *c);
typedef void (*fb_jit_zgemm_kernel_t)(void *jitter, const double _Complex *a, const double _Complex *b,
                                      double _Complex *c);

static float _Complex fb_cgemm_read(const float _Complex *matrix, int ld, int row, int col) {
    return matrix[row + (col * ld)];
}

static double _Complex fb_zgemm_read(const double _Complex *matrix, int ld, int row, int col) {
    return matrix[row + (col * ld)];
}

static void fb_cgemm_write(float _Complex *matrix, int ld, int row, int col, float _Complex value) {
    matrix[row + (col * ld)] = value;
}

static void fb_zgemm_write(double _Complex *matrix, int ld, int row, int col, double _Complex value) {
    matrix[row + (col * ld)] = value;
}

static float _Complex fb_cgemm_op_a(const float _Complex *a, int lda, char transa, int row, int col) {
    if (transa == 'N' || transa == 'n') {
        return fb_cgemm_read(a, lda, row, col);
    }
    if (transa == 'C' || transa == 'c') {
        return conjf(a[col + (row * lda)]);
    }
    return a[col + (row * lda)];
}

static double _Complex fb_zgemm_op_a(const double _Complex *a, int lda, char transa, int row, int col) {
    if (transa == 'N' || transa == 'n') {
        return fb_zgemm_read(a, lda, row, col);
    }
    if (transa == 'C' || transa == 'c') {
        return conj(a[col + (row * lda)]);
    }
    return a[col + (row * lda)];
}

static float _Complex fb_cgemm_op_b(const float _Complex *b, int ldb, char transb, int row, int col) {
    if (transb == 'N' || transb == 'n') {
        return fb_cgemm_read(b, ldb, row, col);
    }
    if (transb == 'C' || transb == 'c') {
        return conjf(b[col + (row * ldb)]);
    }
    return b[col + (row * ldb)];
}

static double _Complex fb_zgemm_op_b(const double _Complex *b, int ldb, char transb, int row, int col) {
    if (transb == 'N' || transb == 'n') {
        return fb_zgemm_read(b, ldb, row, col);
    }
    if (transb == 'C' || transb == 'c') {
        return conj(b[col + (row * ldb)]);
    }
    return b[col + (row * ldb)];
}

static void fb_cgemm_jit_ref(char transa, char transb, int m, int n, int k, float _Complex alpha,
                             const float _Complex *a, int lda, const float _Complex *b, int ldb, float _Complex beta,
                             float _Complex *c, int ldc) {
    for (int col = 0; col < n; col++) {
        for (int row = 0; row < m; row++) {
            float _Complex acc = 0.0F;
            for (int inner = 0; inner < k; inner++) {
                acc += fb_cgemm_op_a(a, lda, transa, row, inner) * fb_cgemm_op_b(b, ldb, transb, inner, col);
            }
            float _Complex old_value = fb_cgemm_read(c, ldc, row, col);
            fb_cgemm_write(c, ldc, row, col, (alpha * acc) + (beta * old_value));
        }
    }
}

static void fb_zgemm_jit_ref(char transa, char transb, int m, int n, int k, double _Complex alpha,
                             const double _Complex *a, int lda, const double _Complex *b, int ldb,
                             double _Complex beta, double _Complex *c, int ldc) {
    for (int col = 0; col < n; col++) {
        for (int row = 0; row < m; row++) {
            double _Complex acc = 0.0;
            for (int inner = 0; inner < k; inner++) {
                acc += fb_zgemm_op_a(a, lda, transa, row, inner) * fb_zgemm_op_b(b, ldb, transb, inner, col);
            }
            double _Complex old_value = fb_zgemm_read(c, ldc, row, col);
            fb_zgemm_write(c, ldc, row, col, (alpha * acc) + (beta * old_value));
        }
    }
}

static void fb_jit_sgemm_kernel(void *jitter, const float *a, const float *b, float *c) {
    if (!jitter || !a || !b || !c) {
        return;
    }

    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) jitter;
    if (handle->kind != FB_JIT_KIND_SGEMM) {
        return;
    }

    sgemm_ref(handle->transa, handle->transb, handle->m, handle->n, handle->k, handle->scalars.s.alpha, a,
              handle->lda, b, handle->ldb, handle->scalars.s.beta, c, handle->ldc);
}

static void fb_jit_dgemm_kernel(void *jitter, const double *a, const double *b, double *c) {
    if (!jitter || !a || !b || !c) {
        return;
    }

    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) jitter;
    if (handle->kind != FB_JIT_KIND_DGEMM) {
        return;
    }

    dgemm_ref(handle->transa, handle->transb, handle->m, handle->n, handle->k, handle->scalars.d.alpha, a,
              handle->lda, b, handle->ldb, handle->scalars.d.beta, c, handle->ldc);
}

static void fb_jit_cgemm_kernel(void *jitter, const float _Complex *a, const float _Complex *b, float _Complex *c) {
    if (!jitter || !a || !b || !c) {
        return;
    }

    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) jitter;
    if (handle->kind != FB_JIT_KIND_CGEMM) {
        return;
    }

    fb_cgemm_jit_ref(handle->transa, handle->transb, handle->m, handle->n, handle->k, handle->scalars.c.alpha, a,
                     handle->lda, b, handle->ldb, handle->scalars.c.beta, c, handle->ldc);
}

static void fb_jit_zgemm_kernel(void *jitter, const double _Complex *a, const double _Complex *b,
                                double _Complex *c) {
    if (!jitter || !a || !b || !c) {
        return;
    }

    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) jitter;
    if (handle->kind != FB_JIT_KIND_ZGEMM) {
        return;
    }

    fb_zgemm_jit_ref(handle->transa, handle->transb, handle->m, handle->n, handle->k, handle->scalars.z.alpha, a,
                     handle->lda, b, handle->ldb, handle->scalars.z.beta, c, handle->ldc);
}

FBR_EXPORT int mkl_jit_create_sgemm(void **jitter, char transa, char transb, int m, int n, int k, float alpha, int lda,
                                    int ldb, float beta, int ldc) {
    fb_mkl_jit_gemm_t *handle = NULL;
    if (!jitter) {
        return -1;
    }
    if (fb_jit_gemm_common_init(&handle, FB_JIT_KIND_SGEMM, transa, transb, m, n, k, lda, ldb, ldc) != 0) {
        return -1;
    }

    handle->scalars.s.alpha = alpha;
    handle->scalars.s.beta = beta;
    *jitter = handle;
    return 0;
}

FBR_EXPORT int mkl_jit_create_dgemm(void **jitter, char transa, char transb, int m, int n, int k, double alpha, int lda,
                                    int ldb, double beta, int ldc) {
    fb_mkl_jit_gemm_t *handle = NULL;
    if (!jitter) {
        return -1;
    }
    if (fb_jit_gemm_common_init(&handle, FB_JIT_KIND_DGEMM, transa, transb, m, n, k, lda, ldb, ldc) != 0) {
        return -1;
    }

    handle->scalars.d.alpha = alpha;
    handle->scalars.d.beta = beta;
    *jitter = handle;
    return 0;
}

FBR_EXPORT int mkl_jit_create_cgemm(void **jitter, char transa, char transb, int m, int n, int k, float _Complex alpha,
                                    int lda, int ldb, float _Complex beta, int ldc) {
    fb_mkl_jit_gemm_t *handle = NULL;
    if (!jitter) {
        return -1;
    }
    if (fb_jit_gemm_common_init(&handle, FB_JIT_KIND_CGEMM, transa, transb, m, n, k, lda, ldb, ldc) != 0) {
        return -1;
    }

    handle->scalars.c.alpha = alpha;
    handle->scalars.c.beta = beta;
    *jitter = handle;
    return 0;
}

FBR_EXPORT int mkl_jit_create_zgemm(void **jitter, char transa, char transb, int m, int n, int k, double _Complex alpha,
                                    int lda, int ldb, double _Complex beta, int ldc) {
    fb_mkl_jit_gemm_t *handle = NULL;
    if (!jitter) {
        return -1;
    }
    if (fb_jit_gemm_common_init(&handle, FB_JIT_KIND_ZGEMM, transa, transb, m, n, k, lda, ldb, ldc) != 0) {
        return -1;
    }

    handle->scalars.z.alpha = alpha;
    handle->scalars.z.beta = beta;
    *jitter = handle;
    return 0;
}

FBR_EXPORT void *mkl_jit_get_sgemm_ptr(void *jitter) {
    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) jitter;
    if (!handle || handle->kind != FB_JIT_KIND_SGEMM) {
        return NULL;
    }
    return (void *) ((fb_jit_sgemm_kernel_t) fb_jit_sgemm_kernel);
}

FBR_EXPORT void *mkl_jit_get_dgemm_ptr(void *jitter) {
    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) jitter;
    if (!handle || handle->kind != FB_JIT_KIND_DGEMM) {
        return NULL;
    }
    return (void *) ((fb_jit_dgemm_kernel_t) fb_jit_dgemm_kernel);
}

FBR_EXPORT void *mkl_jit_get_cgemm_ptr(void *jitter) {
    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) jitter;
    if (!handle || handle->kind != FB_JIT_KIND_CGEMM) {
        return NULL;
    }
    return (void *) ((fb_jit_cgemm_kernel_t) fb_jit_cgemm_kernel);
}

FBR_EXPORT void *mkl_jit_get_zgemm_ptr(void *jitter) {
    fb_mkl_jit_gemm_t *handle = (fb_mkl_jit_gemm_t *) jitter;
    if (!handle || handle->kind != FB_JIT_KIND_ZGEMM) {
        return NULL;
    }
    return (void *) ((fb_jit_zgemm_kernel_t) fb_jit_zgemm_kernel);
}

FBR_EXPORT void mkl_jit_destroy(void *jitter) {
    if (jitter) {
        free(jitter);
    }
}
