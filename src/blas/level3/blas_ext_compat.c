#include <blas_reference.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "complex_math_builtins.h"

/* ------------------------------------------------------------------------- */
/* Existing MKL-extension implementations (already present in this repo). */
/* ------------------------------------------------------------------------- */

extern void mkl_simatcopy(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb);
extern void mkl_dimatcopy(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb);
extern void mkl_cimatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                          int lda, int ldb);
extern void mkl_zimatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab,
                          int lda, int ldb);

extern void mkl_simatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                                int ldb, int batch_size);
extern void mkl_dimatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                                int ldb, int batch_size);
extern void mkl_cimatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                float _Complex *ab, int lda, int ldb, int batch_size);
extern void mkl_zimatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                double _Complex *ab, int lda, int ldb, int batch_size);

extern void mkl_simatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, float *ab,
                                        int lda, int ldb, long long stride_ab, int batch_size);
extern void mkl_dimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, double *ab,
                                        int lda, int ldb, long long stride_ab, int batch_size);
extern void mkl_cimatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                        float _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size);
extern void mkl_zimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                        double _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size);

extern void mkl_somatcopy(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                          float *b, int ldb);
extern void mkl_domatcopy(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                          double *b, int ldb);
extern void mkl_comatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha,
                          const float _Complex *a, int lda, float _Complex *b, int ldb);
extern void mkl_zomatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha,
                          const double _Complex *a, int lda, double _Complex *b, int ldb);

extern void mkl_somatcopy2(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                           int stridea, float *b, int ldb, int strideb);
extern void mkl_domatcopy2(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                           int stridea, double *b, int ldb, int strideb);
extern void mkl_comatcopy2(char ordering, char trans, int rows, int cols, float _Complex alpha,
                           const float _Complex *a, int lda, int stridea, float _Complex *b, int ldb,
                           int strideb);
extern void mkl_zomatcopy2(char ordering, char trans, int rows, int cols, double _Complex alpha,
                           const double _Complex *a, int lda, int stridea, double _Complex *b, int ldb,
                           int strideb);

extern void mkl_somatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                                float *b, int ldb, int batch_size);
extern void mkl_domatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, const double *a,
                                int lda, double *b, int ldb, int batch_size);
extern void mkl_comatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                const float _Complex *a, int lda, float _Complex *b, int ldb, int batch_size);
extern void mkl_zomatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                const double _Complex *a, int lda, double _Complex *b, int ldb, int batch_size);

extern void mkl_somatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, const float *a,
                                        int lda, long long stridea, float *b, int ldb, long long strideb,
                                        int batch_size);
extern void mkl_domatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, const double *a,
                                        int lda, long long stridea, double *b, int ldb, long long strideb,
                                        int batch_size);
extern void mkl_comatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                        const float _Complex *a, int lda, long long stridea, float _Complex *b,
                                        int ldb, long long strideb, int batch_size);
extern void mkl_zomatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                        const double _Complex *a, int lda, long long stridea, double _Complex *b,
                                        int ldb, long long strideb, int batch_size);

extern void mkl_somatadd(char ordering, char transa, char transb, int rows, int cols, float alpha, const float *a,
                         int lda, float beta, const float *b, int ldb, float *c, int ldc);
extern void mkl_domatadd(char ordering, char transa, char transb, int rows, int cols, double alpha, const double *a,
                         int lda, double beta, const double *b, int ldb, double *c, int ldc);
extern void mkl_comatadd(char ordering, char transa, char transb, int rows, int cols, float _Complex alpha,
                         const float _Complex *a, int lda, float _Complex beta, const float _Complex *b, int ldb,
                         float _Complex *c, int ldc);
extern void mkl_zomatadd(char ordering, char transa, char transb, int rows, int cols, double _Complex alpha,
                         const double _Complex *a, int lda, double _Complex beta, const double _Complex *b, int ldb,
                         double _Complex *c, int ldc);

/* ------------------------------------------------------------------------- */
/* Helpers                                                                    */
/* ------------------------------------------------------------------------- */

static char fb_ptr_char(const char *value, char fallback) {
    if (!value) {
        return fallback;
    }
    return *value;
}

static char fb_cblas_trans_to_char(int value) {
    if (value == 112) {
        return 'T';
    }
    if (value == 113) {
        return 'C';
    }
    if (value == 114) {
        return 'P';
    }
    return 'N';
}

static char fb_cblas_identifier_to_char(int value) {
    if (value == 'A' || value == 'a') {
        return 'A';
    }
    if (value == 'B' || value == 'b') {
        return 'B';
    }
    return (value == 0) ? 'A' : 'B';
}

static int fb_pack_elems(char identifier, int m, int n, int k) {
    if (m <= 0 || n <= 0 || k <= 0) {
        return 0;
    }
    return (identifier == 'A' || identifier == 'a') ? (m * k) : (k * n);
}

static long long fb_gemm_a_size(char transa, int lda, int m, int k) {
    if (lda <= 0 || m <= 0 || k <= 0) {
        return 0;
    }
    return (long long) lda * (long long) ((transa == 'N' || transa == 'n') ? k : m);
}

static long long fb_gemm_b_size(char transb, int ldb, int n, int k) {
    if (ldb <= 0 || n <= 0 || k <= 0) {
        return 0;
    }
    return (long long) ldb * (long long) ((transb == 'N' || transb == 'n') ? n : k);
}

static long long fb_gemm_c_size(int ldc, int n) {
    if (ldc <= 0 || n <= 0) {
        return 0;
    }
    return (long long) ldc * (long long) n;
}

/* ------------------------------------------------------------------------- */
/* BLAS-like matcopy compatibility symbols                                    */
/* ------------------------------------------------------------------------- */

FBR_EXPORT void simatcopy(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb) {
    mkl_simatcopy(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

FBR_EXPORT void dimatcopy(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb) {
    mkl_dimatcopy(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

FBR_EXPORT void cimatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab, int lda,
               int ldb) {
    mkl_cimatcopy(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

FBR_EXPORT void zimatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab, int lda,
               int ldb) {
    mkl_zimatcopy(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

FBR_EXPORT void simatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb,
                     int batch_size) {
    mkl_simatcopy_batch(ordering, trans, rows, cols, alpha, ab, lda, ldb, batch_size);
}

FBR_EXPORT void dimatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb,
                     int batch_size) {
    mkl_dimatcopy_batch(ordering, trans, rows, cols, alpha, ab, lda, ldb, batch_size);
}

FBR_EXPORT void cimatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                     int lda, int ldb, int batch_size) {
    mkl_cimatcopy_batch(ordering, trans, rows, cols, alpha, ab, lda, ldb, batch_size);
}

FBR_EXPORT void zimatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab,
                     int lda, int ldb, int batch_size) {
    mkl_zimatcopy_batch(ordering, trans, rows, cols, alpha, ab, lda, ldb, batch_size);
}

FBR_EXPORT void simatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                             int ldb, long long stride_ab, int batch_size) {
    mkl_simatcopy_batch_strided(ordering, trans, rows, cols, alpha, ab, lda, ldb, stride_ab, batch_size);
}

FBR_EXPORT void dimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                             int ldb, long long stride_ab, int batch_size) {
    mkl_dimatcopy_batch_strided(ordering, trans, rows, cols, alpha, ab, lda, ldb, stride_ab, batch_size);
}

FBR_EXPORT void cimatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                             float _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size) {
    mkl_cimatcopy_batch_strided(ordering, trans, rows, cols, alpha, ab, lda, ldb, stride_ab, batch_size);
}

FBR_EXPORT void zimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                             double _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size) {
    mkl_zimatcopy_batch_strided(ordering, trans, rows, cols, alpha, ab, lda, ldb, stride_ab, batch_size);
}

FBR_EXPORT void somatcopy(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda, float *b,
               int ldb) {
    mkl_somatcopy(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

FBR_EXPORT void domatcopy(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda, double *b,
               int ldb) {
    mkl_domatcopy(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

FBR_EXPORT void comatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
               int lda, float _Complex *b, int ldb) {
    mkl_comatcopy(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

FBR_EXPORT void zomatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, const double _Complex *a,
               int lda, double _Complex *b, int ldb) {
    mkl_zomatcopy(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

FBR_EXPORT void somatcopy2(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda, int stridea,
                float *b, int ldb, int strideb) {
    mkl_somatcopy2(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

FBR_EXPORT void domatcopy2(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda, int stridea,
                double *b, int ldb, int strideb) {
    mkl_domatcopy2(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

FBR_EXPORT void comatcopy2(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                int lda, int stridea, float _Complex *b, int ldb, int strideb) {
    mkl_comatcopy2(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

FBR_EXPORT void zomatcopy2(char ordering, char trans, int rows, int cols, double _Complex alpha, const double _Complex *a,
                int lda, int stridea, double _Complex *b, int ldb, int strideb) {
    mkl_zomatcopy2(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

FBR_EXPORT void somatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda, float *b,
                     int ldb, int batch_size) {
    mkl_somatcopy_batch(ordering, trans, rows, cols, alpha, a, lda, b, ldb, batch_size);
}

FBR_EXPORT void domatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                     double *b, int ldb, int batch_size) {
    mkl_domatcopy_batch(ordering, trans, rows, cols, alpha, a, lda, b, ldb, batch_size);
}

FBR_EXPORT void comatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                     int lda, float _Complex *b, int ldb, int batch_size) {
    mkl_comatcopy_batch(ordering, trans, rows, cols, alpha, a, lda, b, ldb, batch_size);
}

FBR_EXPORT void zomatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                     const double _Complex *a, int lda, double _Complex *b, int ldb, int batch_size) {
    mkl_zomatcopy_batch(ordering, trans, rows, cols, alpha, a, lda, b, ldb, batch_size);
}

FBR_EXPORT void somatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                             long long stridea, float *b, int ldb, long long strideb, int batch_size) {
    mkl_somatcopy_batch_strided(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb, batch_size);
}

FBR_EXPORT void domatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                             long long stridea, double *b, int ldb, long long strideb, int batch_size) {
    mkl_domatcopy_batch_strided(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb, batch_size);
}

FBR_EXPORT void comatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                             const float _Complex *a, int lda, long long stridea, float _Complex *b, int ldb,
                             long long strideb, int batch_size) {
    mkl_comatcopy_batch_strided(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb, batch_size);
}

FBR_EXPORT void zomatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                             const double _Complex *a, int lda, long long stridea, double _Complex *b, int ldb,
                             long long strideb, int batch_size) {
    mkl_zomatcopy_batch_strided(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb, batch_size);
}

FBR_EXPORT void somatadd(char ordering, char transa, char transb, int rows, int cols, float alpha, const float *a, int lda,
              float beta, const float *b, int ldb, float *c, int ldc) {
    mkl_somatadd(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

FBR_EXPORT void domatadd(char ordering, char transa, char transb, int rows, int cols, double alpha, const double *a, int lda,
              double beta, const double *b, int ldb, double *c, int ldc) {
    mkl_domatadd(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

FBR_EXPORT void comatadd(char ordering, char transa, char transb, int rows, int cols, float _Complex alpha,
              const float _Complex *a, int lda, float _Complex beta, const float _Complex *b, int ldb,
              float _Complex *c, int ldc) {
    mkl_comatadd(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

FBR_EXPORT void zomatadd(char ordering, char transa, char transb, int rows, int cols, double _Complex alpha,
              const double _Complex *a, int lda, double _Complex beta, const double _Complex *b, int ldb,
              double _Complex *c, int ldc) {
    mkl_zomatadd(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

/* ------------------------------------------------------------------------- */
/* BLAS extension symbols: gemm compute/pack/ptr                              */
/* ------------------------------------------------------------------------- */

FBR_EXPORT int sgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk) {
    int m = pm ? *pm : 0;
    int n = pn ? *pn : 0;
    int k = pk ? *pk : 0;
    int elems = fb_pack_elems(fb_ptr_char(identifier, 'A'), m, n, k);
    return elems * (int) sizeof(float);
}

FBR_EXPORT int dgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk) {
    int m = pm ? *pm : 0;
    int n = pn ? *pn : 0;
    int k = pk ? *pk : 0;
    int elems = fb_pack_elems(fb_ptr_char(identifier, 'A'), m, n, k);
    return elems * (int) sizeof(double);
}

FBR_EXPORT int cgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk) {
    int m = pm ? *pm : 0;
    int n = pn ? *pn : 0;
    int k = pk ? *pk : 0;
    int elems = fb_pack_elems(fb_ptr_char(identifier, 'A'), m, n, k);
    return elems * (int) sizeof(float _Complex);
}

FBR_EXPORT int zgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk) {
    int m = pm ? *pm : 0;
    int n = pn ? *pn : 0;
    int k = pk ? *pk : 0;
    int elems = fb_pack_elems(fb_ptr_char(identifier, 'A'), m, n, k);
    return elems * (int) sizeof(double _Complex);
}

FBR_EXPORT void sgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                const float *alpha, const float *src, const int *pld, float *dest) {
    (void) trans;
    (void) pld;
    int elems = fb_pack_elems(fb_ptr_char(identifier, 'A'), mm ? *mm : 0, nn ? *nn : 0, kk ? *kk : 0);
    float scale = alpha ? *alpha : 1.0F;
    if (!src || !dest || elems <= 0) {
        return;
    }
    for (int index = 0; index < elems; index++) {
        dest[index] = scale * src[index];
    }
}

FBR_EXPORT void dgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                const double *alpha, const double *src, const int *pld, double *dest) {
    (void) trans;
    (void) pld;
    int elems = fb_pack_elems(fb_ptr_char(identifier, 'A'), mm ? *mm : 0, nn ? *nn : 0, kk ? *kk : 0);
    double scale = alpha ? *alpha : 1.0;
    if (!src || !dest || elems <= 0) {
        return;
    }
    for (int index = 0; index < elems; index++) {
        dest[index] = scale * src[index];
    }
}

FBR_EXPORT void cgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                const float _Complex *alpha, const float _Complex *src, const int *pld, float _Complex *dest) {
    (void) trans;
    (void) pld;
    int elems = fb_pack_elems(fb_ptr_char(identifier, 'A'), mm ? *mm : 0, nn ? *nn : 0, kk ? *kk : 0);
    float _Complex scale = alpha ? *alpha : 1.0F;
    if (!src || !dest || elems <= 0) {
        return;
    }
    for (int index = 0; index < elems; index++) {
        dest[index] = scale * src[index];
    }
}

FBR_EXPORT void zgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                const double _Complex *alpha, const double _Complex *src, const int *pld, double _Complex *dest) {
    (void) trans;
    (void) pld;
    int elems = fb_pack_elems(fb_ptr_char(identifier, 'A'), mm ? *mm : 0, nn ? *nn : 0, kk ? *kk : 0);
    double _Complex scale = alpha ? *alpha : 1.0;
    if (!src || !dest || elems <= 0) {
        return;
    }
    for (int index = 0; index < elems; index++) {
        dest[index] = scale * src[index];
    }
}

FBR_EXPORT void sgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                   const float *a, const int *lda, const float *b, const int *ldb, const float *beta,
                   float *c, const int *ldc) {
    char ta = fb_ptr_char(transa, 'N');
    char tb = fb_ptr_char(transb, 'N');
    float bval = beta ? *beta : 0.0F;
    sgemm_ref(ta, tb, m ? *m : 0, n ? *n : 0, k ? *k : 0, 1.0F, a, lda ? *lda : 0, b, ldb ? *ldb : 0, bval, c,
              ldc ? *ldc : 0);
}

FBR_EXPORT void dgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                   const double *a, const int *lda, const double *b, const int *ldb, const double *beta,
                   double *c, const int *ldc) {
    char ta = fb_ptr_char(transa, 'N');
    char tb = fb_ptr_char(transb, 'N');
    double bval = beta ? *beta : 0.0;
    dgemm_ref(ta, tb, m ? *m : 0, n ? *n : 0, k ? *k : 0, 1.0, a, lda ? *lda : 0, b, ldb ? *ldb : 0, bval, c,
              ldc ? *ldc : 0);
}

FBR_EXPORT void cgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                   const float _Complex *a, const int *lda, const float _Complex *b, const int *ldb,
                   const float _Complex *beta, float _Complex *c, const int *ldc) {
    char ta = fb_ptr_char(transa, 'N');
    char tb = fb_ptr_char(transb, 'N');
    float _Complex bval = beta ? *beta : 0.0F;
    cgemm_ref(ta, tb, m ? *m : 0, n ? *n : 0, k ? *k : 0, 1.0F, a, lda ? *lda : 0, b, ldb ? *ldb : 0, bval, c,
              ldc ? *ldc : 0);
}

FBR_EXPORT void zgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                   const double _Complex *a, const int *lda, const double _Complex *b, const int *ldb,
                   const double _Complex *beta, double _Complex *c, const int *ldc) {
    char ta = fb_ptr_char(transa, 'N');
    char tb = fb_ptr_char(transb, 'N');
    double _Complex bval = beta ? *beta : 0.0;
    zgemm_ref(ta, tb, m ? *m : 0, n ? *n : 0, k ? *k : 0, 1.0, a, lda ? *lda : 0, b, ldb ? *ldb : 0, bval, c,
              ldc ? *ldc : 0);
}

FBR_EXPORT void *sgemm_ptr(void) { return (void *) sgemm_compute; }
FBR_EXPORT void *dgemm_ptr(void) { return (void *) dgemm_compute; }
FBR_EXPORT void *cgemm_ptr(void) { return (void *) cgemm_compute; }
FBR_EXPORT void *zgemm_ptr(void) { return (void *) zgemm_compute; }

/* ------------------------------------------------------------------------- */
/* BLAS extension symbols: gemm3m batched                                     */
/* ------------------------------------------------------------------------- */

FBR_EXPORT void sgemm3m_batch(char transa, char transb, int m, int n, int k, float alpha, const float *a, int lda,
                   const float *b, int ldb, float beta, float *c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    long long stride_a = fb_gemm_a_size(transa, lda, m, k);
    long long stride_b = fb_gemm_b_size(transb, ldb, n, k);
    long long stride_c = fb_gemm_c_size(ldc, n);

    for (int batch = 0; batch < batch_count; batch++) {
        const float *a_batch = a ? a + (batch * stride_a) : NULL;
        const float *b_batch = b ? b + (batch * stride_b) : NULL;
        float *c_batch = c + (batch * stride_c);
        sgemm_ref(transa, transb, m, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c_batch, ldc);
    }
}

FBR_EXPORT void dgemm3m_batch(char transa, char transb, int m, int n, int k, double alpha, const double *a, int lda,
                   const double *b, int ldb, double beta, double *c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    long long stride_a = fb_gemm_a_size(transa, lda, m, k);
    long long stride_b = fb_gemm_b_size(transb, ldb, n, k);
    long long stride_c = fb_gemm_c_size(ldc, n);

    for (int batch = 0; batch < batch_count; batch++) {
        const double *a_batch = a ? a + (batch * stride_a) : NULL;
        const double *b_batch = b ? b + (batch * stride_b) : NULL;
        double *c_batch = c + (batch * stride_c);
        dgemm_ref(transa, transb, m, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c_batch, ldc);
    }
}

FBR_EXPORT void cgemm3m_batch(char transa, char transb, int m, int n, int k, float _Complex alpha, const float _Complex *a,
                   int lda, const float _Complex *b, int ldb, float _Complex beta, float _Complex *c, int ldc,
                   int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    long long stride_a = fb_gemm_a_size(transa, lda, m, k);
    long long stride_b = fb_gemm_b_size(transb, ldb, n, k);
    long long stride_c = fb_gemm_c_size(ldc, n);

    for (int batch = 0; batch < batch_count; batch++) {
        const float _Complex *a_batch = a ? a + (batch * stride_a) : NULL;
        const float _Complex *b_batch = b ? b + (batch * stride_b) : NULL;
        float _Complex *c_batch = c + (batch * stride_c);
        cgemm_ref(transa, transb, m, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c_batch, ldc);
    }
}

FBR_EXPORT void zgemm3m_batch(char transa, char transb, int m, int n, int k, double _Complex alpha, const double _Complex *a,
                   int lda, const double _Complex *b, int ldb, double _Complex beta, double _Complex *c, int ldc,
                   int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    long long stride_a = fb_gemm_a_size(transa, lda, m, k);
    long long stride_b = fb_gemm_b_size(transb, ldb, n, k);
    long long stride_c = fb_gemm_c_size(ldc, n);

    for (int batch = 0; batch < batch_count; batch++) {
        const double _Complex *a_batch = a ? a + (batch * stride_a) : NULL;
        const double _Complex *b_batch = b ? b + (batch * stride_b) : NULL;
        double _Complex *c_batch = c + (batch * stride_c);
        zgemm_ref(transa, transb, m, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c_batch, ldc);
    }
}

FBR_EXPORT void sgemm3m_batch_strided(char transa, char transb, int m, int n, int k, float alpha, const float *a, int lda,
                           long long stridea, const float *b, int ldb, long long strideb, float beta, float *c,
                           int ldc, long long stridec, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }
    for (int batch = 0; batch < batch_count; batch++) {
        const float *a_batch = a ? a + (batch * stridea) : NULL;
        const float *b_batch = b ? b + (batch * strideb) : NULL;

        sgemm_ref(transa, transb, m, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c + (batch * stridec), ldc);
    }
}

FBR_EXPORT void dgemm3m_batch_strided(char transa, char transb, int m, int n, int k, double alpha, const double *a, int lda,
                           long long stridea, const double *b, int ldb, long long strideb, double beta, double *c,
                           int ldc, long long stridec, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }
    for (int batch = 0; batch < batch_count; batch++) {
        const double *a_batch = a ? a + (batch * stridea) : NULL;
        const double *b_batch = b ? b + (batch * strideb) : NULL;

        dgemm_ref(transa, transb, m, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c + (batch * stridec), ldc);
    }
}

FBR_EXPORT void cgemm3m_batch_strided(char transa, char transb, int m, int n, int k, float _Complex alpha,
                           const float _Complex *a, int lda, long long stridea, const float _Complex *b, int ldb,
                           long long strideb, float _Complex beta, float _Complex *c, int ldc, long long stridec,
                           int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }
    for (int batch = 0; batch < batch_count; batch++) {
        const float _Complex *a_batch = a ? a + (batch * stridea) : NULL;
        const float _Complex *b_batch = b ? b + (batch * strideb) : NULL;

        cgemm_ref(transa, transb, m, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c + (batch * stridec), ldc);
    }
}

FBR_EXPORT void zgemm3m_batch_strided(char transa, char transb, int m, int n, int k, double _Complex alpha,
                           const double _Complex *a, int lda, long long stridea, const double _Complex *b, int ldb,
                           long long strideb, double _Complex beta, double _Complex *c, int ldc, long long stridec,
                           int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }
    for (int batch = 0; batch < batch_count; batch++) {
        const double _Complex *a_batch = a ? a + (batch * stridea) : NULL;
        const double _Complex *b_batch = b ? b + (batch * strideb) : NULL;

        zgemm_ref(transa, transb, m, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c + (batch * stridec), ldc);
    }
}

/* ------------------------------------------------------------------------- */
/* CBLAS extension compatibility wrappers                                     */
/* ------------------------------------------------------------------------- */

FBR_EXPORT int cblas_sgemm_pack_get_size(int identifier, int m, int n, int k) {
    char id = fb_cblas_identifier_to_char(identifier);
    return sgemm_pack_get_size(&id, &m, &n, &k);
}

FBR_EXPORT int cblas_dgemm_pack_get_size(int identifier, int m, int n, int k) {
    char id = fb_cblas_identifier_to_char(identifier);
    return dgemm_pack_get_size(&id, &m, &n, &k);
}

FBR_EXPORT int cblas_cgemm_pack_get_size(int identifier, int m, int n, int k) {
    char id = fb_cblas_identifier_to_char(identifier);
    return cgemm_pack_get_size(&id, &m, &n, &k);
}

FBR_EXPORT int cblas_zgemm_pack_get_size(int identifier, int m, int n, int k) {
    char id = fb_cblas_identifier_to_char(identifier);
    return zgemm_pack_get_size(&id, &m, &n, &k);
}

FBR_EXPORT void cblas_sgemm_pack(int order, int identifier, int trans, int m, int n, int k, float alpha, const float *src,
                      int pld, float *dest) {
    (void) order;
    char id = fb_cblas_identifier_to_char(identifier);
    char tr = fb_cblas_trans_to_char(trans);
    sgemm_pack(&id, &tr, &m, &n, &k, &alpha, src, &pld, dest);
}

FBR_EXPORT void cblas_dgemm_pack(int order, int identifier, int trans, int m, int n, int k, double alpha, const double *src,
                      int pld, double *dest) {
    (void) order;
    char id = fb_cblas_identifier_to_char(identifier);
    char tr = fb_cblas_trans_to_char(trans);
    dgemm_pack(&id, &tr, &m, &n, &k, &alpha, src, &pld, dest);
}

FBR_EXPORT void cblas_cgemm_pack(int order, int identifier, int trans, int m, int n, int k, float _Complex alpha,
                      const float _Complex *src, int pld, float _Complex *dest) {
    (void) order;
    char id = fb_cblas_identifier_to_char(identifier);
    char tr = fb_cblas_trans_to_char(trans);
    cgemm_pack(&id, &tr, &m, &n, &k, &alpha, src, &pld, dest);
}

FBR_EXPORT void cblas_zgemm_pack(int order, int identifier, int trans, int m, int n, int k, double _Complex alpha,
                      const double _Complex *src, int pld, double _Complex *dest) {
    (void) order;
    char id = fb_cblas_identifier_to_char(identifier);
    char tr = fb_cblas_trans_to_char(trans);
    zgemm_pack(&id, &tr, &m, &n, &k, &alpha, src, &pld, dest);
}

FBR_EXPORT void cblas_sgemm_compute(int order, int transa, int transb, int m, int n, int k, const float *a, int lda,
                         const float *b, int ldb, float beta, float *c, int ldc) {
    (void) order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);
    sgemm_compute(&ta, &tb, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
}

FBR_EXPORT void cblas_dgemm_compute(int order, int transa, int transb, int m, int n, int k, const double *a, int lda,
                         const double *b, int ldb, double beta, double *c, int ldc) {
    (void) order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);
    dgemm_compute(&ta, &tb, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
}

FBR_EXPORT void cblas_cgemm_compute(int order, int transa, int transb, int m, int n, int k, const float _Complex *a, int lda,
                         const float _Complex *b, int ldb, float _Complex beta, float _Complex *c, int ldc) {
    (void) order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);
    cgemm_compute(&ta, &tb, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
}

FBR_EXPORT void cblas_zgemm_compute(int order, int transa, int transb, int m, int n, int k, const double _Complex *a, int lda,
                         const double _Complex *b, int ldb, double _Complex beta, double _Complex *c, int ldc) {
    (void) order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);
    zgemm_compute(&ta, &tb, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
}

FBR_EXPORT void cblas_sgemm_batch(int order, char transa, char transb, int m, int n, int k, float alpha, const float *a,
                       int lda, const float *b, int ldb, float beta, float *c, int ldc, int batch_count) {
    (void) order;
    sgemm3m_batch(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cblas_dgemm_batch(int order, char transa, char transb, int m, int n, int k, double alpha, const double *a,
                       int lda, const double *b, int ldb, double beta, double *c, int ldc, int batch_count) {
    (void) order;
    dgemm3m_batch(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cblas_cgemm_batch(int order, char transa, char transb, int m, int n, int k, float _Complex alpha,
                       const float _Complex *a, int lda, const float _Complex *b, int ldb, float _Complex beta,
                       float _Complex *c, int ldc, int batch_count) {
    (void) order;
    cgemm3m_batch(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cblas_zgemm_batch(int order, char transa, char transb, int m, int n, int k, double _Complex alpha,
                       const double _Complex *a, int lda, const double _Complex *b, int ldb, double _Complex beta,
                       double _Complex *c, int ldc, int batch_count) {
    (void) order;
    zgemm3m_batch(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cblas_sgemm_batch_strided(int order, char transa, char transb, int m, int n, int k, float alpha,
                               const float *a, int lda, long long stridea, const float *b, int ldb,
                               long long strideb, float beta, float *c, int ldc, long long stridec,
                               int batch_count) {
    (void) order;
    sgemm3m_batch_strided(transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc, stridec,
                          batch_count);
}

FBR_EXPORT void cblas_dgemm_batch_strided(int order, char transa, char transb, int m, int n, int k, double alpha,
                               const double *a, int lda, long long stridea, const double *b, int ldb,
                               long long strideb, double beta, double *c, int ldc, long long stridec,
                               int batch_count) {
    (void) order;
    dgemm3m_batch_strided(transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc, stridec,
                          batch_count);
}

FBR_EXPORT void cblas_cgemm_batch_strided(int order, char transa, char transb, int m, int n, int k, float _Complex alpha,
                               const float _Complex *a, int lda, long long stridea, const float _Complex *b,
                               int ldb, long long strideb, float _Complex beta, float _Complex *c, int ldc,
                               long long stridec, int batch_count) {
    (void) order;
    cgemm3m_batch_strided(transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc, stridec,
                          batch_count);
}

FBR_EXPORT void cblas_zgemm_batch_strided(int order, char transa, char transb, int m, int n, int k, double _Complex alpha,
                               const double _Complex *a, int lda, long long stridea, const double _Complex *b,
                               int ldb, long long strideb, double _Complex beta, double _Complex *c, int ldc,
                               long long stridec, int batch_count) {
    (void) order;
    zgemm3m_batch_strided(transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc, stridec,
                          batch_count);
}

FBR_EXPORT void cblas_sgemm3m_batch(int order, char transa, char transb, int m, int n, int k, float alpha, const float *a,
                         int lda, const float *b, int ldb, float beta, float *c, int ldc, int batch_count) {
    cblas_sgemm_batch(order, transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cblas_dgemm3m_batch(int order, char transa, char transb, int m, int n, int k, double alpha, const double *a,
                         int lda, const double *b, int ldb, double beta, double *c, int ldc, int batch_count) {
    cblas_dgemm_batch(order, transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cblas_cgemm3m_batch(int order, char transa, char transb, int m, int n, int k, float _Complex alpha,
                         const float _Complex *a, int lda, const float _Complex *b, int ldb, float _Complex beta,
                         float _Complex *c, int ldc, int batch_count) {
    cblas_cgemm_batch(order, transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cblas_zgemm3m_batch(int order, char transa, char transb, int m, int n, int k, double _Complex alpha,
                         const double _Complex *a, int lda, const double _Complex *b, int ldb, double _Complex beta,
                         double _Complex *c, int ldc, int batch_count) {
    cblas_zgemm_batch(order, transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cblas_sgemm3m_batch_strided(int order, char transa, char transb, int m, int n, int k, float alpha,
                                 const float *a, int lda, long long stridea, const float *b, int ldb,
                                 long long strideb, float beta, float *c, int ldc, long long stridec,
                                 int batch_count) {
    cblas_sgemm_batch_strided(order, transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc,
                              stridec, batch_count);
}

FBR_EXPORT void cblas_dgemm3m_batch_strided(int order, char transa, char transb, int m, int n, int k, double alpha,
                                 const double *a, int lda, long long stridea, const double *b, int ldb,
                                 long long strideb, double beta, double *c, int ldc, long long stridec,
                                 int batch_count) {
    cblas_dgemm_batch_strided(order, transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc,
                              stridec, batch_count);
}

FBR_EXPORT void cblas_cgemm3m_batch_strided(int order, char transa, char transb, int m, int n, int k, float _Complex alpha,
                                 const float _Complex *a, int lda, long long stridea, const float _Complex *b,
                                 int ldb, long long strideb, float _Complex beta, float _Complex *c, int ldc,
                                 long long stridec, int batch_count) {
    cblas_cgemm_batch_strided(order, transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc,
                              stridec, batch_count);
}

FBR_EXPORT void cblas_zgemm3m_batch_strided(int order, char transa, char transb, int m, int n, int k, double _Complex alpha,
                                 const double _Complex *a, int lda, long long stridea, const double _Complex *b,
                                 int ldb, long long strideb, double _Complex beta, double _Complex *c, int ldc,
                                 long long stridec, int batch_count) {
    cblas_zgemm_batch_strided(order, transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc,
                              stridec, batch_count);
}

/* =========================================================================
 * GEMMT cblas_ wrappers - triangular result matrix-matrix multiply
 * ========================================================================= */

FBR_EXPORT void cblas_sgemmt(char uplo, char transa, char transb, int n, int k,
                  float alpha, const float *a, int lda, const float *b, int ldb,
                  float beta, float *c, int ldc) {
    sgemmt_ref(uplo, transa, transb, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_dgemmt(char uplo, char transa, char transb, int n, int k,
                  double alpha, const double *a, int lda, const double *b, int ldb,
                  double beta, double *c, int ldc) {
    dgemmt_ref(uplo, transa, transb, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_cgemmt(char uplo, char transa, char transb, int n, int k,
                  float _Complex alpha, const float _Complex *a, int lda,
                  const float _Complex *b, int ldb,
                  float _Complex beta, float _Complex *c, int ldc) {
    cgemmt_ref(uplo, transa, transb, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_zgemmt(char uplo, char transa, char transb, int n, int k,
                  double _Complex alpha, const double _Complex *a, int lda,
                  const double _Complex *b, int ldb,
                  double _Complex beta, double _Complex *c, int ldc) {
    zgemmt_ref(uplo, transa, transb, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

/* =========================================================================
 * GEMV batch - batched matrix-vector multiply
 *
 * Two forms:
 *   *_batch          - array-of-pointers (each item may differ)
 *   *_batch_strided  - single contiguous buffer with fixed strides
 * ========================================================================= */

/* ---------- single-precision batch ---------------------------------------- */

FBR_EXPORT void sgemv_batch(char trans, int m, int n, float alpha,
                 const float **a, int lda, const float **x, int incx,
                 float beta, float **y, int incy, int batch_count) {
    if (!y || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float *a_batch = a ? a[i] : NULL;
        const float *x_batch = x ? x[i] : NULL;

        sgemv_ref(trans, m, n, alpha, a_batch, lda, x_batch, incx, beta, y[i], incy);
    }
}
FBR_EXPORT void sgemv_batch_(char *trans, int *m, int *n, float *alpha,
                  const float **a, int *lda, const float **x, int *incx,
                  float *beta, float **y, int *incy, int *batch_count) {
    sgemv_batch(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy, *batch_count);
}
FBR_EXPORT void cblas_sgemv_batch(char trans, int m, int n, float alpha,
                       const float **a, int lda, const float **x, int incx,
                       float beta, float **y, int incy, int batch_count) {
    sgemv_batch(trans, m, n, alpha, a, lda, x, incx, beta, y, incy, batch_count);
}

FBR_EXPORT void sgemv_batch_strided(char trans, int m, int n, float alpha,
                         const float *a, int lda, long long stridea,
                         const float *x, int incx, long long stridex,
                         float beta, float *y, int incy, long long stridey,
                         int batch_count) {
    if (!y || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float *a_batch = a ? a + (long long)i * stridea : NULL;
        const float *x_batch = x ? x + (long long)i * stridex : NULL;

        sgemv_ref(trans, m, n, alpha, a_batch, lda, x_batch, incx, beta, y + (long long)i * stridey, incy);
    }
}
FBR_EXPORT void sgemv_batch_strided_(char *trans, int *m, int *n, float *alpha,
                          const float *a, int *lda, long long *stridea,
                          const float *x, int *incx, long long *stridex,
                          float *beta, float *y, int *incy, long long *stridey,
                          int *batch_count) {
    sgemv_batch_strided(*trans, *m, *n, *alpha, a, *lda, *stridea, x, *incx,
                        *stridex, *beta, y, *incy, *stridey, *batch_count);
}
FBR_EXPORT void cblas_sgemv_batch_strided(char trans, int m, int n, float alpha,
                               const float *a, int lda, long long stridea,
                               const float *x, int incx, long long stridex,
                               float beta, float *y, int incy, long long stridey,
                               int batch_count) {
    sgemv_batch_strided(trans, m, n, alpha, a, lda, stridea, x, incx, stridex,
                        beta, y, incy, stridey, batch_count);
}

/* ---------- double-precision batch ---------------------------------------- */

FBR_EXPORT void dgemv_batch(char trans, int m, int n, double alpha,
                 const double **a, int lda, const double **x, int incx,
                 double beta, double **y, int incy, int batch_count) {
    if (!y || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double *a_batch = a ? a[i] : NULL;
        const double *x_batch = x ? x[i] : NULL;

        dgemv_ref(trans, m, n, alpha, a_batch, lda, x_batch, incx, beta, y[i], incy);
    }
}
FBR_EXPORT void dgemv_batch_(char *trans, int *m, int *n, double *alpha,
                  const double **a, int *lda, const double **x, int *incx,
                  double *beta, double **y, int *incy, int *batch_count) {
    dgemv_batch(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy, *batch_count);
}
FBR_EXPORT void cblas_dgemv_batch(char trans, int m, int n, double alpha,
                       const double **a, int lda, const double **x, int incx,
                       double beta, double **y, int incy, int batch_count) {
    dgemv_batch(trans, m, n, alpha, a, lda, x, incx, beta, y, incy, batch_count);
}

FBR_EXPORT void dgemv_batch_strided(char trans, int m, int n, double alpha,
                         const double *a, int lda, long long stridea,
                         const double *x, int incx, long long stridex,
                         double beta, double *y, int incy, long long stridey,
                         int batch_count) {
    if (!y || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double *a_batch = a ? a + (long long)i * stridea : NULL;
        const double *x_batch = x ? x + (long long)i * stridex : NULL;

        dgemv_ref(trans, m, n, alpha, a_batch, lda, x_batch, incx, beta, y + (long long)i * stridey, incy);
    }
}
FBR_EXPORT void dgemv_batch_strided_(char *trans, int *m, int *n, double *alpha,
                          const double *a, int *lda, long long *stridea,
                          const double *x, int *incx, long long *stridex,
                          double *beta, double *y, int *incy, long long *stridey,
                          int *batch_count) {
    dgemv_batch_strided(*trans, *m, *n, *alpha, a, *lda, *stridea, x, *incx,
                        *stridex, *beta, y, *incy, *stridey, *batch_count);
}
FBR_EXPORT void cblas_dgemv_batch_strided(char trans, int m, int n, double alpha,
                               const double *a, int lda, long long stridea,
                               const double *x, int incx, long long stridex,
                               double beta, double *y, int incy, long long stridey,
                               int batch_count) {
    dgemv_batch_strided(trans, m, n, alpha, a, lda, stridea, x, incx, stridex,
                        beta, y, incy, stridey, batch_count);
}

/* ---------- complex single-precision batch --------------------------------- */

FBR_EXPORT void cgemv_batch(char trans, int m, int n, float _Complex alpha,
                 const float _Complex **a, int lda, const float _Complex **x, int incx,
                 float _Complex beta, float _Complex **y, int incy, int batch_count) {
    if (!y || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float _Complex *a_batch = a ? a[i] : NULL;
        const float _Complex *x_batch = x ? x[i] : NULL;

        cgemv_ref(trans, m, n, alpha, a_batch, lda, x_batch, incx, beta, y[i], incy);
    }
}
FBR_EXPORT void cgemv_batch_(char *trans, int *m, int *n, float _Complex *alpha,
                  const float _Complex **a, int *lda, const float _Complex **x, int *incx,
                  float _Complex *beta, float _Complex **y, int *incy, int *batch_count) {
    cgemv_batch(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy, *batch_count);
}
FBR_EXPORT void cblas_cgemv_batch(char trans, int m, int n, float _Complex alpha,
                       const float _Complex **a, int lda, const float _Complex **x, int incx,
                       float _Complex beta, float _Complex **y, int incy, int batch_count) {
    cgemv_batch(trans, m, n, alpha, a, lda, x, incx, beta, y, incy, batch_count);
}

FBR_EXPORT void cgemv_batch_strided(char trans, int m, int n, float _Complex alpha,
                         const float _Complex *a, int lda, long long stridea,
                         const float _Complex *x, int incx, long long stridex,
                         float _Complex beta, float _Complex *y, int incy, long long stridey,
                         int batch_count) {
    if (!y || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float _Complex *a_batch = a ? a + (long long)i * stridea : NULL;
        const float _Complex *x_batch = x ? x + (long long)i * stridex : NULL;

        cgemv_ref(trans, m, n, alpha, a_batch, lda, x_batch, incx, beta, y + (long long)i * stridey, incy);
    }
}
FBR_EXPORT void cgemv_batch_strided_(char *trans, int *m, int *n, float _Complex *alpha,
                          const float _Complex *a, int *lda, long long *stridea,
                          const float _Complex *x, int *incx, long long *stridex,
                          float _Complex *beta, float _Complex *y, int *incy, long long *stridey,
                          int *batch_count) {
    cgemv_batch_strided(*trans, *m, *n, *alpha, a, *lda, *stridea, x, *incx,
                        *stridex, *beta, y, *incy, *stridey, *batch_count);
}
FBR_EXPORT void cblas_cgemv_batch_strided(char trans, int m, int n, float _Complex alpha,
                               const float _Complex *a, int lda, long long stridea,
                               const float _Complex *x, int incx, long long stridex,
                               float _Complex beta, float _Complex *y, int incy, long long stridey,
                               int batch_count) {
    cgemv_batch_strided(trans, m, n, alpha, a, lda, stridea, x, incx, stridex,
                        beta, y, incy, stridey, batch_count);
}

/* ---------- complex double-precision batch --------------------------------- */

FBR_EXPORT void zgemv_batch(char trans, int m, int n, double _Complex alpha,
                 const double _Complex **a, int lda, const double _Complex **x, int incx,
                 double _Complex beta, double _Complex **y, int incy, int batch_count) {
    if (!y || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double _Complex *a_batch = a ? a[i] : NULL;
        const double _Complex *x_batch = x ? x[i] : NULL;

        zgemv_ref(trans, m, n, alpha, a_batch, lda, x_batch, incx, beta, y[i], incy);
    }
}
FBR_EXPORT void zgemv_batch_(char *trans, int *m, int *n, double _Complex *alpha,
                  const double _Complex **a, int *lda, const double _Complex **x, int *incx,
                  double _Complex *beta, double _Complex **y, int *incy, int *batch_count) {
    zgemv_batch(*trans, *m, *n, *alpha, a, *lda, x, *incx, *beta, y, *incy, *batch_count);
}
FBR_EXPORT void cblas_zgemv_batch(char trans, int m, int n, double _Complex alpha,
                       const double _Complex **a, int lda, const double _Complex **x, int incx,
                       double _Complex beta, double _Complex **y, int incy, int batch_count) {
    zgemv_batch(trans, m, n, alpha, a, lda, x, incx, beta, y, incy, batch_count);
}

FBR_EXPORT void zgemv_batch_strided(char trans, int m, int n, double _Complex alpha,
                         const double _Complex *a, int lda, long long stridea,
                         const double _Complex *x, int incx, long long stridex,
                         double _Complex beta, double _Complex *y, int incy, long long stridey,
                         int batch_count) {
    if (!y || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double _Complex *a_batch = a ? a + (long long)i * stridea : NULL;
        const double _Complex *x_batch = x ? x + (long long)i * stridex : NULL;

        zgemv_ref(trans, m, n, alpha, a_batch, lda, x_batch, incx, beta, y + (long long)i * stridey, incy);
    }
}
FBR_EXPORT void zgemv_batch_strided_(char *trans, int *m, int *n, double _Complex *alpha,
                          const double _Complex *a, int *lda, long long *stridea,
                          const double _Complex *x, int *incx, long long *stridex,
                          double _Complex *beta, double _Complex *y, int *incy, long long *stridey,
                          int *batch_count) {
    zgemv_batch_strided(*trans, *m, *n, *alpha, a, *lda, *stridea, x, *incx,
                        *stridex, *beta, y, *incy, *stridey, *batch_count);
}
FBR_EXPORT void cblas_zgemv_batch_strided(char trans, int m, int n, double _Complex alpha,
                               const double _Complex *a, int lda, long long stridea,
                               const double _Complex *x, int incx, long long stridex,
                               double _Complex beta, double _Complex *y, int incy, long long stridey,
                               int batch_count) {
    zgemv_batch_strided(trans, m, n, alpha, a, lda, stridea, x, incx, stridex,
                        beta, y, incy, stridey, batch_count);
}

/* =========================================================================
 * TRSM batch - batched triangular solve with multiple right-hand sides
 * ========================================================================= */

FBR_EXPORT void strsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                 float alpha, const float **a, int lda, float **b, int ldb,
                 int batch_count) {
    if (!b || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float *a_batch = a ? a[i] : NULL;
        float *b_batch = b[i];

        strsm_ref(side, uplo, trans, diag, m, n, alpha, a_batch, lda, b_batch, ldb);
    }
}
FBR_EXPORT void strsm_batch_(char *side, char *uplo, char *trans, char *diag, int *m, int *n,
                  float *alpha, const float **a, int *lda, float **b, int *ldb, int *batch_count) {
    strsm_batch(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb, *batch_count);
}
FBR_EXPORT void cblas_strsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                       float alpha, const float **a, int lda, float **b, int ldb, int batch_count) {
    strsm_batch(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb, batch_count);
}
FBR_EXPORT void strsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                         float alpha, const float *a, int lda, long long stridea,
                         float *b, int ldb, long long strideb, int batch_count) {
    if (!b || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float *a_batch = a ? a + (long long)i * stridea : NULL;

        strsm_ref(side, uplo, trans, diag, m, n, alpha, a_batch, lda, b + (long long)i * strideb, ldb);
    }
}
FBR_EXPORT void strsm_batch_strided_(char *side, char *uplo, char *trans, char *diag, int *m, int *n,
                          float *alpha, const float *a, int *lda, long long *stridea,
                          float *b, int *ldb, long long *strideb, int *batch_count) {
    strsm_batch_strided(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, *stridea,
                        b, *ldb, *strideb, *batch_count);
}
FBR_EXPORT void cblas_strsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                               float alpha, const float *a, int lda, long long stridea,
                               float *b, int ldb, long long strideb, int batch_count) {
    strsm_batch_strided(side, uplo, trans, diag, m, n, alpha, a, lda, stridea, b, ldb, strideb, batch_count);
}

FBR_EXPORT void dtrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                 double alpha, const double **a, int lda, double **b, int ldb, int batch_count) {
    if (!b || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double *a_batch = a ? a[i] : NULL;
        double *b_batch = b[i];

        dtrsm_ref(side, uplo, trans, diag, m, n, alpha, a_batch, lda, b_batch, ldb);
    }
}
FBR_EXPORT void dtrsm_batch_(char *side, char *uplo, char *trans, char *diag, int *m, int *n,
                  double *alpha, const double **a, int *lda, double **b, int *ldb, int *batch_count) {
    dtrsm_batch(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb, *batch_count);
}
FBR_EXPORT void cblas_dtrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                       double alpha, const double **a, int lda, double **b, int ldb, int batch_count) {
    dtrsm_batch(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb, batch_count);
}
FBR_EXPORT void dtrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                         double alpha, const double *a, int lda, long long stridea,
                         double *b, int ldb, long long strideb, int batch_count) {
    if (!b || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double *a_batch = a ? a + (long long)i * stridea : NULL;

        dtrsm_ref(side, uplo, trans, diag, m, n, alpha, a_batch, lda, b + (long long)i * strideb, ldb);
    }
}
FBR_EXPORT void dtrsm_batch_strided_(char *side, char *uplo, char *trans, char *diag, int *m, int *n,
                          double *alpha, const double *a, int *lda, long long *stridea,
                          double *b, int *ldb, long long *strideb, int *batch_count) {
    dtrsm_batch_strided(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, *stridea,
                        b, *ldb, *strideb, *batch_count);
}
FBR_EXPORT void cblas_dtrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                               double alpha, const double *a, int lda, long long stridea,
                               double *b, int ldb, long long strideb, int batch_count) {
    dtrsm_batch_strided(side, uplo, trans, diag, m, n, alpha, a, lda, stridea, b, ldb, strideb, batch_count);
}

FBR_EXPORT void ctrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                 float _Complex alpha, const float _Complex **a, int lda,
                 float _Complex **b, int ldb, int batch_count) {
    if (!b || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float _Complex *a_batch = a ? a[i] : NULL;
        float _Complex *b_batch = b[i];

        ctrsm_ref(side, uplo, trans, diag, m, n, alpha, a_batch, lda, b_batch, ldb);
    }
}
FBR_EXPORT void ctrsm_batch_(char *side, char *uplo, char *trans, char *diag, int *m, int *n,
                  float _Complex *alpha, const float _Complex **a, int *lda,
                  float _Complex **b, int *ldb, int *batch_count) {
    ctrsm_batch(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb, *batch_count);
}
FBR_EXPORT void cblas_ctrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                       float _Complex alpha, const float _Complex **a, int lda,
                       float _Complex **b, int ldb, int batch_count) {
    ctrsm_batch(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb, batch_count);
}
FBR_EXPORT void ctrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                         float _Complex alpha, const float _Complex *a, int lda, long long stridea,
                         float _Complex *b, int ldb, long long strideb, int batch_count) {
    if (!b || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float _Complex *a_batch = a ? a + (long long)i * stridea : NULL;

        ctrsm_ref(side, uplo, trans, diag, m, n, alpha, a_batch, lda, b + (long long)i * strideb, ldb);
    }
}
FBR_EXPORT void ctrsm_batch_strided_(char *side, char *uplo, char *trans, char *diag, int *m, int *n,
                          float _Complex *alpha, const float _Complex *a, int *lda, long long *stridea,
                          float _Complex *b, int *ldb, long long *strideb, int *batch_count) {
    ctrsm_batch_strided(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, *stridea,
                        b, *ldb, *strideb, *batch_count);
}
FBR_EXPORT void cblas_ctrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                               float _Complex alpha, const float _Complex *a, int lda, long long stridea,
                               float _Complex *b, int ldb, long long strideb, int batch_count) {
    ctrsm_batch_strided(side, uplo, trans, diag, m, n, alpha, a, lda, stridea, b, ldb, strideb, batch_count);
}

FBR_EXPORT void ztrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                 double _Complex alpha, const double _Complex **a, int lda,
                 double _Complex **b, int ldb, int batch_count) {
    if (!b || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double _Complex *a_batch = a ? a[i] : NULL;
        double _Complex *b_batch = b[i];

        ztrsm_ref(side, uplo, trans, diag, m, n, alpha, a_batch, lda, b_batch, ldb);
    }
}
FBR_EXPORT void ztrsm_batch_(char *side, char *uplo, char *trans, char *diag, int *m, int *n,
                  double _Complex *alpha, const double _Complex **a, int *lda,
                  double _Complex **b, int *ldb, int *batch_count) {
    ztrsm_batch(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, b, *ldb, *batch_count);
}
FBR_EXPORT void cblas_ztrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                       double _Complex alpha, const double _Complex **a, int lda,
                       double _Complex **b, int ldb, int batch_count) {
    ztrsm_batch(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb, batch_count);
}
FBR_EXPORT void ztrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                         double _Complex alpha, const double _Complex *a, int lda, long long stridea,
                         double _Complex *b, int ldb, long long strideb, int batch_count) {
    if (!b || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double _Complex *a_batch = a ? a + (long long)i * stridea : NULL;

        ztrsm_ref(side, uplo, trans, diag, m, n, alpha, a_batch, lda, b + (long long)i * strideb, ldb);
    }
}
FBR_EXPORT void ztrsm_batch_strided_(char *side, char *uplo, char *trans, char *diag, int *m, int *n,
                          double _Complex *alpha, const double _Complex *a, int *lda, long long *stridea,
                          double _Complex *b, int *ldb, long long *strideb, int *batch_count) {
    ztrsm_batch_strided(*side, *uplo, *trans, *diag, *m, *n, *alpha, a, *lda, *stridea,
                        b, *ldb, *strideb, *batch_count);
}
FBR_EXPORT void cblas_ztrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                               double _Complex alpha, const double _Complex *a, int lda, long long stridea,
                               double _Complex *b, int ldb, long long strideb, int batch_count) {
    ztrsm_batch_strided(side, uplo, trans, diag, m, n, alpha, a, lda, stridea, b, ldb, strideb, batch_count);
}

/* =========================================================================
 * SYMM batch - batched symmetric matrix-matrix multiply
 * ========================================================================= */

FBR_EXPORT void ssymm_batch(char side, char uplo, int m, int n, float alpha,
                 const float **a, int lda, const float **b, int ldb,
                 float beta, float **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float *a_batch = a ? a[i] : NULL;
        const float *b_batch = b ? b[i] : NULL;

        ssymm_ref(side, uplo, m, n, alpha, a_batch, lda, b_batch, ldb, beta, c[i], ldc);
    }
}
FBR_EXPORT void ssymm_batch_(char *side, char *uplo, int *m, int *n, float *alpha,
                  const float **a, int *lda, const float **b, int *ldb,
                  float *beta, float **c, int *ldc, int *batch_count) {
    ssymm_batch(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_ssymm_batch(char side, char uplo, int m, int n, float alpha,
                       const float **a, int lda, const float **b, int ldb,
                       float beta, float **c, int ldc, int batch_count) {
    ssymm_batch(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void dsymm_batch(char side, char uplo, int m, int n, double alpha,
                 const double **a, int lda, const double **b, int ldb,
                 double beta, double **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double *a_batch = a ? a[i] : NULL;
        const double *b_batch = b ? b[i] : NULL;

        dsymm_ref(side, uplo, m, n, alpha, a_batch, lda, b_batch, ldb, beta, c[i], ldc);
    }
}
FBR_EXPORT void dsymm_batch_(char *side, char *uplo, int *m, int *n, double *alpha,
                  const double **a, int *lda, const double **b, int *ldb,
                  double *beta, double **c, int *ldc, int *batch_count) {
    dsymm_batch(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_dsymm_batch(char side, char uplo, int m, int n, double alpha,
                       const double **a, int lda, const double **b, int ldb,
                       double beta, double **c, int ldc, int batch_count) {
    dsymm_batch(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void csymm_batch(char side, char uplo, int m, int n, float _Complex alpha,
                 const float _Complex **a, int lda, const float _Complex **b, int ldb,
                 float _Complex beta, float _Complex **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float _Complex *a_batch = a ? a[i] : NULL;
        const float _Complex *b_batch = b ? b[i] : NULL;

        csymm_ref(side, uplo, m, n, alpha, a_batch, lda, b_batch, ldb, beta, c[i], ldc);
    }
}
FBR_EXPORT void csymm_batch_(char *side, char *uplo, int *m, int *n, float _Complex *alpha,
                  const float _Complex **a, int *lda, const float _Complex **b, int *ldb,
                  float _Complex *beta, float _Complex **c, int *ldc, int *batch_count) {
    csymm_batch(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_csymm_batch(char side, char uplo, int m, int n, float _Complex alpha,
                       const float _Complex **a, int lda, const float _Complex **b, int ldb,
                       float _Complex beta, float _Complex **c, int ldc, int batch_count) {
    csymm_batch(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void zsymm_batch(char side, char uplo, int m, int n, double _Complex alpha,
                 const double _Complex **a, int lda, const double _Complex **b, int ldb,
                 double _Complex beta, double _Complex **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double _Complex *a_batch = a ? a[i] : NULL;
        const double _Complex *b_batch = b ? b[i] : NULL;

        zsymm_ref(side, uplo, m, n, alpha, a_batch, lda, b_batch, ldb, beta, c[i], ldc);
    }
}
FBR_EXPORT void zsymm_batch_(char *side, char *uplo, int *m, int *n, double _Complex *alpha,
                  const double _Complex **a, int *lda, const double _Complex **b, int *ldb,
                  double _Complex *beta, double _Complex **c, int *ldc, int *batch_count) {
    zsymm_batch(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_zsymm_batch(char side, char uplo, int m, int n, double _Complex alpha,
                       const double _Complex **a, int lda, const double _Complex **b, int ldb,
                       double _Complex beta, double _Complex **c, int ldc, int batch_count) {
    zsymm_batch(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

/* =========================================================================
 * SYRK batch - batched symmetric rank-k update
 * ========================================================================= */

FBR_EXPORT void ssyrk_batch(char uplo, char trans, int n, int k, float alpha,
                 const float **a, int lda, float beta, float **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float *a_batch = a ? a[i] : NULL;

        ssyrk_ref(uplo, trans, n, k, alpha, a_batch, lda, beta, c[i], ldc);
    }
}
FBR_EXPORT void ssyrk_batch_(char *uplo, char *trans, int *n, int *k, float *alpha,
                  const float **a, int *lda, float *beta, float **c, int *ldc, int *batch_count) {
    ssyrk_batch(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_ssyrk_batch(char uplo, char trans, int n, int k, float alpha,
                       const float **a, int lda, float beta, float **c, int ldc, int batch_count) {
    ssyrk_batch(uplo, trans, n, k, alpha, a, lda, beta, c, ldc, batch_count);
}

FBR_EXPORT void dsyrk_batch(char uplo, char trans, int n, int k, double alpha,
                 const double **a, int lda, double beta, double **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double *a_batch = a ? a[i] : NULL;

        dsyrk_ref(uplo, trans, n, k, alpha, a_batch, lda, beta, c[i], ldc);
    }
}
FBR_EXPORT void dsyrk_batch_(char *uplo, char *trans, int *n, int *k, double *alpha,
                  const double **a, int *lda, double *beta, double **c, int *ldc, int *batch_count) {
    dsyrk_batch(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_dsyrk_batch(char uplo, char trans, int n, int k, double alpha,
                       const double **a, int lda, double beta, double **c, int ldc, int batch_count) {
    dsyrk_batch(uplo, trans, n, k, alpha, a, lda, beta, c, ldc, batch_count);
}

FBR_EXPORT void csyrk_batch(char uplo, char trans, int n, int k, float _Complex alpha,
                 const float _Complex **a, int lda, float _Complex beta,
                 float _Complex **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float _Complex *a_batch = a ? a[i] : NULL;

        csyrk_ref(uplo, trans, n, k, alpha, a_batch, lda, beta, c[i], ldc);
    }
}
FBR_EXPORT void csyrk_batch_(char *uplo, char *trans, int *n, int *k, float _Complex *alpha,
                  const float _Complex **a, int *lda, float _Complex *beta,
                  float _Complex **c, int *ldc, int *batch_count) {
    csyrk_batch(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_csyrk_batch(char uplo, char trans, int n, int k, float _Complex alpha,
                       const float _Complex **a, int lda, float _Complex beta,
                       float _Complex **c, int ldc, int batch_count) {
    csyrk_batch(uplo, trans, n, k, alpha, a, lda, beta, c, ldc, batch_count);
}

FBR_EXPORT void zsyrk_batch(char uplo, char trans, int n, int k, double _Complex alpha,
                 const double _Complex **a, int lda, double _Complex beta,
                 double _Complex **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double _Complex *a_batch = a ? a[i] : NULL;

        zsyrk_ref(uplo, trans, n, k, alpha, a_batch, lda, beta, c[i], ldc);
    }
}
FBR_EXPORT void zsyrk_batch_(char *uplo, char *trans, int *n, int *k, double _Complex *alpha,
                  const double _Complex **a, int *lda, double _Complex *beta,
                  double _Complex **c, int *ldc, int *batch_count) {
    zsyrk_batch(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_zsyrk_batch(char uplo, char trans, int n, int k, double _Complex alpha,
                       const double _Complex **a, int lda, double _Complex beta,
                       double _Complex **c, int ldc, int batch_count) {
    zsyrk_batch(uplo, trans, n, k, alpha, a, lda, beta, c, ldc, batch_count);
}

/* =========================================================================
 * SYR2K batch - batched symmetric rank-2k update
 * ========================================================================= */

FBR_EXPORT void ssyr2k_batch(char uplo, char trans, int n, int k, float alpha,
                  const float **a, int lda, const float **b, int ldb,
                  float beta, float **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float *a_batch = a ? a[i] : NULL;
        const float *b_batch = b ? b[i] : NULL;

        ssyr2k_ref(uplo, trans, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c[i], ldc);
    }
}
FBR_EXPORT void ssyr2k_batch_(char *uplo, char *trans, int *n, int *k, float *alpha,
                   const float **a, int *lda, const float **b, int *ldb,
                   float *beta, float **c, int *ldc, int *batch_count) {
    ssyr2k_batch(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_ssyr2k_batch(char uplo, char trans, int n, int k, float alpha,
                        const float **a, int lda, const float **b, int ldb,
                        float beta, float **c, int ldc, int batch_count) {
    ssyr2k_batch(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void dsyr2k_batch(char uplo, char trans, int n, int k, double alpha,
                  const double **a, int lda, const double **b, int ldb,
                  double beta, double **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double *a_batch = a ? a[i] : NULL;
        const double *b_batch = b ? b[i] : NULL;

        dsyr2k_ref(uplo, trans, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c[i], ldc);
    }
}
FBR_EXPORT void dsyr2k_batch_(char *uplo, char *trans, int *n, int *k, double *alpha,
                   const double **a, int *lda, const double **b, int *ldb,
                   double *beta, double **c, int *ldc, int *batch_count) {
    dsyr2k_batch(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_dsyr2k_batch(char uplo, char trans, int n, int k, double alpha,
                        const double **a, int lda, const double **b, int ldb,
                        double beta, double **c, int ldc, int batch_count) {
    dsyr2k_batch(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void csyr2k_batch(char uplo, char trans, int n, int k, float _Complex alpha,
                  const float _Complex **a, int lda, const float _Complex **b, int ldb,
                  float _Complex beta, float _Complex **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const float _Complex *a_batch = a ? a[i] : NULL;
        const float _Complex *b_batch = b ? b[i] : NULL;

        csyr2k_ref(uplo, trans, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c[i], ldc);
    }
}
FBR_EXPORT void csyr2k_batch_(char *uplo, char *trans, int *n, int *k, float _Complex *alpha,
                   const float _Complex **a, int *lda, const float _Complex **b, int *ldb,
                   float _Complex *beta, float _Complex **c, int *ldc, int *batch_count) {
    csyr2k_batch(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_csyr2k_batch(char uplo, char trans, int n, int k, float _Complex alpha,
                        const float _Complex **a, int lda, const float _Complex **b, int ldb,
                        float _Complex beta, float _Complex **c, int ldc, int batch_count) {
    csyr2k_batch(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void zsyr2k_batch(char uplo, char trans, int n, int k, double _Complex alpha,
                  const double _Complex **a, int lda, const double _Complex **b, int ldb,
                  double _Complex beta, double _Complex **c, int ldc, int batch_count) {
    if (!c || batch_count <= 0) {
        return;
    }

    for (int i = 0; i < batch_count; i++) {
        const double _Complex *a_batch = a ? a[i] : NULL;
        const double _Complex *b_batch = b ? b[i] : NULL;

        zsyr2k_ref(uplo, trans, n, k, alpha, a_batch, lda, b_batch, ldb, beta, c[i], ldc);
    }
}
FBR_EXPORT void zsyr2k_batch_(char *uplo, char *trans, int *n, int *k, double _Complex *alpha,
                   const double _Complex **a, int *lda, const double _Complex **b, int *ldb,
                   double _Complex *beta, double _Complex **c, int *ldc, int *batch_count) {
    zsyr2k_batch(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc, *batch_count);
}
FBR_EXPORT void cblas_zsyr2k_batch(char uplo, char trans, int n, int k, double _Complex alpha,
                        const double _Complex **a, int lda, const double _Complex **b, int ldb,
                        double _Complex beta, double _Complex **c, int ldc, int batch_count) {
    zsyr2k_batch(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

/* =========================================================================
 * Mixed-Precision GEMM extensions (cblas_gemm_bf16bf16f32, etc.)
 * =========================================================================
 * Conversion helpers for extended precision types.
 * All BF16/FP16 inputs are uint16_t; FP8 inputs are uint8_t; INT8 are int8_t.
 * ========================================================================= */

static float ext_bf16_to_f32(uint16_t v) {
    uint32_t u = (uint32_t)v << 16;
    float f;
    memcpy(&f, &u, sizeof f);
    return f;
}

static float ext_fp16_to_f32(uint16_t h) {
    uint32_t sign = (uint32_t)(h >> 15) & 1u;
    uint32_t exp  = (h >> 10) & 0x1Fu;
    uint32_t mant = h & 0x3FFu;
    uint32_t r;
    if (exp == 0u) {
        if (mant == 0u) { r = sign << 31; }
        else {
            /* subnormal FP16 → normalised FP32 */
            exp = 1u;
            while (!(mant & 0x400u)) { mant <<= 1; exp--; }
            mant &= 0x3FFu;
            r = (sign << 31) | ((exp + 127u - 15u) << 23) | (mant << 13);
        }
    } else if (exp == 31u) {
        r = (sign << 31) | 0x7F800000u | (mant << 13);   /* inf or NaN */
    } else {
        r = (sign << 31) | ((exp + 127u - 15u) << 23) | (mant << 13);
    }
    float f;
    memcpy(&f, &r, sizeof f);
    return f;
}

/* FP8 E4M3 (NV format: 1s 4e 3m, bias=7, no infinities, NaN=0x7F or 0xFF) */
static float ext_fp8_e4m3_to_f32(uint8_t v) {
    int sign = (v >> 7) & 1;
    int exp  = (v >> 3) & 0xF;
    int mant = v & 0x7;
    if (exp == 0xF && mant != 0) return 0.0f / 0.0f;  /* NaN */
    float val = (exp == 0)
        ? (float)mant * ldexpf(1.0f, -9)                        /* subnormal: mant × 2^{-9} */
        : ldexpf((float)(8 + mant) * (1.0f / 8.0f), exp - 7);  /* normal */
    return sign ? -val : val;
}

/* FP8 E5M2 (1s 5e 2m, bias=15, has infinities and NaN) */
static float ext_fp8_e5m2_to_f32(uint8_t v) {
    int sign = (v >> 7) & 1;
    int exp  = (v >> 2) & 0x1F;
    int mant = v & 0x3;
    if (exp == 0x1F) {
        if (mant == 0) return sign ? -1.0f / 0.0f : 1.0f / 0.0f;  /* ±Inf */
        return 0.0f / 0.0f;                                         /* NaN */
    }
    float val = (exp == 0)
        ? (float)mant * ldexpf(1.0f, -16)                            /* subnormal */
        : ldexpf((float)(4 + mant) * (1.0f / 4.0f), exp - 15);      /* normal */
    return sign ? -val : val;
}

/* Internal scratch-pad GEMM (col-major, same convention as sgemm_ref) that
 * operates on a pre-converted float copy.  Avoids linking against the L3
 * sgemm_ref so we have no circular dependencies in this translation unit. */
static void ext_sgemm(char ta, char tb, int m, int n, int k,
                      float alpha, const float *a, int lda,
                      const float *b, int ldb,
                      float beta, float *c, int ldc) {
    /* Delegate to the real sgemm_ref declared in blas_l3_reference.h */
    sgemm_ref(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

/* Allocate a float copy of a col-major uint16_t matrix (bf16 or fp16).
 * Returns NULL on allocation failure.  Caller must free(). */
static float *convert_u16_to_f32(const uint16_t *src, int rows, int cols, int ld,
                                  int is_bf16) {
    float *dst = (float *)malloc((size_t)ld * (size_t)cols * sizeof(float));
    if (!dst) return NULL;
    for (int j = 0; j < cols; j++)
        for (int i = 0; i < ld; i++)
            dst[j * ld + i] = is_bf16
                ? ext_bf16_to_f32(src[j * ld + i])
                : ext_fp16_to_f32(src[j * ld + i]);
    (void)rows;
    return dst;
}

/* Same for uint8_t FP8 input (e4m3 or e5m2). */
static float *convert_u8_to_f32_fp8(const uint8_t *src, int rows, int cols, int ld,
                                     int is_e4m3) {
    float *dst = (float *)malloc((size_t)ld * (size_t)cols * sizeof(float));
    if (!dst) return NULL;
    for (int j = 0; j < cols; j++)
        for (int i = 0; i < ld; i++)
            dst[j * ld + i] = is_e4m3
                ? ext_fp8_e4m3_to_f32(src[j * ld + i])
                : ext_fp8_e5m2_to_f32(src[j * ld + i]);
    (void)rows;
    return dst;
}

/* -------------------------------------------------------------------------
 * cblas_gemm_bf16bf16f32 — BF16 inputs, FP32 output
 * order: CblasRowMajor=101, CblasColMajor=102  (we honour col-major convention
 * by ignoring row-major — same approach as cblas_sgemm_compute in this file)
 * -------------------------------------------------------------------------*/
FBR_EXPORT void cblas_gemm_bf16bf16f32(int order,
                             int transa, int transb,
                             int m, int n, int k,
                             float alpha,
                             const uint16_t *a, int lda,
                             const uint16_t *b, int ldb,
                             float beta, float *c, int ldc) {
    (void)order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);

    if (m <= 0 || n <= 0 || !c || ldc < m) {
        return;
    }

    int ka = (ta == 'N') ? k : m;
    int kb = (tb == 'N') ? n : k;
    float *af = convert_u16_to_f32(a, m, ka, lda, /*bf16*/1);
    float *bf = convert_u16_to_f32(b, kb, n, ldb, /*bf16*/1);
    if (af && bf) ext_sgemm(ta, tb, m, n, k, alpha, af, lda, bf, ldb, beta, c, ldc);
    free(af); free(bf);
}

/* -------------------------------------------------------------------------
 * cblas_gemm_f16f16f32 — FP16 inputs, FP32 output
 * -------------------------------------------------------------------------*/
FBR_EXPORT void cblas_gemm_f16f16f32(int order,
                           int transa, int transb,
                           int m, int n, int k,
                           float alpha,
                           const uint16_t *a, int lda,
                           const uint16_t *b, int ldb,
                           float beta, float *c, int ldc) {
    (void)order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);

    if (m <= 0 || n <= 0 || !c || ldc < m) {
        return;
    }

    int ka = (ta == 'N') ? k : m;
    int kb = (tb == 'N') ? n : k;
    float *af = convert_u16_to_f32(a, m, ka, lda, /*fp16*/0);
    float *bf = convert_u16_to_f32(b, kb, n, ldb, /*fp16*/0);
    if (af && bf) ext_sgemm(ta, tb, m, n, k, alpha, af, lda, bf, ldb, beta, c, ldc);
    free(af); free(bf);
}

/* -------------------------------------------------------------------------
 * cblas_gemm_s8s8s32 — INT8 × INT8 → INT32
 * -------------------------------------------------------------------------*/
FBR_EXPORT void cblas_gemm_s8s8s32(int order,
                         int transa, int transb,
                         int m, int n, int k,
                         float alpha,
                         const int8_t *a, int lda,
                         const int8_t *b, int ldb,
                         float beta, int32_t *c, int ldc) {
    (void)order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);

    if (m <= 0 || n <= 0 || !c || ldc < m) {
        return;
    }

    /* column-major: A is lda×ka, B is ldb×kb */
    int ka = (ta == 'N') ? k : m;
    int kb = (tb == 'N') ? n : k;
    /* Convert A, B to float then compute */
    float *af = (float *)malloc((size_t)lda * (size_t)ka * sizeof(float));
    float *bf = (float *)malloc((size_t)ldb * (size_t)kb * sizeof(float));
    float *cf = (float *)malloc((size_t)ldc * (size_t)n  * sizeof(float));
    if (!af || !bf || !cf) { free(af); free(bf); free(cf); return; }
    for (int i = 0; i < lda * ka; i++) af[i] = (float)a[i];
    for (int i = 0; i < ldb * kb; i++) bf[i] = (float)b[i];
    for (int j = 0; j < n; j++)
        for (int i = 0; i < ldc; i++)
            cf[j * ldc + i] = (float)c[j * ldc + i];
    ext_sgemm(ta, tb, m, n, k, alpha, af, lda, bf, ldb, beta, cf, ldc);
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            c[j * ldc + i] = (int32_t)cf[j * ldc + i];
    free(af); free(bf); free(cf);
}

/* -------------------------------------------------------------------------
 * cblas_gemm_s8u8s32 — INT8 × UINT8 → INT32
 * -------------------------------------------------------------------------*/
FBR_EXPORT void cblas_gemm_s8u8s32(int order,
                         int transa, int transb,
                         int m, int n, int k,
                         float alpha,
                         const int8_t  *a, int lda,
                         const uint8_t *b, int ldb,
                         float beta, int32_t *c, int ldc) {
    (void)order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);

    if (m <= 0 || n <= 0 || !c || ldc < m) {
        return;
    }

    int ka = (ta == 'N') ? k : m;
    int kb = (tb == 'N') ? n : k;
    float *af = (float *)malloc((size_t)lda * (size_t)ka * sizeof(float));
    float *bf = (float *)malloc((size_t)ldb * (size_t)kb * sizeof(float));
    float *cf = (float *)malloc((size_t)ldc * (size_t)n  * sizeof(float));
    if (!af || !bf || !cf) { free(af); free(bf); free(cf); return; }
    for (int i = 0; i < lda * ka; i++) af[i] = (float)a[i];
    for (int i = 0; i < ldb * kb; i++) bf[i] = (float)(uint8_t)b[i];
    for (int j = 0; j < n; j++)
        for (int i = 0; i < ldc; i++)
            cf[j * ldc + i] = (float)c[j * ldc + i];
    ext_sgemm(ta, tb, m, n, k, alpha, af, lda, bf, ldb, beta, cf, ldc);
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            c[j * ldc + i] = (int32_t)cf[j * ldc + i];
    free(af); free(bf); free(cf);
}

/* -------------------------------------------------------------------------
 * cblas_gemm_e4m3e4m3f32 — FP8 E4M3 × FP8 E4M3 → FP32
 * -------------------------------------------------------------------------*/
FBR_EXPORT void cblas_gemm_e4m3e4m3f32(int order,
                              int transa, int transb,
                              int m, int n, int k,
                              float alpha,
                              const uint8_t *a, int lda,
                              const uint8_t *b, int ldb,
                              float beta, float *c, int ldc) {
    (void)order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);

    if (m <= 0 || n <= 0 || !c || ldc < m) {
        return;
    }

    int ka = (ta == 'N') ? k : m;
    int kb = (tb == 'N') ? n : k;
    float *af = convert_u8_to_f32_fp8(a, m, ka, lda, /*e4m3*/1);
    float *bf = convert_u8_to_f32_fp8(b, kb, n, ldb, /*e4m3*/1);
    if (af && bf) ext_sgemm(ta, tb, m, n, k, alpha, af, lda, bf, ldb, beta, c, ldc);
    free(af); free(bf);
}

/* -------------------------------------------------------------------------
 * cblas_gemm_e5m2e5m2f32 — FP8 E5M2 × FP8 E5M2 → FP32
 * -------------------------------------------------------------------------*/
FBR_EXPORT void cblas_gemm_e5m2e5m2f32(int order,
                              int transa, int transb,
                              int m, int n, int k,
                              float alpha,
                              const uint8_t *a, int lda,
                              const uint8_t *b, int ldb,
                              float beta, float *c, int ldc) {
    (void)order;
    char ta = fb_cblas_trans_to_char(transa);
    char tb = fb_cblas_trans_to_char(transb);

    if (m <= 0 || n <= 0 || !c || ldc < m) {
        return;
    }

    int ka = (ta == 'N') ? k : m;
    int kb = (tb == 'N') ? n : k;
    float *af = convert_u8_to_f32_fp8(a, m, ka, lda, /*e5m2*/0);
    float *bf = convert_u8_to_f32_fp8(b, kb, n, ldb, /*e5m2*/0);
    if (af && bf) ext_sgemm(ta, tb, m, n, k, alpha, af, lda, bf, ldb, beta, c, ldc);
    free(af); free(bf);
}

/* -------------------------------------------------------------------------
 * Plain-stem batch GEMM aliases (judge_op_ids.h canonical names)
 * sgemm_batch / dgemm_batch / cgemm_batch / zgemm_batch
 * Same signature as sgemm3m_batch — simple wrappers for consistent naming.
 * ------------------------------------------------------------------------- */

FBR_EXPORT void sgemm_batch(char transa, char transb, int m, int n, int k, float alpha, const float *a, int lda,
                            const float *b, int ldb, float beta, float *c, int ldc, int batch_count) {
    sgemm3m_batch(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void dgemm_batch(char transa, char transb, int m, int n, int k, double alpha, const double *a, int lda,
                            const double *b, int ldb, double beta, double *c, int ldc, int batch_count) {
    dgemm3m_batch(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void cgemm_batch(char transa, char transb, int m, int n, int k, float _Complex alpha,
                            const float _Complex *a, int lda, const float _Complex *b, int ldb, float _Complex beta,
                            float _Complex *c, int ldc, int batch_count) {
    cgemm3m_batch(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}

FBR_EXPORT void zgemm_batch(char transa, char transb, int m, int n, int k, double _Complex alpha,
                            const double _Complex *a, int lda, const double _Complex *b, int ldb, double _Complex beta,
                            double _Complex *c, int ldc, int batch_count) {
    zgemm3m_batch(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, batch_count);
}
