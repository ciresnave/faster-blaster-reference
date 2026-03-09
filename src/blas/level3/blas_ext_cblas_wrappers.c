/* Auto-generated BLAS extension (MKL-compat) cblas_* wrappers */
#include <blas_reference.h>
#include <stddef.h>
#include <stdint.h>

/* cimatcopy */
/* Forward declaration */
extern void cimatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab, int lda,
                      int ldb);
FBR_EXPORT void cblas_cimatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                                int lda, int ldb) {
    cimatcopy(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

/* cimatcopy_batch */
/* Forward declaration */
extern void cimatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                            int lda, int ldb, int batch_size);
FBR_EXPORT void cblas_cimatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                      float _Complex *ab, int lda, int ldb, int batch_size) {
    cimatcopy_batch(ordering, trans, rows, cols, alpha, ab, lda, ldb, batch_size);
}

/* cimatcopy_batch_strided */
/* Forward declaration */
extern void cimatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                    float _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size);
FBR_EXPORT void cblas_cimatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                              float _Complex *ab, int lda, int ldb, long long stride_ab,
                                              int batch_size) {
    cimatcopy_batch_strided(ordering, trans, rows, cols, alpha, ab, lda, ldb, stride_ab, batch_size);
}

/* comatadd */
/* Forward declaration */
extern void comatadd(char ordering, char transa, char transb, int rows, int cols, float _Complex alpha,
                     const float _Complex *a, int lda, float _Complex beta, const float _Complex *b, int ldb,
                     float _Complex *c, int ldc);
FBR_EXPORT void cblas_comatadd(char ordering, char transa, char transb, int rows, int cols, float _Complex alpha,
                               const float _Complex *a, int lda, float _Complex beta, const float _Complex *b, int ldb,
                               float _Complex *c, int ldc) {
    comatadd(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

/* comatcopy */
/* Forward declaration */
extern void comatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                      int lda, float _Complex *b, int ldb);
FBR_EXPORT void cblas_comatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                const float _Complex *a, int lda, float _Complex *b, int ldb) {
    comatcopy(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

/* comatcopy2 */
/* Forward declaration */
extern void comatcopy2(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                       int lda, int stridea, float _Complex *b, int ldb, int strideb);
FBR_EXPORT void cblas_comatcopy2(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                 const float _Complex *a, int lda, int stridea, float _Complex *b, int ldb,
                                 int strideb) {
    comatcopy2(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

/* comatcopy_batch */
/* Forward declaration */
extern void comatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                            const float _Complex *a, int lda, float _Complex *b, int ldb, int batch_size);
FBR_EXPORT void cblas_comatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                      const float _Complex *a, int lda, float _Complex *b, int ldb, int batch_size) {
    comatcopy_batch(ordering, trans, rows, cols, alpha, a, lda, b, ldb, batch_size);
}

/* comatcopy_batch_strided */
/* Forward declaration */
extern void comatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                    const float _Complex *a, int lda, long long stridea, float _Complex *b, int ldb,
                                    long long strideb, int batch_size);
FBR_EXPORT void cblas_comatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                              const float _Complex *a, int lda, long long stridea, float _Complex *b,
                                              int ldb, long long strideb, int batch_size) {
    comatcopy_batch_strided(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb, batch_size);
}

/* dimatcopy */
/* Forward declaration */
extern void dimatcopy(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb);
FBR_EXPORT void cblas_dimatcopy(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                                int ldb) {
    dimatcopy(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

/* dimatcopy_batch */
/* Forward declaration */
extern void dimatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb,
                            int batch_size);
FBR_EXPORT void cblas_dimatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                                      int ldb, int batch_size) {
    dimatcopy_batch(ordering, trans, rows, cols, alpha, ab, lda, ldb, batch_size);
}

/* dimatcopy_batch_strided */
/* Forward declaration */
extern void dimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                                    int ldb, long long stride_ab, int batch_size);
FBR_EXPORT void cblas_dimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, double *ab,
                                              int lda, int ldb, long long stride_ab, int batch_size) {
    dimatcopy_batch_strided(ordering, trans, rows, cols, alpha, ab, lda, ldb, stride_ab, batch_size);
}

/* domatadd */
/* Forward declaration */
extern void domatadd(char ordering, char transa, char transb, int rows, int cols, double alpha, const double *a,
                     int lda, double beta, const double *b, int ldb, double *c, int ldc);
FBR_EXPORT void cblas_domatadd(char ordering, char transa, char transb, int rows, int cols, double alpha,
                               const double *a, int lda, double beta, const double *b, int ldb, double *c, int ldc) {
    domatadd(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

/* domatcopy */
/* Forward declaration */
extern void domatcopy(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda, double *b,
                      int ldb);
FBR_EXPORT void cblas_domatcopy(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                                double *b, int ldb) {
    domatcopy(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

/* domatcopy2 */
/* Forward declaration */
extern void domatcopy2(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                       int stridea, double *b, int ldb, int strideb);
FBR_EXPORT void cblas_domatcopy2(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                                 int stridea, double *b, int ldb, int strideb) {
    domatcopy2(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

/* domatcopy_batch */
/* Forward declaration */
extern void domatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                            double *b, int ldb, int batch_size);
FBR_EXPORT void cblas_domatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, const double *a,
                                      int lda, double *b, int ldb, int batch_size) {
    domatcopy_batch(ordering, trans, rows, cols, alpha, a, lda, b, ldb, batch_size);
}

/* domatcopy_batch_strided */
/* Forward declaration */
extern void domatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, const double *a,
                                    int lda, long long stridea, double *b, int ldb, long long strideb, int batch_size);
FBR_EXPORT void cblas_domatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha,
                                              const double *a, int lda, long long stridea, double *b, int ldb,
                                              long long strideb, int batch_size) {
    domatcopy_batch_strided(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb, batch_size);
}

/* simatcopy */
/* Forward declaration */
extern void simatcopy(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb);
FBR_EXPORT void cblas_simatcopy(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                                int ldb) {
    simatcopy(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

/* simatcopy_batch */
/* Forward declaration */
extern void simatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb,
                            int batch_size);
FBR_EXPORT void cblas_simatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                                      int ldb, int batch_size) {
    simatcopy_batch(ordering, trans, rows, cols, alpha, ab, lda, ldb, batch_size);
}

/* simatcopy_batch_strided */
/* Forward declaration */
extern void simatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                                    int ldb, long long stride_ab, int batch_size);
FBR_EXPORT void cblas_simatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, float *ab,
                                              int lda, int ldb, long long stride_ab, int batch_size) {
    simatcopy_batch_strided(ordering, trans, rows, cols, alpha, ab, lda, ldb, stride_ab, batch_size);
}

/* somatadd */
/* Forward declaration */
extern void somatadd(char ordering, char transa, char transb, int rows, int cols, float alpha, const float *a, int lda,
                     float beta, const float *b, int ldb, float *c, int ldc);
FBR_EXPORT void cblas_somatadd(char ordering, char transa, char transb, int rows, int cols, float alpha, const float *a,
                               int lda, float beta, const float *b, int ldb, float *c, int ldc) {
    somatadd(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

/* somatcopy */
/* Forward declaration */
extern void somatcopy(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda, float *b,
                      int ldb);
FBR_EXPORT void cblas_somatcopy(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                                float *b, int ldb) {
    somatcopy(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

/* somatcopy2 */
/* Forward declaration */
extern void somatcopy2(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda, int stridea,
                       float *b, int ldb, int strideb);
FBR_EXPORT void cblas_somatcopy2(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                                 int stridea, float *b, int ldb, int strideb) {
    somatcopy2(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

/* somatcopy_batch */
/* Forward declaration */
extern void somatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                            float *b, int ldb, int batch_size);
FBR_EXPORT void cblas_somatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, const float *a,
                                      int lda, float *b, int ldb, int batch_size) {
    somatcopy_batch(ordering, trans, rows, cols, alpha, a, lda, b, ldb, batch_size);
}

/* somatcopy_batch_strided */
/* Forward declaration */
extern void somatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                                    long long stridea, float *b, int ldb, long long strideb, int batch_size);
FBR_EXPORT void cblas_somatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha,
                                              const float *a, int lda, long long stridea, float *b, int ldb,
                                              long long strideb, int batch_size) {
    somatcopy_batch_strided(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb, batch_size);
}

/* zimatcopy */
/* Forward declaration */
extern void zimatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab,
                      int lda, int ldb);
FBR_EXPORT void cblas_zimatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                double _Complex *ab, int lda, int ldb) {
    zimatcopy(ordering, trans, rows, cols, alpha, ab, lda, ldb);
}

/* zimatcopy_batch */
/* Forward declaration */
extern void zimatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab,
                            int lda, int ldb, int batch_size);
FBR_EXPORT void cblas_zimatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                      double _Complex *ab, int lda, int ldb, int batch_size) {
    zimatcopy_batch(ordering, trans, rows, cols, alpha, ab, lda, ldb, batch_size);
}

/* zimatcopy_batch_strided */
/* Forward declaration */
extern void zimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                    double _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size);
FBR_EXPORT void cblas_zimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                              double _Complex *ab, int lda, int ldb, long long stride_ab,
                                              int batch_size) {
    zimatcopy_batch_strided(ordering, trans, rows, cols, alpha, ab, lda, ldb, stride_ab, batch_size);
}

/* zomatadd */
/* Forward declaration */
extern void zomatadd(char ordering, char transa, char transb, int rows, int cols, double _Complex alpha,
                     const double _Complex *a, int lda, double _Complex beta, const double _Complex *b, int ldb,
                     double _Complex *c, int ldc);
FBR_EXPORT void cblas_zomatadd(char ordering, char transa, char transb, int rows, int cols, double _Complex alpha,
                               const double _Complex *a, int lda, double _Complex beta, const double _Complex *b,
                               int ldb, double _Complex *c, int ldc) {
    zomatadd(ordering, transa, transb, rows, cols, alpha, a, lda, beta, b, ldb, c, ldc);
}

/* zomatcopy */
/* Forward declaration */
extern void zomatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, const double _Complex *a,
                      int lda, double _Complex *b, int ldb);
FBR_EXPORT void cblas_zomatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                const double _Complex *a, int lda, double _Complex *b, int ldb) {
    zomatcopy(ordering, trans, rows, cols, alpha, a, lda, b, ldb);
}

/* zomatcopy2 */
/* Forward declaration */
extern void zomatcopy2(char ordering, char trans, int rows, int cols, double _Complex alpha, const double _Complex *a,
                       int lda, int stridea, double _Complex *b, int ldb, int strideb);
FBR_EXPORT void cblas_zomatcopy2(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                 const double _Complex *a, int lda, int stridea, double _Complex *b, int ldb,
                                 int strideb) {
    zomatcopy2(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb);
}

/* zomatcopy_batch */
/* Forward declaration */
extern void zomatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                            const double _Complex *a, int lda, double _Complex *b, int ldb, int batch_size);
FBR_EXPORT void cblas_zomatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                      const double _Complex *a, int lda, double _Complex *b, int ldb, int batch_size) {
    zomatcopy_batch(ordering, trans, rows, cols, alpha, a, lda, b, ldb, batch_size);
}

/* zomatcopy_batch_strided */
/* Forward declaration */
extern void zomatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                    const double _Complex *a, int lda, long long stridea, double _Complex *b, int ldb,
                                    long long strideb, int batch_size);
FBR_EXPORT void cblas_zomatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                              const double _Complex *a, int lda, long long stridea, double _Complex *b,
                                              int ldb, long long strideb, int batch_size) {
    zomatcopy_batch_strided(ordering, trans, rows, cols, alpha, a, lda, stridea, b, ldb, strideb, batch_size);
}
