/* CPOEVX - compatibility alias to CHEEVX. */
#include <blas_reference.h>

extern void cheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *lda,
                    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
                    int *ldz, float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail, int *info);

LAPACK_KERNEL FBR_EXPORT void cpoevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                                      int *lda, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
                                      float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                                      int *iwork, int *ifail, int *info) {
    cheevx_(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info);
}
