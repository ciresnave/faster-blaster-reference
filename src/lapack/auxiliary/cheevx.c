#include <blas_reference.h>

/* CHEEVX - Selected Hermitian eigenvalues and eigenvectors (complex single).
   Delegates to cheevx_ref (full implementation in drivers). */
extern int cheevx_ref(char jobz, char range, char uplo, int n,
    float _Complex *a, int lda, float vl, float vu, int il, int iu,
    float abstol, int *m, float *w, float _Complex *z, int ldz,
    float _Complex *work, int lwork, int *rwork, int *iwork, int *ifail, int *info);

LAPACK_AUX FBR_EXPORT void cheevx_(const char *jobz, const char *range,
    const char *uplo, int *n, float _Complex *a, int *lda,
    float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
    float *w, float _Complex *z, int *ldz,
    float _Complex *work, int *lwork, float *rwork, int *iwork,
    int *ifail, int *info) {
    int r = cheevx_ref(*jobz, *range, *uplo, *n, a, *lda,
                       *vl, *vu, *il, *iu, *abstol, m, w, z, *ldz,
                       work, *lwork, (int *)rwork, iwork, ifail, info);
    if (r != 0 && *info == 0) *info = r;
}

FBR_EXPORT void cheevx(const char *jobz, const char *range,
    const char *uplo, int *n, float _Complex *a, int *lda,
    float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
    float *w, float _Complex *z, int *ldz,
    float _Complex *work, int *lwork, float *rwork, int *iwork,
    int *ifail, int *info) {
    cheevx_(jobz, range, uplo, n, a, lda, vl, vu, il, iu,
            abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info);
}