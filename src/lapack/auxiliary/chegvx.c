#include <blas_reference.h>

/* CHEGVX - Generalized Hermitian eigenvalues with range selection (complex single).
   Delegates to chegvx_ref. */
extern int chegvx_ref(int itype, char jobz, char range, char uplo,
    int n, float _Complex *a, int lda, float _Complex *b, int ldb,
    float vl, float vu, int il, int iu, float abstol, int *m, float *w,
    float _Complex *z, int ldz, float _Complex *work, int lwork,
    float *rwork, int *iwork, int *ifail, int *info);

LAPACK_AUX FBR_EXPORT void chegvx_(int *itype, const char *jobz,
    const char *range, const char *uplo, int *n,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
    float *w, float _Complex *z, int *ldz,
    float _Complex *work, int *lwork, float *rwork, int *iwork,
    int *ifail, int *info) {
    int r = chegvx_ref(*itype, *jobz, *range, *uplo, *n, a, *lda, b, *ldb,
                       *vl, *vu, *il, *iu, *abstol, m, w, z, *ldz,
                       work, *lwork, rwork, iwork, ifail, info);
    if (r != 0 && *info == 0) *info = r;
}

FBR_EXPORT void chegvx(int *itype, const char *jobz,
    const char *range, const char *uplo, int *n,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
    float *w, float _Complex *z, int *ldz,
    float _Complex *work, int *lwork, float *rwork, int *iwork,
    int *ifail, int *info) {
    chegvx_(itype, jobz, range, uplo, n, a, lda, b, ldb,
            vl, vu, il, iu, abstol, m, w, z, ldz,
            work, lwork, rwork, iwork, ifail, info);
}