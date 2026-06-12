#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* ZHEGV - Double complex generalized Hermitian eigenvalue. Same algorithm as CHEGV. */

extern void ztrmm_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, double _Complex *alpha,
                   const double _Complex *a, int *lda, double _Complex *b, int *ldb);
extern void ztrsm_(char *side, char *uplo, char *trans, char *diag,
    int *m, int *n, double _Complex *alpha, const double _Complex *a, int *lda,
    double _Complex *b, int *ldb);
extern void zheev_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
    double *w, double _Complex *work, int *lwork, double *rwork, int *info);

LAPACK_AUX FBR_EXPORT void zhegv_(int *itype, const char *jobz, const char *uplo,
    int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    int min_lwork;
    int n_ = *n;
    int type = *itype;
    int want_vec = (*jobz == 'V' || *jobz == 'v');
    int lower = (*uplo == 'L' || *uplo == 'l');

    *info = 0;
    if (type < 1 || type > 3) {
        *info = -1;
        return;
    }
    if (*jobz != 'N' && *jobz != 'n' && *jobz != 'V' && *jobz != 'v') {
        *info = -2;
        return;
    }
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -3;
        return;
    }
    if (n_ < 0) { *info = -4; return; }
    if (*lda < ((n_ > 0) ? n_ : 1)) {
        *info = -6;
        return;
    }
    if (*ldb < ((n_ > 0) ? n_ : 1)) {
        *info = -8;
        return;
    }
    if (*lwork == -1) { if (work) work[0] = (double _Complex)(n_ * 64 + 1); return; }
    min_lwork = (n_ > 1) ? (2 * n_) : 1;
    if (*lwork < min_lwork) {
        *info = -11;
        return;
    }
    if (n_ == 0) return;

    char uplo_c = *uplo;
    zpotrf_(&uplo_c, n, b, ldb, info);
    if (*info != 0) {
        *info += n_;
        return;
    }

    double _Complex *Af = (double _Complex *)malloc((size_t)n_ * n_ * sizeof(double _Complex));
    if (!Af) { *info = -11; return; }
    int lda_ = *lda;
    for (int j = 0; j < n_; j++)
        for (int i = 0; i < n_; i++) {
            if (lower) Af[i+j*n_] = (i >= j) ? a[i+j*lda_] : conj(a[j+i*lda_]);
            else       Af[i+j*n_] = (i <= j) ? a[i+j*lda_] : conj(a[j+i*lda_]);
        }

    double _Complex one = 1.0 + 0.0*_Complex_I;
    char sL='L', sR='R', uL='L', uU='U', tN='N', tC='C', dN='N';
    if (type == 1) {
        if (lower) { ztrsm_(&sL,&uL,&tN,&dN,n,n,&one,b,ldb,Af,n); ztrsm_(&sR,&uL,&tC,&dN,n,n,&one,b,ldb,Af,n); }
        else       { ztrsm_(&sL,&uU,&tC,&dN,n,n,&one,b,ldb,Af,n); ztrsm_(&sR,&uU,&tN,&dN,n,n,&one,b,ldb,Af,n); }
    } else {
        if (lower) {
            ztrmm_(&sL, &uL, &tC, &dN, n, n, &one, b, ldb, Af, n);
            ztrmm_(&sR, &uL, &tN, &dN, n, n, &one, b, ldb, Af, n);
        } else {
            ztrmm_(&sL, &uU, &tN, &dN, n, n, &one, b, ldb, Af, n);
            ztrmm_(&sR, &uU, &tC, &dN, n, n, &one, b, ldb, Af, n);
        }
    }

    for (int j = 0; j < n_; j++)
        for (int i = j; i < n_; i++)
            a[i+j*lda_] = Af[i+j*n_];
    free(Af);

    char uplo_L = 'L';
    zheev_(jobz, &uplo_L, n, a, lda, w, work, lwork, rwork, info);
    if (*info != 0) return;

    if (want_vec) {
        if (type == 1 || type == 2) {
            if (lower)
                ztrsm_(&sL, &uL, &tC, &dN, n, n, &one, b, ldb, a, lda);
            else
                ztrsm_(&sL, &uU, &tN, &dN, n, n, &one, b, ldb, a, lda);
        } else {
            if (lower)
                ztrmm_(&sL, &uL, &tN, &dN, n, n, &one, b, ldb, a, lda);
            else
                ztrmm_(&sL, &uU, &tC, &dN, n, n, &one, b, ldb, a, lda);
        }
    }
}