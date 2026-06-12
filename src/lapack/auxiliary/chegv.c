#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* CHEGV - Complex single generalized Hermitian eigenvalue: A*x = lambda*B*x (type 1),
   A*B*x = lambda*x (type 2), or B*A*x = lambda*x (type 3).
   Algorithm: Cholesky factor B, reduce A to standard form, solve via CHEEV,
   back-transform eigenvectors. Reference implementation (not blocked/optimized). */

extern void ctrmm_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, float _Complex *alpha,
                   const float _Complex *a, int *lda, float _Complex *b, int *ldb);
extern void ctrsm_(char *side, char *uplo, char *trans, char *diag,
    int *m, int *n, float _Complex *alpha, const float _Complex *a, int *lda,
    float _Complex *b, int *ldb);
extern void cheev_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
    float *w, float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_AUX FBR_EXPORT void chegv_(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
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
    if (*lwork == -1) { if (work) work[0] = (float _Complex)(n_ * 64 + 1); return; }
    min_lwork = (n_ > 1) ? (2 * n_) : 1;
    if (*lwork < min_lwork) {
        *info = -11;
        return;
    }
    if (n_ == 0) return;

    /* Step 1: Cholesky factorize B */
    char uplo_c = *uplo;
    cpotrf_(&uplo_c, n, b, ldb, info);
    if (*info != 0) {
        *info += n_;
        return;
    }

    /* Step 2: Expand A to full complex matrix for transformation */
    float _Complex *Af = (float _Complex *)malloc((size_t)n_ * n_ * sizeof(float _Complex));
    if (!Af) { *info = -11; return; }
    int lda_ = *lda;
    for (int j = 0; j < n_; j++) {
        for (int i = 0; i < n_; i++) {
            if (lower) Af[i+j*n_] = (i >= j) ? a[i+j*lda_] : conjf(a[j+i*lda_]);
            else       Af[i+j*n_] = (i <= j) ? a[i+j*lda_] : conjf(a[j+i*lda_]);
        }
    }

    /* Step 3: Transform A into standard form. */
    float _Complex one = 1.0f + 0.0f*_Complex_I;
    char sL='L', sR='R', uL='L', uU='U', tN='N', tC='C', dN='N';
    if (type == 1) {
        if (lower) {
            ctrsm_(&sL, &uL, &tN, &dN, n, n, &one, b, ldb, Af, n);
            ctrsm_(&sR, &uL, &tC, &dN, n, n, &one, b, ldb, Af, n);
        } else {
            ctrsm_(&sL, &uU, &tC, &dN, n, n, &one, b, ldb, Af, n);
            ctrsm_(&sR, &uU, &tN, &dN, n, n, &one, b, ldb, Af, n);
        }
    } else {
        if (lower) {
            ctrmm_(&sL, &uL, &tC, &dN, n, n, &one, b, ldb, Af, n);
            ctrmm_(&sR, &uL, &tN, &dN, n, n, &one, b, ldb, Af, n);
        } else {
            ctrmm_(&sL, &uU, &tN, &dN, n, n, &one, b, ldb, Af, n);
            ctrmm_(&sR, &uU, &tC, &dN, n, n, &one, b, ldb, Af, n);
        }
    }

    /* Step 4: Copy lower triangle back to a for CHEEV */
    for (int j = 0; j < n_; j++)
        for (int i = j; i < n_; i++)
            a[i+j*lda_] = Af[i+j*n_];
    free(Af);

    /* Step 5: Solve standard eigenvalue on lower triangle */
    char uplo_L = 'L';
    cheev_(jobz, &uplo_L, n, a, lda, w, work, lwork, rwork, info);
    if (*info != 0) return;

    /* Step 6: Back-transform eigenvectors to the original problem. */
    if (want_vec) {
        if (type == 1 || type == 2) {
            if (lower)
                ctrsm_(&sL, &uL, &tC, &dN, n, n, &one, b, ldb, a, lda);
            else
                ctrsm_(&sL, &uU, &tN, &dN, n, n, &one, b, ldb, a, lda);
        } else {
            if (lower)
                ctrmm_(&sL, &uL, &tN, &dN, n, n, &one, b, ldb, a, lda);
            else
                ctrmm_(&sL, &uU, &tC, &dN, n, n, &one, b, ldb, a, lda);
        }
    }
}