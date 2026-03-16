#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* CHEGV - Complex single generalized Hermitian eigenvalue: A*x = lambda*B*x (type 1),
   A*B*x = lambda*x (type 2), or B*A*x = lambda*x (type 3).
   Algorithm: Cholesky factor B, reduce A to standard form, solve via CHEEV,
   back-transform eigenvectors. Reference implementation (not blocked/optimized). */

extern void cpotrf_(char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void ctrsm_(char *side, char *uplo, char *trans, char *diag,
    int *m, int *n, float _Complex *alpha, const float _Complex *a, int *lda,
    float _Complex *b, int *ldb);
extern void cheev_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
    float *w, float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_AUX FBR_EXPORT void chegv_(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    int n_ = *n;
    *info = 0;
    if (n_ < 0) { *info = -4; return; }
    if (*lwork == -1) { if (work) work[0] = (float _Complex)(n_ * 64 + 1); return; }
    if (n_ == 0) return;

    int type = *itype;
    int lower = (*uplo == 'L' || *uplo == 'l');

    /* Step 1: Cholesky factorize B */
    char uplo_c = *uplo;
    cpotrf_(&uplo_c, n, b, ldb, info);
    if (*info != 0) return;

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

    /* Step 3: Transform A = f(L,A) → standard form */
    float _Complex one = 1.0f + 0.0f*_Complex_I;
    char sL='L', sR='R', uL='L', uU='U', tN='N', tC='C', dN='N';
    if (type == 1) {
        if (lower) {
            /* A = inv(L)*A*inv(L^H) */
            ctrsm_(&sL, &uL, &tN, &dN, n, n, &one, b, ldb, Af, n);
            ctrsm_(&sR, &uL, &tC, &dN, n, n, &one, b, ldb, Af, n);
        } else {
            /* A = inv(U^H)*A*inv(U) */
            ctrsm_(&sL, &uU, &tC, &dN, n, n, &one, b, ldb, Af, n);
            ctrsm_(&sR, &uU, &tN, &dN, n, n, &one, b, ldb, Af, n);
        }
    } else {
        /* type 2 or 3: A = L^H*A*L or U*A*U^H */
        if (lower) {
            ctrsm_(&sL, &uL, &tC, &dN, n, n, &one, b, ldb, Af, n);
            ctrsm_(&sR, &uL, &tN, &dN, n, n, &one, b, ldb, Af, n);
        } else {
            ctrsm_(&sL, &uU, &tN, &dN, n, n, &one, b, ldb, Af, n);
            ctrsm_(&sR, &uU, &tC, &dN, n, n, &one, b, ldb, Af, n);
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

    /* Step 6: Back-transform eigenvectors (type 1 only) */
    int want_vec = (*jobz == 'V' || *jobz == 'v');
    if (want_vec && type == 1) {
        if (lower) ctrsm_(&sL, &uL, &tC, &dN, n, n, &one, b, ldb, a, lda);
        else       ctrsm_(&sL, &uU, &tN, &dN, n, n, &one, b, ldb, a, lda);
    }
}

FBR_EXPORT void chegv(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    chegv_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info);
}