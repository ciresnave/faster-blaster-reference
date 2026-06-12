/**
 * @file cgemmt.c
 * @brief CGEMMT - triangular result matrix-matrix multiply (complex single precision)
 *
 * Computes C := alpha*op(A)*op(B) + beta*C, updating only the upper or lower
 * triangle of the n*n result matrix C.
 *
 * op(X) = X ('N'), X^T ('T'), or X^H ('C' - conjugate transpose).
 */

#include <blas_reference.h>

static inline int gemmt_complex_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static inline int gemmt_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static inline float_complex cmt_cmul(float_complex a, float_complex b) {
    return (float_complex){__real__(a) * __real__(b) - __imag__(a) * __imag__(b),
                           __real__(a) * __imag__(b) + __imag__(a) * __real__(b)};
}
static inline float_complex cmt_cadd(float_complex a, float_complex b) {
    return (float_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}
static inline float_complex cmt_cconj(float_complex a) {
    return (float_complex){__real__(a), -__imag__(a)};
}
static inline int cmt_is_zero(float_complex a) {
    return (__real__(a) == 0.0f && __imag__(a) == 0.0f);
}
static inline int cmt_is_one(float_complex a) {
    return (__real__(a) == 1.0f && __imag__(a) == 0.0f);
}

void cgemmt_ref(char uplo, char transa, char transb, int n, int k,
                float_complex alpha, const float_complex *restrict a, int lda,
                const float_complex *restrict b, int ldb,
                float_complex beta, float_complex *restrict c, int ldc) {
    if (n <= 0 || !c) {
        return;
    }
    if (!gemmt_uplo_valid(uplo) || !gemmt_complex_trans_valid(transa) || !gemmt_complex_trans_valid(transb) ||
        ldc < n) {
        return;
    }
    const int conj_a = (transa == 'C' || transa == 'c');
    const int ta     = conj_a || (transa == 'T' || transa == 't');
    const int conj_b = (transb == 'C' || transb == 'c');
    const int tb     = conj_b || (transb == 'T' || transb == 't');
    const int upper  = (uplo == 'U' || uplo == 'u');

    const float_complex zero_c = (float_complex){0.0f, 0.0f};
    for (int j = 0; j < n; j++) {
        const int istart = upper ? 0 : j;
        const int iend   = upper ? j + 1 : n;
        for (int i = istart; i < iend; i++) {
            if (cmt_is_zero(beta)) {
                c[i + j * ldc] = zero_c;
            } else if (!cmt_is_one(beta)) {
                c[i + j * ldc] = cmt_cmul(beta, c[i + j * ldc]);
            }
        }
    }

    if (cmt_is_zero(alpha) || k <= 0) { return; }

    if (!a || !b || lda < (ta ? k : n) || ldb < (tb ? n : k)) {
        return;
    }

    for (int j = 0; j < n; j++) {
        const int istart = upper ? 0 : j;
        const int iend   = upper ? j + 1 : n;
        for (int i = istart; i < iend; i++) {
            float_complex sum = zero_c;
            for (int p = 0; p < k; p++) {
                float_complex aip = ta ? a[p + i * lda] : a[i + p * lda];
                float_complex bpj = tb ? b[j + p * ldb] : b[p + j * ldb];
                if (conj_a) { aip = cmt_cconj(aip); }
                if (conj_b) { bpj = cmt_cconj(bpj); }
                sum = cmt_cadd(sum, cmt_cmul(aip, bpj));
            }
            c[i + j * ldc] = cmt_cadd(c[i + j * ldc], cmt_cmul(alpha, sum));
        }
    }
}

FBR_EXPORT void cgemmt(char uplo, char transa, char transb, int n, int k,
            float_complex alpha, const float_complex *a, int lda,
            const float_complex *b, int ldb,
            float_complex beta, float_complex *c, int ldc) {
    cgemmt_ref(uplo, transa, transb, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cgemmt_(char *uplo, char *transa, char *transb, int *n, int *k,
             float_complex *alpha, const float_complex *a, int *lda,
             const float_complex *b, int *ldb,
             float_complex *beta, float_complex *c, int *ldc) {
    cgemmt_ref(*uplo, *transa, *transb, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}
