/**
 * @file zgemmt.c
 * @brief ZGEMMT - triangular result matrix-matrix multiply (complex double precision)
 */

#include <blas_reference.h>

static inline int gemmt_complex_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static inline int gemmt_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static inline double_complex zmt_cmul(double_complex a, double_complex b) {
    return (double_complex){__real__(a) * __real__(b) - __imag__(a) * __imag__(b),
                            __real__(a) * __imag__(b) + __imag__(a) * __real__(b)};
}
static inline double_complex zmt_cadd(double_complex a, double_complex b) {
    return (double_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}
static inline double_complex zmt_cconj(double_complex a) {
    return (double_complex){__real__(a), -__imag__(a)};
}
static inline int zmt_is_zero(double_complex a) {
    return (__real__(a) == 0.0 && __imag__(a) == 0.0);
}
static inline int zmt_is_one(double_complex a) {
    return (__real__(a) == 1.0 && __imag__(a) == 0.0);
}

void zgemmt_ref(char uplo, char transa, char transb, int n, int k,
                double_complex alpha, const double_complex *restrict a, int lda,
                const double_complex *restrict b, int ldb,
                double_complex beta, double_complex *restrict c, int ldc) {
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

    const double_complex zero_z = (double_complex){0.0, 0.0};
    for (int j = 0; j < n; j++) {
        const int istart = upper ? 0 : j;
        const int iend   = upper ? j + 1 : n;
        for (int i = istart; i < iend; i++) {
            if (zmt_is_zero(beta)) {
                c[i + j * ldc] = zero_z;
            } else if (!zmt_is_one(beta)) {
                c[i + j * ldc] = zmt_cmul(beta, c[i + j * ldc]);
            }
        }
    }

    if (zmt_is_zero(alpha) || k <= 0) { return; }

    if (!a || !b || lda < (ta ? k : n) || ldb < (tb ? n : k)) {
        return;
    }

    for (int j = 0; j < n; j++) {
        const int istart = upper ? 0 : j;
        const int iend   = upper ? j + 1 : n;
        for (int i = istart; i < iend; i++) {
            double_complex sum = zero_z;
            for (int p = 0; p < k; p++) {
                double_complex aip = ta ? a[p + i * lda] : a[i + p * lda];
                double_complex bpj = tb ? b[j + p * ldb] : b[p + j * ldb];
                if (conj_a) { aip = zmt_cconj(aip); }
                if (conj_b) { bpj = zmt_cconj(bpj); }
                sum = zmt_cadd(sum, zmt_cmul(aip, bpj));
            }
            c[i + j * ldc] = zmt_cadd(c[i + j * ldc], zmt_cmul(alpha, sum));
        }
    }
}

FBR_EXPORT void zgemmt(char uplo, char transa, char transb, int n, int k,
            double_complex alpha, const double_complex *a, int lda,
            const double_complex *b, int ldb,
            double_complex beta, double_complex *c, int ldc) {
    zgemmt_ref(uplo, transa, transb, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void zgemmt_(char *uplo, char *transa, char *transb, int *n, int *k,
             double_complex *alpha, const double_complex *a, int *lda,
             const double_complex *b, int *ldb,
             double_complex *beta, double_complex *c, int *ldc) {
    zgemmt_ref(*uplo, *transa, *transb, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}
