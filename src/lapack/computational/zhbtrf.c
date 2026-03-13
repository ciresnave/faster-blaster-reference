#include <blas_reference.h>
#include <math.h>

/* ZHBTRF - Factorize double complex Hermitian banded matrix. */
LAPACK_KERNEL FBR_EXPORT void zhbtrf_(char *uplo, int *n, int *kd, double _Complex *AB, int *ldab,
    int *info) {
    if (!n || !kd || !ldab || !info) return;
    int n_val = *n, kd_val = *kd, ldab_val = *ldab;
    *info = 0;
    if (n_val <= 0) return;
    int upper = (uplo && (*uplo == 'U' || *uplo == 'u'));
    if (upper) {
        for (int j = 0; j < n_val; j++) {
            double diag = creal(AB[kd_val + j*ldab_val]);
            if (diag <= 0.0) { *info = j + 1; return; }
            diag = sqrt(diag);
            AB[kd_val + j*ldab_val] = diag;
            for (int i = (j - kd_val > 0 ? j - kd_val : 0); i < j; i++) {
                double _Complex t = AB[kd_val + (i - j) + j*ldab_val] / diag;
                AB[kd_val + (i - j) + j*ldab_val] = t;
                int k_start = (i - kd_val > 0 ? i - kd_val : 0);
                for (int k = k_start; k < i; k++) {
                    AB[kd_val + (k - i) + i*ldab_val] -= conj(AB[kd_val + (k - j) + j*ldab_val])
                                                        * AB[kd_val + (k - i) + i*ldab_val];
                }
            }
        }
    }
    (void)uplo;
}

FBR_EXPORT void zhbtrf(char *uplo, int *n, int *kd, double _Complex *AB, int *ldab, int *info) {
    zhbtrf_(uplo, n, kd, AB, ldab, info);
}
