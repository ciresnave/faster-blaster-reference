#include <blas_reference.h>
#include <math.h>

/* CHBTRF - Factorize Hermitian banded matrix (complex single).
   Uses modified Cholesky (diagonal entries remain real). */
LAPACK_KERNEL FBR_EXPORT void chbtrf_(char *uplo, int *n, int *kd, float _Complex *AB, int *ldab,
    int *info) {
    if (!n || !kd || !ldab || !info) return;
    int n_val = *n, kd_val = *kd, ldab_val = *ldab;
    *info = 0;
    if (n_val <= 0) return;
    int upper = (uplo && (*uplo == 'U' || *uplo == 'u'));
    if (upper) {
        /* Upper triangular storage: AB[kd+i-j, j] = A[i,j] for i<=j, j-i<=kd */
        for (int j = 0; j < n_val; j++) {
            float diag = crealf(AB[kd_val + j*ldab_val]);
            if (diag <= 0.0f) { *info = j + 1; return; }
            diag = sqrtf(diag);
            AB[kd_val + j*ldab_val] = diag;
            for (int i = (j - kd_val > 0 ? j - kd_val : 0); i < j; i++) {
                float _Complex t = AB[kd_val + (i - j) + j*ldab_val] / diag;
                AB[kd_val + (i - j) + j*ldab_val] = t;
                int k_start = (i - kd_val > 0 ? i - kd_val : 0);
                for (int k = k_start; k < i; k++) {
                    AB[kd_val + (k - i) + i*ldab_val] -= conjf(AB[kd_val + (k - j) + j*ldab_val])
                                                        * AB[kd_val + (k - i) + i*ldab_val];
                }
            }
        }
    }
    (void)uplo;
}

FBR_EXPORT void chbtrf(char *uplo, int *n, int *kd, float _Complex *AB, int *ldab, int *info) {
    chbtrf_(uplo, n, kd, AB, ldab, info);
}
