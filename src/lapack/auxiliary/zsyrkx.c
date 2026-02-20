#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"
#include <ctype.h>
#include <math.h>

/* zsyrkx - double_complex symmetric rank-k update */ LAPACK_AUX void
zsyrkx_(const char *uplo, const char *trans, const int *n, const int *k, const double *alpha, const double *a,
        const int *lda, const double *beta, double *c, const int *ldc) {
    if (!a || !c) {
        return;
    }
    if (*n <= 0) {
        return;
    }
    int nn = *n;
    int kk = *k;
    int ldaa = *lda;
    int ldcc = *ldc;
    char up = (char)toupper(*uplo);
    char tr = (char)toupper(*trans);
    double alpha_r = alpha[0];
    double alpha_i = alpha[1];
    double beta_r = beta[0];
    double beta_i = beta[1]; // Scale C by beta
    for (int j = 0; j < nn; j++) {
        int i_start = (up == 'U') ? 0 : j;
        int i_end = (up == 'U') ? (j + 1) : nn;
        for (int i = i_start; i < i_end; i++) {
            int idx = 2 * (i + j * ldcc);
            double cr = c[idx];
            double ci = c[idx + 1];
            c[idx] = beta_r * cr - beta_i * ci;
            c[idx + 1] = beta_r * ci + beta_i * cr;
        }
    }
    if (kk <= 0) {
        return;
    }
    if (tr == 'N') { // C := alpha*A*A**T + beta *C
        for (int j = 0; j < nn; j++) {
            int i_start = (up == 'U') ? 0 : j;
            int i_end = (up == 'U') ? (j + 1) : nn;
            for (int i = i_start; i < i_end; i++) {
                double sum_r = 0.0;
                double sum_i = 0.0;
                for (int l = 0; l < kk; l++) {
                    int idx_i = 2 * (i + l * ldaa);
                    int idx_j = 2 * (j + l * ldaa);
                    double air = a[idx_i];
                    double aii = a[idx_i + 1];
                    double ajr = a[idx_j];
                    double aji = a[idx_j + 1]; // Symmetric(no conjugate) : A[i, l] * A[j, l]
                    sum_r += air * ajr - aii * aji;
                    sum_i += air * aji + aii * ajr;
                }
                int idx_c = 2 * (i + j * ldcc);
                c[idx_c] += alpha_r * sum_r - alpha_i * sum_i;
                c[idx_c + 1] += alpha_r * sum_i + alpha_i * sum_r;
            }
        }
    } else { // C := alpha*A**T*A + beta*C
        for (int j = 0; j < nn; j++) {
            int i_start = (up == 'U') ? 0 : j;
            int i_end = (up == 'U') ? (j + 1) : nn;
            for (int i = i_start; i < i_end; i++) {
                double sum_r = 0.0;
                double sum_i = 0.0;
                for (int l = 0; l < kk; l++) {
                    int idx_i = 2 * (l + i * ldaa);
                    int idx_j = 2 * (l + j * ldaa);
                    double air = a[idx_i];
                    double aii = a[idx_i + 1];
                    double ajr = a[idx_j];
                    double aji = a[idx_j + 1]; // Symmetric (no conjugate): A[l,i] * A[l,j]
                    sum_r += air * ajr - aii * aji;
                    sum_i += air * aji + aii * ajr;
                }
                int idx_c = 2 * (i + j * ldcc);
                c[idx_c] += alpha_r * sum_r - alpha_i * sum_i;
                c[idx_c + 1] += alpha_r * sum_i + alpha_i * sum_r;
            }
        }
    }
}
