#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPPTRI_ - Compute inverse of Hermitian positive-definite packed matrix using pptrf factor */
LAPACK_KERNEL FBR_EXPORT void cpptri_(const char *uplo, const int *n, float _Complex *ap, int *info) {
    if (!n || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    int n_val = *n;
    if (n_val < 0) { *info = -2; return; }
    if (n_val == 0 || !ap)
        return;

    int is_lower = (*uplo == 'L' || *uplo == 'l');

    if (!is_lower) {
        /* ---- Upper form: A = U^H * U, diagonal of U is real ---- */

        /* Step 1: Invert U in-place (right-to-left, top-down within each column) */
        for (int j = n_val-1; j >= 0; j--) {
            int jj = j*(j+1)/2 + j;
            float ujj = __real__(ap[jj]);  /* strictly real */
            if (ujj == (float)0) { *info = j+1; return; }
            __real__(ap[jj]) = (float)1 / ujj;
            __imag__(ap[jj]) = (float)0;
            for (int i = j-1; i >= 0; i--) {
                int ii = i*(i+1)/2 + i;
                /* U^-1[i,j] = -(1/U[i,i]) * (U[i,j]*U^-1[j,j] + sum_{k=i+1}^{j-1} U[i,k]*U^-1[k,j]) */
                float sr = __real__(ap[j*(j+1)/2+i]) * __real__(ap[jj]);   /* k=j */
                float si = __imag__(ap[j*(j+1)/2+i]) * __real__(ap[jj]);
                for (int k = i+1; k < j; k++) {
                    float ukir = __real__(ap[k*(k+1)/2+i]), ukii = __imag__(ap[k*(k+1)/2+i]);
                    float invkjr = __real__(ap[j*(j+1)/2+k]), invkji = __imag__(ap[j*(j+1)/2+k]);
                    sr += ukir*invkjr - ukii*invkji;
                    si += ukir*invkji + ukii*invkjr;
                }
                float inv_uii = (float)1 / __real__(ap[ii]);
                __real__(ap[j*(j+1)/2+i]) = -sr * inv_uii;
                __imag__(ap[j*(j+1)/2+i]) = -si * inv_uii;
            }
        }

        /* Step 2: Form A^-1 = U^-1 * U^-H (left-to-right, top-down) */
        for (int j = 0; j < n_val; j++) {
            for (int i = 0; i <= j; i++) {
                /* A^-1[i,j] = sum_{k=j}^{n-1} U^-1[i,k] * conj(U^-1[j,k]) */
                float sr = 0, si = 0;
                for (int k = j; k < n_val; k++) {
                    float uikr = __real__(ap[k*(k+1)/2+i]), uiki = __imag__(ap[k*(k+1)/2+i]);
                    float ujkr = __real__(ap[k*(k+1)/2+j]), ujki = __imag__(ap[k*(k+1)/2+j]);
                    /* U^-1[i,k] * conj(U^-1[j,k]) */
                    sr += uikr*ujkr + uiki*ujki;
                    si += uiki*ujkr - uikr*ujki;
                }
                __real__(ap[j*(j+1)/2+i]) = sr;
                __imag__(ap[j*(j+1)/2+i]) = si;
            }
            /* Diagonal must be real */
            __imag__(ap[j*(j+1)/2+j]) = (float)0;
        }
    } else {
        /* ---- Lower form: A = L * L^H, diagonal of L is real ---- */

        /* Step 1: Invert L in-place (left-to-right, bottom-up within each column) */
        for (int j = 0; j < n_val; j++) {
            int jstart = j*(2*n_val-j+1)/2;
            float ljj = __real__(ap[jstart]);
            if (ljj == (float)0) { *info = j+1; return; }
            __real__(ap[jstart]) = (float)1 / ljj;
            __imag__(ap[jstart]) = (float)0;
            for (int i = n_val-1; i > j; i--) {
                /* L^-1[i,j] = -(1/L[i,i]) * (L^-1[j,j]*L[i,j] + sum_{k=j+1}^{i-1} L[i,k]*L^-1[k,j]) */
                float sr = __real__(ap[jstart]) * __real__(ap[jstart+(i-j)]);
                float si = __real__(ap[jstart]) * __imag__(ap[jstart+(i-j)]);
                for (int k = j+1; k < i; k++) {
                    int kstart = k*(2*n_val-k+1)/2;
                    float likr = __real__(ap[kstart+(i-k)]), liki = __imag__(ap[kstart+(i-k)]);
                    float invkjr = __real__(ap[jstart+(k-j)]), invkji = __imag__(ap[jstart+(k-j)]);
                    sr += likr*invkjr - liki*invkji;
                    si += likr*invkji + liki*invkjr;
                }
                int istart = i*(2*n_val-i+1)/2;
                float inv_lii = (float)1 / __real__(ap[istart]);
                __real__(ap[jstart+(i-j)]) = -sr * inv_lii;
                __imag__(ap[jstart+(i-j)]) = -si * inv_lii;
            }
        }

        /* Step 2: Form A^-1 = L^-H * L^-1 (right-to-left, top-down) */
        for (int j = 0; j < n_val; j++) {
            int jstart = j*(2*n_val-j+1)/2;
            for (int i = j; i < n_val; i++) {
                /* A^-1[i,j] = sum_{k=i}^{n-1} conj(L^-1[k,i]) * L^-1[k,j] */
                int istart = i*(2*n_val-i+1)/2;
                float sr = 0, si = 0;
                for (int k = i; k < n_val; k++) {
                    float litkr =  __real__(ap[istart+(k-i)]);
                    float litki = -__imag__(ap[istart+(k-i)]);   /* conj */
                    float lkjr  =  __real__(ap[jstart+(k-j)]);
                    float lkji  =  __imag__(ap[jstart+(k-j)]);
                    sr += litkr*lkjr - litki*lkji;
                    si += litkr*lkji + litki*lkjr;
                }
                __real__(ap[jstart+(i-j)]) = sr;
                __imag__(ap[jstart+(i-j)]) = si;
            }
            /* Diagonal must be real */
            __imag__(ap[jstart]) = (float)0;
        }
    }
}

