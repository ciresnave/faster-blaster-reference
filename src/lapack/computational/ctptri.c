#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CTPTRI_ - In-place inversion of float complex triangular packed matrix */
LAPACK_KERNEL FBR_EXPORT void ctptri_(const char *uplo, const char *diag,
    const int *n, float _Complex *ap, int *info) {
    int n_val = *n;
    *info = 0;
    if (!(uplo[0] == 'U' || uplo[0] == 'u' || uplo[0] == 'L' || uplo[0] == 'l')) {
        *info = -1;
        return;
    }
    if (!(diag[0] == 'N' || diag[0] == 'n' || diag[0] == 'U' || diag[0] == 'u')) {
        *info = -2;
        return;
    }
    if (n_val < 0) { *info = -3; return; }
    if (n_val == 0) return;

    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    int is_unit = (diag[0] == 'U' || diag[0] == 'u');

    if (!is_lower) {
        /* Upper: right to left, top-down */
        for (int j = n_val-1; j >= 0; j--) {
            int jj = j*(j+1)/2 + j;
            float ajj_inv_r, ajj_inv_i;
            if (!is_unit) {
                float re = __real__(ap[jj]), im = __imag__(ap[jj]);
                float d = re*re + im*im;
                if (d == (float)0) { *info = j+1; return; }
                __real__(ap[jj]) =  re / d;
                __imag__(ap[jj]) = -im / d;
                ajj_inv_r = __real__(ap[jj]);
                ajj_inv_i = __imag__(ap[jj]);
            } else {
                ajj_inv_r = (float)1;  ajj_inv_i = (float)0;
            }
            for (int i = j-1; i >= 0; i--) {
                int ii = i*(i+1)/2 + i;
                /* T^-1[i,j] using T[i,j]*T^-1[j,j] + sum T[i,k]*T^-1[k,j] */
                float tij_r = __real__(ap[j*(j+1)/2+i]);
                float tij_i = __imag__(ap[j*(j+1)/2+i]);
                float sr = tij_r*ajj_inv_r - tij_i*ajj_inv_i;  /* k=j term */
                float si = tij_r*ajj_inv_i + tij_i*ajj_inv_r;
                for (int k = i+1; k < j; k++) {
                    float tikr = __real__(ap[k*(k+1)/2+i]), tiki = __imag__(ap[k*(k+1)/2+i]);
                    float invkjr = __real__(ap[j*(j+1)/2+k]), invkji = __imag__(ap[j*(j+1)/2+k]);
                    sr += tikr*invkjr - tiki*invkji;
                    si += tikr*invkji + tiki*invkjr;
                }
                if (!is_unit) {
                    float aiir = __real__(ap[ii]), aiii = __imag__(ap[ii]);
                    float d = aiir*aiir + aiii*aiii;
                    if (d == (float)0) { *info = i+1; return; }
                    float nr = (sr*aiir + si*aiii) / d;
                    float ni = (si*aiir - sr*aiii) / d;
                    __real__(ap[j*(j+1)/2+i]) = -nr;
                    __imag__(ap[j*(j+1)/2+i]) = -ni;
                } else {
                    __real__(ap[j*(j+1)/2+i]) = -sr;
                    __imag__(ap[j*(j+1)/2+i]) = -si;
                }
            }
        }
    } else {
        /* Lower: left to right, bottom-up */
        for (int j = 0; j < n_val; j++) {
            int jstart = j*(2*n_val-j+1)/2;
            float ljj_inv_r, ljj_inv_i;
            if (!is_unit) {
                float re = __real__(ap[jstart]), im = __imag__(ap[jstart]);
                float d = re*re + im*im;
                if (d == (float)0) { *info = j+1; return; }
                __real__(ap[jstart]) =  re / d;
                __imag__(ap[jstart]) = -im / d;
                ljj_inv_r = __real__(ap[jstart]);
                ljj_inv_i = __imag__(ap[jstart]);
            } else {
                ljj_inv_r = (float)1;  ljj_inv_i = (float)0;
            }
            for (int i = n_val-1; i > j; i--) {
                int istart = i*(2*n_val-i+1)/2;
                float tijr = __real__(ap[jstart+(i-j)]);
                float tiji = __imag__(ap[jstart+(i-j)]);
                float sr = tijr*ljj_inv_r - tiji*ljj_inv_i;  /* k=j term */
                float si = tijr*ljj_inv_i + tiji*ljj_inv_r;
                for (int k = j+1; k < i; k++) {
                    int kstart = k*(2*n_val-k+1)/2;
                    float tikr = __real__(ap[kstart+(i-k)]), tiki = __imag__(ap[kstart+(i-k)]);
                    float invkjr = __real__(ap[jstart+(k-j)]), invkji = __imag__(ap[jstart+(k-j)]);
                    sr += tikr*invkjr - tiki*invkji;
                    si += tikr*invkji + tiki*invkjr;
                }
                if (!is_unit) {
                    /* T[i,i] = original diagonal (not yet inverted) */
                    float re = __real__(ap[istart]), im = __imag__(ap[istart]);
                    float d = re*re + im*im;
                    if (d == (float)0) { *info = i+1; return; }
                    __real__(ap[jstart+(i-j)]) = -(sr*re + si*im) / d;
                    __imag__(ap[jstart+(i-j)]) = -(si*re - sr*im) / d;
                } else {
                    __real__(ap[jstart+(i-j)]) = -sr;
                    __imag__(ap[jstart+(i-j)]) = -si;
                }
            }
        }
    }
}

