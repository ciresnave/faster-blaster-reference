#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX FBR_EXPORT void clauu2_(char *uplo, int *n, float _Complex *a, int *lda, int *info) {
    int nn = *n;
    int ldav = *lda;

    *info = 0;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (ldav < ((nn > 0) ? nn : 1)) {
        *info = -4;
        return;
    }

    if (nn == 0)
        return;

    if (*uplo == 'U' || *uplo == 'u') {
        /* Compute U * U^H, store result in upper triangle */
        for (int i = 0; i < nn; i++) {
            float _Complex aii = a[i + i * ldav];
            /* Diagonal: real, = sum |U(i,k)|^2 */
            float diag = __real__ aii * __real__ aii + __imag__ aii * __imag__ aii;
            for (int k = i + 1; k < nn; k++) {
                diag += __real__ a[i + k * ldav] * __real__ a[i + k * ldav] +
                        __imag__ a[i + k * ldav] * __imag__ a[i + k * ldav];
            }
            a[i + i * ldav] = diag;
            /* Off-diagonal: (U*U^H)(j,i) = sum U(j,k)*conj(U(i,k)) for j < i */
            for (int j = 0; j < i; j++) {
                float _Complex s = a[j + i * ldav] * conjf(aii);
                for (int k = i + 1; k < nn; k++) {
                    s += a[j + k * ldav] * conjf(a[i + k * ldav]);
                }
                a[j + i * ldav] = s;
            }
        }
    } else {
        /* Compute L^H * L, store result in lower triangle */
        for (int i = 0; i < nn; i++) {
            float _Complex aii = a[i + i * ldav];
            /* Diagonal: real, = sum |L(k,i)|^2 */
            float diag = __real__ aii * __real__ aii + __imag__ aii * __imag__ aii;
            for (int k = i + 1; k < nn; k++) {
                diag += __real__ a[k + i * ldav] * __real__ a[k + i * ldav] +
                        __imag__ a[k + i * ldav] * __imag__ a[k + i * ldav];
            }
            a[i + i * ldav] = diag;
            /* Off-diagonal: (L^H*L)(i,j) = sum conj(L(k,i))*L(k,j) for j < i */
            for (int j = 0; j < i; j++) {
                float _Complex s = conjf(aii) * a[i + j * ldav];
                for (int k = i + 1; k < nn; k++) {
                    s += conjf(a[k + i * ldav]) * a[k + j * ldav];
                }
                a[i + j * ldav] = s;
            }
        }
    }
}
