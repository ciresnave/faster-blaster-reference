#include <blas_reference.h>
extern void sbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, float *d, float *e,
                    float *VT, const int *ldvt, float *U, const int *ldu, float *C, const int *ldc, float *work,
                    int *info);

/* SBDSDC - Bidiagonal singular value decomposition (real single, d&c). */
LAPACK_KERNEL FBR_EXPORT void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e,
    float *u, int *ldu, float *vt, int *ldvt, float *q, int *iq, float *work,
    int *iwork, int *info) {
    int nn;
    char mode;
    int ncvt = 0;
    int nru = 0;
    int ncc = 0;
    int one = 1;

    if (!n || !info) {
        return;
    }

    nn = *n;
    mode = (*compq >= 'a' && *compq <= 'z') ? (char)(*compq - 32) : *compq;
    *info = 0;

    if (nn < 0) {
        *info = -3;
        return;
    }
    if (mode != 'N') {
        *info = -2;
        return;
    }

    if (nn == 0) {
        if (iq) {
            iq[0] = 0;
        }
        if (iwork) {
            iwork[0] = 0;
        }
        if (work) {
            work[0] = 0.0F;
        }
        return;
    }

    sbdsqr_(uplo, n, &ncvt, &nru, &ncc, d, e, vt, ldvt, u, ldu, q, &one, work, info);
    if (iq) {
        iq[0] = 0;
    }
    if (iwork) {
        iwork[0] = 0;
    }
    if (work) {
        work[0] = 0.0F;
    }
}
