#include <blas_reference.h>
extern void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d,
                    double *e, double *VT, const int *ldvt, double *U, const int *ldu, double *C, const int *ldc,
                    double *work, int *info);

/* DBDSDC - Bidiagonal singular value decomposition (real double, d&c). */
LAPACK_KERNEL FBR_EXPORT void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e,
    double *u, int *ldu, double *vt, int *ldvt, double *q, int *iq, double *work,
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
            work[0] = 0.0;
        }
        return;
    }

    dbdsqr_(uplo, n, &ncvt, &nru, &ncc, d, e, vt, ldvt, u, ldu, q, &one, work, info);
    if (iq) {
        iq[0] = 0;
    }
    if (iwork) {
        iwork[0] = 0;
    }
    if (work) {
        work[0] = 0.0;
    }
}
