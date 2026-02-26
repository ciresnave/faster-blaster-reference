/* dhbmv_.c — Symmetric (Hermitian for real) Banded Matrix-Vector multiply (double)
 *
 * y := alpha * A * x + beta * y
 * A is n×n real symmetric banded with k super/sub-diagonals.
 */

#include <blas_reference.h>

void dhbmv_(const char *uplo, const int *n, const int *k, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy) {
    int N = *n, K = *k, LDA = *lda;
    double ALPHA = *alpha, BETA = *beta;

    if (N <= 0) return;

    int kx = (*incx > 0) ? 0 : -(N - 1) * (*incx);
    int ky = (*incy > 0) ? 0 : -(N - 1) * (*incy);

    /* Step 1: y := beta * y */
    {
        int iy = ky;
        for (int i = 0; i < N; i++) {
            y[iy] = (BETA == 0.0) ? 0.0 : BETA * y[iy];
            iy += *incy;
        }
    }

    if (ALPHA == 0.0) return;

    if (*uplo == 'U' || *uplo == 'u') {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < N; j++) {
            double tmp1 = ALPHA * x[jx];
            double tmp2 = 0.0;
            int ibeg = (j > K) ? j - K : 0;
            int ix   = kx + ibeg * (*incx);
            int iy   = ky + ibeg * (*incy);
            y[jy] += tmp1 * a[K + j * LDA];
            for (int i = ibeg; i < j; i++) {
                y[iy] += tmp1 * a[(K + i - j) + j * LDA];
                tmp2  += a[(K + i - j) + j * LDA] * x[ix];
                ix += *incx;
                iy += *incy;
            }
            y[jy] += ALPHA * tmp2;
            jx += *incx;
            jy += *incy;
        }
    } else {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < N; j++) {
            double tmp1 = ALPHA * x[jx];
            double tmp2 = 0.0;
            int kend = ((j + K) <= (N - 1)) ? K : (N - 1 - j);
            int ix   = jx + *incx;
            int iy2  = jy + *incy;
            y[jy] += tmp1 * a[0 + j * LDA];
            for (int i = j + 1; i <= j + kend; i++) {
                y[iy2] += tmp1 * a[(i - j) + j * LDA];
                tmp2   += a[(i - j) + j * LDA] * x[ix];
                ix  += *incx;
                iy2 += *incy;
            }
            y[jy] += ALPHA * tmp2;
            jx += *incx;
            jy += *incy;
        }
    }
}

/* dhbmv: no-underscore C alias for Fortran-convention dhbmv_ */
void dhbmv(const char *uplo, const int *n, const int *k, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy) {
    dhbmv_(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}
