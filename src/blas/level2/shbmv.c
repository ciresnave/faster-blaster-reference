/* shbmv_.c — Symmetric (Hermitian for real) Banded Matrix-Vector multiply
 *
 * y := alpha * A * x + beta * y
 * A is n×n real symmetric banded with k super/sub-diagonals.
 * Band storage: for uplo='U', A[k+i-j + j*lda] = A_ij (i<=j, 0-based);
 *               for uplo='L', A[i-j   + j*lda] = A_ij (i>=j, 0-based).
 */

#include <blas_reference.h>

void shbmv_(const char *uplo, const int *n, const int *k, const float *alpha,
            const float *a, const int *lda, const float *x, const int *incx,
            const float *beta, float *y, const int *incy) {
    int N = *n, K = *k, LDA = *lda;
    float ALPHA = *alpha, BETA = *beta;

    if (N <= 0) return;

    int kx = (*incx > 0) ? 0 : -(N - 1) * (*incx);
    int ky = (*incy > 0) ? 0 : -(N - 1) * (*incy);

    /* Step 1: y := beta * y */
    {
        int iy = ky;
        for (int i = 0; i < N; i++) {
            y[iy] = (BETA == 0.0f) ? 0.0f : BETA * y[iy];
            iy += *incy;
        }
    }

    if (ALPHA == 0.0f) return;

    /* Step 2: y += alpha * A * x (symmetric, only stored half used) */
    if (*uplo == 'U' || *uplo == 'u') {
        /* Upper band: A[k+i-j + j*LDA] = A_ij for max(0,j-k) <= i <= j */
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < N; j++) {
            float tmp1 = ALPHA * x[jx];  /* alpha * x[j] */
            float tmp2 = 0.0f;           /* sum for off-diagonal contribution to y[j] */
            int ibeg = (j > K) ? j - K : 0;
            int ix   = kx + ibeg * (*incx);
            int iy   = ky + ibeg * (*incy);
            /* Diagonal element A[j,j] = a[k + j*LDA] */
            y[jy] += tmp1 * a[K + j * LDA];
            /* Off-diagonal: A[i,j] for ibeg <= i < j */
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
        /* Lower band: A[i-j + j*LDA] = A_ij for j <= i <= min(n-1, j+k) */
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < N; j++) {
            float tmp1 = ALPHA * x[jx];
            float tmp2 = 0.0f;
            int kend = ((j + K) <= (N - 1)) ? K : (N - 1 - j);
            int ix   = jx + *incx;
            int iy2  = jy + *incy;
            /* Diagonal */
            y[jy] += tmp1 * a[0 + j * LDA];
            /* Off-diagonal: A[i,j] for j < i <= j+kend */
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

/* shbmv: no-underscore C alias for Fortran-convention shbmv_ */
void shbmv(const char *uplo, const int *n, const int *k, const float *alpha,
            const float *a, const int *lda, const float *x, const int *incx,
            const float *beta, float *y, const int *incy) {
    shbmv_(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}
