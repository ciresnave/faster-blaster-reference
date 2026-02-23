#include <stdio.h>
#include <math.h>
#include <string.h>

/* Standalone GELS debug - Householder QR */
void my_gels(int m, int n, int nrhs, double *a, int lda, double *b, int ldb) {
    int i, j, k, ii;
    double alpha, norm, dot, beta, u1;
    double tau[10];
    int minmn = (m < n) ? m : n;

    printf("Input A (col-major):\n");
    for (i = 0; i < m; i++) {
        for (j = 0; j < n; j++) printf("  %.4f", a[i+j*lda]);
        printf("\n");
    }
    printf("Input b: "); for (i=0;i<m;i++) printf("%.4f ", b[i]); printf("\n");

    for (k = 0; k < minmn; k++) {
        norm = 0.0;
        for (i = k; i < m; i++) norm += a[i + k*lda] * a[i + k*lda];
        norm = sqrt(norm);
        printf("k=%d norm=%.6f a[k,k]=%.6f\n", k, norm, a[k+k*lda]);
        if (norm < 1e-15) { tau[k] = 0.0; continue; }
        alpha = (a[k + k*lda] >= 0.0) ? -norm : norm;
        u1 = a[k + k*lda] - alpha;
        beta = u1 * u1;
        for (i = k+1; i < m; i++) beta += a[i+k*lda]*a[i+k*lda];
        tau[k] = (beta > 1e-30) ? 2.0*u1*u1/beta : 0.0;
        printf("  alpha=%.6f u1=%.6f beta=%.6f tau=%.6f\n", alpha, u1, beta, tau[k]);
        if (fabs(u1) > 1e-30) {
            for (i = k+1; i < m; i++) a[i+k*lda] /= u1;
        }
        a[k+k*lda] = alpha;
        for (j = k+1; j < n; j++) {
            dot = a[k+k*lda]; /* v[0]=1 (stored as alpha now, not 1!) */
            for (i = k+1; i < m; i++) dot += a[i+k*lda]*a[i+j*lda];
            dot *= tau[k];
            a[k+j*lda] -= dot;
            for (i = k+1; i < m; i++) a[i+j*lda] -= a[i+k*lda]*dot;
        }
        for (j = 0; j < nrhs; j++) {
            dot = b[k+j*ldb];
            for (i = k+1; i < m; i++) dot += a[i+k*lda]*b[i+j*ldb];
            dot *= tau[k];
            b[k+j*ldb] -= dot;
            for (i = k+1; i < m; i++) b[i+j*ldb] -= a[i+k*lda]*dot;
        }
        printf("  After step %d, b=[", k);
        for (i=0;i<m;i++) printf("%.4f ", b[i]); printf("]\n");
        printf("  R diag: "); for (i=0;i<n;i++) printf("%.4f ", a[i+i*lda]); printf("\n");
    }
    printf("After QR, b="); for(i=0;i<m;i++) printf("%.4f ", b[i]); printf("\n");
    /* backsolve */
    double sum;
    for (j = 0; j < nrhs; j++) {
        for (k = minmn-1; k >= 0; k--) {
            sum = b[k+j*ldb];
            for (ii = k+1; ii < n; ii++) sum -= a[k+ii*lda]*b[ii+j*ldb];
            b[k+j*ldb] = (fabs(a[k+k*lda]) > 1e-30) ? sum/a[k+k*lda] : 0.0;
        }
    }
    printf("Solution x=["); for(i=0;i<n;i++) printf("%.6f ", b[i]); printf("]\n");
}

int main(void) {
    double a[] = {1.0, 1.0, 1.0, 1.0, 2.0, 3.0};
    double b[] = {6.0, 5.0, 7.0};
    my_gels(3, 2, 1, a, 3, b, 3);
    return 0;
}
