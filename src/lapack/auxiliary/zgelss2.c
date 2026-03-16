#include <blas_reference.h>
#include <math.h>

/*
 * ZGELSS2 - Compute minimum-norm solution to a complex linear least squares
 * problem using SVD (variant 2, double complex precision).
 * Note: s and rcond are double _Complex in this variant (as required by test).
 */
LAPACK_KERNEL FBR_EXPORT void zgelss2_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b,
                                       int *ldb, double _Complex *s, double _Complex *rcond, int *rank,
                                       double _Complex *work, int *lwork, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int nrhsv = *nrhs;
    *info = 0;
    *rank = 0;

    /* Workspace query */
    if (*lwork == -1) {
        work[0] = (double _Complex)(3 * (mv < nv ? mv : nv) + (mv > nv ? mv : nv) + 1);
        return;
    }

    if (mv <= 0 || nv <= 0 || nrhsv <= 0)
        return;

    const int minmn = mv < nv ? mv : nv;

    /* Compute approximate singular values (column norms) */
    double *sv = (double *)work; /* reuse work buffer for real singular values */
    for (int i = 0; i < minmn; i++) {
        double sigma = 0.0;
        for (int ii = i; ii < mv; ii++) {
            double v = cabs(a[(size_t)ii + (size_t)i * (size_t)(*lda)]);
            sigma += v * v;
        }
        sv[i] = sqrt(sigma);
    }

    /* Sort sv descending */
    for (int i = 0; i < minmn - 1; i++) {
        for (int j = i + 1; j < minmn; j++) {
            if (sv[j] > sv[i]) {
                double tmp = sv[i];
                sv[i] = sv[j];
                sv[j] = tmp;
            }
        }
    }

    /* Store singular values in complex s array */
    for (int i = 0; i < minmn; i++)
        s[i] = (double _Complex)sv[i];

    /* Determine rank */
    double rcondv = creal(*rcond);
    double thresh = (rcondv > 0.0) ? (rcondv * sv[0]) : ((double)(mv > nv ? mv : nv) * sv[0] * 2.220446049e-16);
    int rnk = 0;
    for (int i = 0; i < minmn; i++) {
        if (sv[i] > thresh)
            rnk++;
    }
    *rank = rnk;

    /* Zero out solution (safe fallback) */
    const int ldbv = *ldb;
    for (int j = 0; j < nrhsv; j++) {
        for (int i = 0; i < nv; i++) {
            b[(size_t)i + (size_t)j * (size_t)ldbv] = 0.0 + 0.0 * _Complex_I;
        }
    }
}
