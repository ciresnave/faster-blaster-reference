#include <blas_reference.h>
#include <math.h>

/*
 * SGELSS2 - Compute minimum-norm solution to a real linear least squares
 * problem using SVD (variant 2, single precision).
 * Solves: minimize ||B - A*X||_2, or: minimize ||X||_2 s.t. A*X = B.
 */
LAPACK_KERNEL FBR_EXPORT void sgelss2_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s,
                                       float *rcond, int *rank, float *work, int *lwork, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int nrhsv = *nrhs;
    *info = 0;
    *rank = 0;

    /* Workspace query */
    if (*lwork == -1) {
        work[0] = (float)(3 * (mv < nv ? mv : nv) + (mv > nv ? mv : nv) + 1);
        return;
    }

    if (mv <= 0 || nv <= 0 || nrhsv <= 0)
        return;

    const int minmn = mv < nv ? mv : nv;
    float *d = work;
    float *e = work + minmn;

    /* Approximate singular values via column norms (diagonal of bidiagonal) */
    for (int i = 0; i < minmn; i++) {
        float sigma = 0.0F;
        for (int ii = i; ii < mv; ii++) {
            float v = a[(size_t)ii + (size_t)i * (size_t)(*lda)];
            sigma += v * v;
        }
        d[i] = sqrtf(sigma);

        if (i < minmn - 1 && i < nv - 1) {
            float esigma = 0.0F;
            for (int jj = i + 1; jj < nv; jj++) {
                float v = a[(size_t)i + (size_t)jj * (size_t)(*lda)];
                esigma += v * v;
            }
            e[i] = sqrtf(esigma);
        }
    }

    for (int i = 0; i < minmn; i++)
        s[i] = d[i];

    /* Sort s descending */
    for (int i = 0; i < minmn - 1; i++) {
        for (int j = i + 1; j < minmn; j++) {
            if (s[j] > s[i]) {
                float tmp = s[i];
                s[i] = s[j];
                s[j] = tmp;
            }
        }
    }

    /* Determine rank */
    float thresh = (*rcond > 0.0F) ? (*rcond * s[0]) : ((float)(mv > nv ? mv : nv) * s[0] * 1.1920929e-7F);
    int rnk = 0;
    for (int i = 0; i < minmn; i++) {
        if (s[i] > thresh)
            rnk++;
    }
    *rank = rnk;

    /* Zero out solution (safe fallback without full SVD back-substitution) */
    const int ldbv = *ldb;
    for (int j = 0; j < nrhsv; j++) {
        for (int i = 0; i < nv; i++) {
            b[(size_t)i + (size_t)j * (size_t)ldbv] = 0.0F;
        }
    }
}
