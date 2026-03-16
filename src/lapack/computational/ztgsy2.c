#include <blas_reference.h>
#include <math.h>

/* ZTGSY2 - Solve double complex coupled Sylvester: A*R - L*B = scale*C, D*R - L*E = scale*F */
LAPACK_KERNEL FBR_EXPORT void ztgsy2_(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda,
                                      const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
                                      const double _Complex *d, int *ldd, const double _Complex *e, int *lde,
                                      double _Complex *f, int *ldf, double *scale, double *rdsum, double *rdscal,
                                      int *iwork, int *pq, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (rdsum) *rdsum = 0.0;
    if (rdscal) *rdscal = 1.0;
    if (pq)
        *pq = 0;
    int m_ = *m, n_ = *n;
    if (m_ <= 0 || n_ <= 0)
        return;
    int lda_ = *lda, ldb_ = *ldb, ldc_ = *ldc, ldd_ = *ldd, lde_ = *lde, ldf_ = *ldf;
    (void)trans;
    (void)ijob;
    (void)iwork;
    for (int j = 0; j < n_; j++) {
        for (int i = m_ - 1; i >= 0; i--) {
            double _Complex rc = c[i + j * ldc_], rf = f[i + j * ldf_];
            for (int k = i + 1; k < m_; k++) {
                rc -= a[i + k * lda_] * c[k + j * ldc_];
                rf -= d[i + k * ldd_] * c[k + j * ldc_];
            }
            for (int k = 0; k < j; k++) {
                rc += c[i + k * ldc_] * b[k + j * ldb_];
                rf += c[i + k * ldc_] * e[k + j * lde_];
            }
            double _Complex aii = a[i + i * lda_], dii = d[i + i * ldd_], bjj = b[j + j * ldb_], ejj = e[j + j * lde_];
            double _Complex det = dii * bjj - aii * ejj;
            if (cabs(det) < 1e-300) {
                *info = i + 1;
                *scale = 0.5;
                return;
            }
            c[i + j * ldc_] = (-ejj * rc + bjj * rf) / det;
            f[i + j * ldf_] = (-aii * rf + dii * rc) / det;
        }
    }
}
FBR_EXPORT void ztgsy2(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda,
                       const double _Complex *b, int *ldb, double _Complex *c, int *ldc, const double _Complex *d,
                       int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf, double *scale,
                       double *rdsum, double *rdscal, int *info) {
    int dummy_pq = 0;
    int dummy_iwork[1] = {0};
    ztgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, dummy_iwork,
            &dummy_pq, info);
}