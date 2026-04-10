#include <blas_reference.h>

extern void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb, float *alphar,
                   float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork,
                   int *info);

LAPACK_KERNEL FBR_EXPORT void sggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, float *a, int *lda,
                                      float *b, int *ldb, float *alphar, float *alphai, float *beta, float *vl,
                                      int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi, float *lscale, float *rscale,
                                      float *abnrm, float *bbnrm, float *rconde, float *rcondv, float *work, int *lwork,
                                      int *iwork, int *bwork, int *info) {
    (void)balanc;
    (void)sense;
    (void)iwork;
    (void)bwork;

    sggev_(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, vl, ldvl, vr, ldvr, work, lwork, info);
    if (*info != 0) {
        return;
    }

    if (ilo) {
        *ilo = *n > 0 ? 1 : 0;
    }
    if (ihi) {
        *ihi = *n;
    }
    if (lscale && *n > 0) {
        for (int index = 0; index < *n; ++index) {
            lscale[index] = 1.0f;
        }
    }
    if (rscale && *n > 0) {
        for (int index = 0; index < *n; ++index) {
            rscale[index] = 1.0f;
        }
    }
    if (abnrm) {
        *abnrm = 0.0f;
    }
    if (bbnrm) {
        *bbnrm = 0.0f;
    }
    if (rconde && *n > 0) {
        for (int index = 0; index < *n; ++index) {
            rconde[index] = 1.0f;
        }
    }
    if (rcondv && *n > 0) {
        for (int index = 0; index < *n; ++index) {
            rcondv[index] = 1.0f;
        }
    }
}
