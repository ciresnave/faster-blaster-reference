#include <blas_reference.h>

extern void sgges_(char *jobvsl, char *jobvsr, char *sort, int (*selctg)(float *, float *, float *), int *n, float *a,
                   int *lda, float *b, int *ldb, int *sdim, float *alphar, float *alphai, float *beta, float *vsl,
                   int *ldvsl, float *vsr, int *ldvsr, float *work, int *lwork, int *bwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sggesx_(char *jobvsl, char *jobvsr, char *sort, int (*selctg)(float *, float *, float *),
                                      char *sense, int *n, float *a, int *lda, float *b, int *ldb, int *sdim,
                                      float *alphar, float *alphai, float *beta, float *vsl, int *ldvsl, float *vsr,
                                      int *ldvsr, float *rconde, float *rcondv, float *work, int *lwork, int *iwork,
                                      int *liwork, int *bwork, int *info) {
    if (sense && *sense != 'N') {
        *info = -5;
        return;
    }

    if (liwork && *liwork == -1) {
        if (iwork) {
            iwork[0] = 1;
        }
        if (work && lwork) {
            int query_lwork = -1;
            sgges_(jobvsl, jobvsr, sort, selctg, n, a, lda, b, ldb, sdim, alphar, alphai, beta, vsl, ldvsl, vsr, ldvsr,
                   work, &query_lwork, bwork, info);
        } else if (info) {
            *info = 0;
        }
        return;
    }

    if (rconde) {
        rconde[0] = 1.0f;
    }
    if (rcondv) {
        rcondv[0] = 1.0f;
    }
    if (iwork && liwork && *liwork > 0) {
        iwork[0] = 0;
    }

    sgges_(jobvsl, jobvsr, sort, selctg, n, a, lda, b, ldb, sdim, alphar, alphai, beta, vsl, ldvsl, vsr, ldvsr, work,
           lwork, bwork, info);
}
