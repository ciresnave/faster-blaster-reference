#include <blas_reference.h>

extern void sstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sstevr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu,
                                      int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz,
                                      int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    sstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
