#include <blas_reference.h>

extern void dstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                    int *iwork, int *liwork, int *info);

LAPACK_KERNEL FBR_EXPORT void dstevr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu,
                                      int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz,
                                      int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    dstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
