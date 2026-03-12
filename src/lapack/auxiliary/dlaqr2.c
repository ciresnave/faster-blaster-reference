#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaqr2_(int *wantz, int *n, int *ktop, int *kbot, int *nw, double *h, int *ldh, int *iloz, int *ihiz,
                        double *z, int *ldz, int *ns, int *nd, double *sr, double *si, double *w, int *ldw, double *a,
                        int *lda, int *ldb, double *b, int *ldb_b, double *work, int *lwork) {
    *ns = 0;
    *nd = 0;
}

/* dlaqr2: no-underscore C alias for Fortran-convention dlaqr2_ */
FBR_EXPORT void dlaqr2(int *wantz, int *n, int *ktop, int *kbot, int *nw, double *h, int *ldh, int *iloz, int *ihiz,
                        double *z, int *ldz, int *ns, int *nd, double *sr, double *si, double *w, int *ldw, double *a,
                        int *lda, int *ldb, double *b, int *ldb_b, double *work, int *lwork) {
    dlaqr2_(wantz, n, ktop, kbot, nw, h, ldh, iloz, ihiz, z, ldz, ns, nd, sr, si, w, ldw, a, lda, ldb, b, ldb_b, work, lwork);
}
