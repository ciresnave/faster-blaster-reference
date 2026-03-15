#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqr2_(int *wantz, int *n, int *ktop, int *kbot, int *nw, float *h, int *ldh, int *iloz, int *ihiz,
                        float *z, int *ldz, int *ns, int *nd, float *sr, float *si, float *w, int *ldw, float *a,
                        int *lda, int *ldb, float *b, int *ldb_b, float *work, int *lwork) {
    *ns = 0;
    *nd = 0;
}

/* slaqr2: no-underscore C alias for Fortran-convention slaqr2_ */
FBR_EXPORT void slaqr2(int *wantz, int *n, int *ktop, int *kbot, int *nw, float *h, int *ldh, int *iloz, int *ihiz,
                        float *z, int *ldz, int *ns, int *nd, float *sr, float *si, float *w, int *ldw, float *a,
                        int *lda, int *ldb, float *b, int *ldb_b, float *work, int *lwork) {
    slaqr2_(wantz, n, ktop, kbot, nw, h, ldh, iloz, ihiz, z, ldz, ns, nd, sr, si, w, ldw, a, lda, ldb, b, ldb_b, work, lwork);
}
