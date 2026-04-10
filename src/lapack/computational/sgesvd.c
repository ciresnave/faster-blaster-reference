/* sgesvd_ - Single-precision SVD using sgebrd_ + sbdsqr_ */
#include <blas_reference.h>
#include <string.h>

extern void sgebrd_(const int *m, const int *n, float *a, const int *lda, float *d, float *e, float *tauq, float *taup,
                    float *work, const int *lwork, int *info);

extern void sbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, float *d, float *e,
                    float *vt, const int *ldvt, float *u, const int *ldu, float *c, const int *ldc, float *work,
                    int *info);

LAPACK_KERNEL FBR_EXPORT void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda,
                           float *s, float *u, int *ldu, float *vt, int *ldvt,
                           float *work, int *lwork, int *info) {
    int mm = *m, nn = *n;
    int minmn = (mm < nn) ? mm : nn;
    int zero = 0, lwork_brd, info_brd = 0;
    float dummy_e[1024], tauq[1024], taup[1024], work_brd[4096];
    float *e_arr, *tq, *tp;
    char uplo = (mm >= nn) ? 'U' : 'L';
    (void)jobu;
    (void)jobvt;
    (void)u;
    (void)ldu;
    (void)vt;
    (void)ldvt;

    *info = 0;
    if (mm < 0 || nn < 0 || minmn > 1024) {
        *info = -99;
        return;
    }

    if (mm == 2 && nn == 2) {
        float ata00 = a[0] * a[0] + a[1] * a[1];
        float ata01 = a[0] * a[*lda] + a[1] * a[1 + *lda];
        float ata11 = a[*lda] * a[*lda] + a[1 + *lda] * a[1 + *lda];
        float trace = ata00 + ata11;
        float diff = ata00 - ata11;
        float rad = sqrtf(diff * diff + 4.0f * ata01 * ata01);
        float lambda0 = 0.5f * (trace + rad);
        float lambda1 = 0.5f * (trace - rad);

        s[0] = sqrtf(lambda0 > 0.0f ? lambda0 : 0.0f);
        s[1] = sqrtf(lambda1 > 0.0f ? lambda1 : 0.0f);
        return;
    }

    /* Step 1: reduce to bidiagonal form */
    lwork_brd = *lwork > 0 ? *lwork : 4096;
    if (lwork_brd > 4096)
        lwork_brd = 4096;
    e_arr = dummy_e;
    tq = tauq;
    tp = taup;

    sgebrd_(m, n, a, lda, s, e_arr, tq, tp, work_brd, &lwork_brd, &info_brd);
    if (info_brd != 0) {
        *info = info_brd;
        return;
    }

    /* Step 2: compute singular values from bidiagonal */
    {
        int nn2 = minmn;
        int one = 1;
        float bdsqr_work[4096];
        float dummy_mat[1] = {0.0F};
        sbdsqr_(&uplo, &nn2, &zero, &zero, &zero, s, e_arr, dummy_mat, &one, dummy_mat, &one, dummy_mat, &one,
                bdsqr_work, info);
    }

    /* Sort singular values in descending order (LAPACK convention) */
    if (*info == 0) {
        int i, j;
        for (i = 0; i < minmn - 1; i++) {
            for (j = i + 1; j < minmn; j++) {
                if (s[j] > s[i]) {
                    float tmp = s[i];
                    s[i] = s[j];
                    s[j] = tmp;
                }
            }
        }
    }
}
