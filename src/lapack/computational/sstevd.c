#include <blas_reference.h>

extern void ssterf_(const int *n, float *d, float *e, int *info);
extern void sstedc_(const char *compz, const int *n, float *d, float *e, float *z, const int *ldz, float *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);

static char fb_sstevd_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

LAPACK_KERNEL FBR_EXPORT void sstevd_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work,
                                      int *lwork, int *iwork, int *liwork, int *info) {
    const int jobz_raw = (jobz != NULL) ? (unsigned char)jobz[0] : 0;
    const char jobz_val = fb_sstevd_upper((char)jobz_raw);
    const int n_val = (n != NULL) ? *n : -1;
    const int want_vectors = (jobz_val == 'V');
    const int query = ((lwork != NULL) && (*lwork == -1)) || ((liwork != NULL) && (*liwork == -1));
    const int recommended_lwork = want_vectors ? ((n_val > 1) ? (6 * n_val * n_val) : 1) : 1;
    const int recommended_liwork = want_vectors ? ((n_val > 1) ? ((6 * n_val) + 6) : 1) : 1;
    const int ldz_val = (ldz != NULL) ? *ldz : 0;

    if (info == NULL) {
        return;
    }
    *info = 0;
    if (work != NULL) {
        work[0] = (float)recommended_lwork;
    }
    if (iwork != NULL) {
        iwork[0] = recommended_liwork;
    }

    if (jobz_val != 'N' && jobz_val != 'V') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (want_vectors && (ldz == NULL || ldz_val < ((n_val > 0) ? n_val : 1))) {
        *info = -6;
        return;
    }
    if (work == NULL || lwork == NULL) {
        *info = -8;
        return;
    }
    if (iwork == NULL || liwork == NULL) {
        *info = -10;
        return;
    }
    if (query) {
        return;
    }
    if (*lwork < recommended_lwork) {
        *info = -8;
        return;
    }
    if (*liwork < recommended_liwork) {
        *info = -10;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (d == NULL) {
        *info = 1;
        return;
    }
    if (n_val > 1 && e == NULL) {
        *info = 1;
        return;
    }
    if (want_vectors && z == NULL) {
        *info = 1;
        return;
    }
    if (n_val == 1) {
        if (want_vectors) {
            z[0] = 1.0F;
        }
        return;
    }

    if (want_vectors) {
        const char compz = 'I';
        sstedc_(&compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info);
    } else {
        ssterf_(n, d, e, info);
    }
}
