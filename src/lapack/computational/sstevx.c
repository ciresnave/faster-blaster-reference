#include <blas_reference.h>

#include <stdlib.h>

extern void sstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);

static char fb_sstevx_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

LAPACK_KERNEL FBR_EXPORT void sstevx_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu,
                                      int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz,
                                      float *work, int *iwork, int *info) {
    const char jobz_val = fb_sstevx_upper((jobz != NULL) ? jobz[0] : (char)0);
    const char range_val = fb_sstevx_upper((range != NULL) ? range[0] : (char)0);
    const int n_val = (n != NULL) ? *n : -1;
    const int want_vectors = (jobz_val == 'V');
    const int recommended_lwork = (n_val > 1) ? (18 * n_val) : 1;
    const int recommended_liwork = (n_val > 1) ? (10 * n_val) : 1;
    int ldz_val = 1;

    if (info == NULL) {
        return;
    }

    *info = 0;
    if (m != NULL) {
        *m = 0;
    }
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
    if (range_val != 'A' && range_val != 'V' && range_val != 'I') {
        *info = -2;
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (range_val == 'V') {
        if (vl == NULL) {
            *info = -6;
            return;
        }
        if (vu == NULL || *vu <= *vl) {
            *info = -7;
            return;
        }
    }
    if (range_val == 'I') {
        if (il == NULL || *il < 1 || *il > ((n_val > 0) ? n_val : 1)) {
            *info = -8;
            return;
        }
        if (iu == NULL || *iu < *il || *iu > n_val) {
            *info = -9;
            return;
        }
    }
    if (want_vectors) {
        if (ldz == NULL) {
            *info = -14;
            return;
        }
        ldz_val = *ldz;
        if (ldz_val < ((n_val > 0) ? n_val : 1)) {
            *info = -14;
            return;
        }
    }
    if (n_val == 0) {
        return;
    }
    if (d == NULL || w == NULL) {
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

    {
        int lwork_val = recommended_lwork;
        int liwork_val = recommended_liwork;
        int *isuppz = want_vectors ? (int *)malloc((size_t)(2 * ((n_val > 0) ? n_val : 1)) * sizeof(int)) : NULL;
        float *tmp_work = (float *)malloc((size_t)lwork_val * sizeof(float));
        int *tmp_iwork = (int *)malloc((size_t)liwork_val * sizeof(int));
        float *z_ptr = want_vectors ? z : NULL;
        int dummy_ldz = 1;
        int *ldz_ptr = want_vectors ? ldz : &dummy_ldz;

        if (tmp_work == NULL || tmp_iwork == NULL || (want_vectors && isuppz == NULL)) {
            free(isuppz);
            free(tmp_work);
            free(tmp_iwork);
            *info = 1;
            return;
        }

        sstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z_ptr, ldz_ptr, isuppz, tmp_work, &lwork_val,
                tmp_iwork, &liwork_val, info);

        free(isuppz);
        free(tmp_work);
        free(tmp_iwork);
    }
}
