#include <blas_reference.h>

#include <stddef.h>
#include <stdlib.h>

extern void cstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);

static char fb_cstedc_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

static void fb_cstedc_copy_complex(int n, const float _Complex *src, float _Complex *dst, int lddst) {
    for (int col = 0; col < n; col++) {
        for (int row = 0; row < n; row++) {
            dst[row + ((ptrdiff_t)col * lddst)] = src[row + ((ptrdiff_t)col * n)];
        }
    }
}

static void fb_cstedc_mul_complex(int n, const float _Complex *lhs, int ldlhs, const float _Complex *rhs,
                                  float _Complex *dst, int lddst) {
    for (int col = 0; col < n; col++) {
        for (int row = 0; row < n; row++) {
            float _Complex accum = 0.0F;

            for (int k = 0; k < n; k++) {
                accum += lhs[row + ((ptrdiff_t)k * ldlhs)] * rhs[k + ((ptrdiff_t)col * n)];
            }

            dst[row + ((ptrdiff_t)col * lddst)] = accum;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void cstedc_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz,
                                      float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork,
                                      int *liwork, int *info) {
    const char compz_val = fb_cstedc_upper((compz != NULL) ? compz[0] : (char)0);
    const int n_val = (n != NULL) ? *n : -1;
    const int query = ((lwork != NULL) && (*lwork == -1)) || ((lrwork != NULL) && (*lrwork == -1)) ||
                      ((liwork != NULL) && (*liwork == -1));
    const int recommended_lwork = (n_val > 1) ? (n_val * n_val) : 1;
    const int recommended_lrwork = (n_val > 1) ? ((7 * n_val * n_val) + (6 * n_val)) : 1;
    const int recommended_liwork = (n_val > 1) ? (6 * n_val) + 6 : 1;
    const int ldz_val = (ldz != NULL) ? *ldz : 0;

    if (info == NULL) {
        return;
    }
    *info = 0;
    if (work != NULL) {
        work[0] = (float)recommended_lwork;
    }
    if (rwork != NULL) {
        rwork[0] = (float)recommended_lrwork;
    }
    if (iwork != NULL) {
        iwork[0] = recommended_liwork;
    }

    if (compz_val != 'N' && compz_val != 'I' && compz_val != 'V') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (compz_val != 'N') {
        if (ldz == NULL || ldz_val < ((n_val > 0) ? n_val : 1)) {
            *info = -6;
            return;
        }
    }
    if (work == NULL || lwork == NULL) {
        *info = -8;
        return;
    }
    if (rwork == NULL || lrwork == NULL) {
        *info = -10;
        return;
    }
    if (iwork == NULL || liwork == NULL) {
        *info = -12;
        return;
    }
    if (query) {
        return;
    }
    if (*lwork < recommended_lwork) {
        *info = -8;
        return;
    }
    if (*lrwork < recommended_lrwork) {
        *info = -10;
        return;
    }
    if (*liwork < recommended_liwork) {
        *info = -12;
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
    if (compz_val != 'N' && z == NULL) {
        *info = 1;
        return;
    }
    if (n_val == 1) {
        if (compz_val == 'I') {
            z[0] = 1.0F;
        }
        return;
    }

    {
        char stegr_jobz = (compz_val == 'N') ? 'N' : 'V';
        char stegr_range = 'A';
        int stegr_m = 0;
        int stegr_ldz = (n_val > 0) ? n_val : 1;
        int stegr_lwork = (n_val > 1) ? (18 * n_val) : 1;
        int stegr_liwork = (n_val > 1) ? (10 * n_val) : 1;
        float stegr_vl = 0.0F;
        float stegr_vu = 0.0F;
        int stegr_il = 0;
        int stegr_iu = 0;
        float stegr_abstol = 0.0F;
        float _Complex *eigvecs = NULL;
        float *stegr_w = NULL;
        float *stegr_work = NULL;
        int *stegr_iwork = NULL;
        int *isuppz = NULL;
        float _Complex *input_z = NULL;
        float _Complex *output_z = NULL;

        if (compz_val != 'N') {
            eigvecs = (float _Complex *)malloc((size_t)n_val * (size_t)n_val * sizeof(float _Complex));
            if (eigvecs == NULL) {
                *info = 1;
                return;
            }
        }
        stegr_w = (float *)malloc((size_t)n_val * sizeof(float));
        stegr_work = (float *)malloc((size_t)stegr_lwork * sizeof(float));
        stegr_iwork = (int *)malloc((size_t)stegr_liwork * sizeof(int));
        isuppz = (int *)malloc((size_t)(2 * n_val) * sizeof(int));

        if (stegr_w == NULL || stegr_work == NULL || stegr_iwork == NULL || isuppz == NULL) {
            free(eigvecs);
            free(stegr_w);
            free(stegr_work);
            free(stegr_iwork);
            free(isuppz);
            *info = 1;
            return;
        }

        if (compz_val == 'V') {
            input_z = (float _Complex *)malloc((size_t)n_val * (size_t)n_val * sizeof(float _Complex));
            output_z = (float _Complex *)malloc((size_t)n_val * (size_t)n_val * sizeof(float _Complex));
            if (input_z == NULL || output_z == NULL) {
                free(eigvecs);
                free(stegr_w);
                free(stegr_work);
                free(stegr_iwork);
                free(isuppz);
                free(input_z);
                free(output_z);
                *info = 1;
                return;
            }
            for (int col = 0; col < n_val; col++) {
                for (int row = 0; row < n_val; row++) {
                    input_z[row + ((ptrdiff_t)col * n_val)] = z[row + ((ptrdiff_t)col * ldz_val)];
                }
            }
        }

        cstegr_(&stegr_jobz, &stegr_range, n, d, e, &stegr_vl, &stegr_vu, &stegr_il, &stegr_iu, &stegr_abstol, &stegr_m,
                stegr_w, eigvecs, &stegr_ldz, isuppz, stegr_work, &stegr_lwork, stegr_iwork, &stegr_liwork, info);

        if (*info == 0) {
            for (int idx = 0; idx < stegr_m; idx++) {
                d[idx] = stegr_w[idx];
            }
        }

        if (*info == 0 && compz_val != 'N') {
            if (compz_val == 'I') {
                fb_cstedc_copy_complex(n_val, eigvecs, z, ldz_val);
            } else {
                fb_cstedc_mul_complex(n_val, input_z, n_val, eigvecs, output_z, n_val);
                for (int col = 0; col < n_val; col++) {
                    for (int row = 0; row < n_val; row++) {
                        z[row + ((ptrdiff_t)col * ldz_val)] = output_z[row + ((ptrdiff_t)col * n_val)];
                    }
                }
            }
        }

        free(eigvecs);
        free(stegr_w);
        free(stegr_work);
        free(stegr_iwork);
        free(isuppz);
        free(input_z);
        free(output_z);
    }
}
