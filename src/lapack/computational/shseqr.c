#include <blas_reference.h>

#include <float.h>
#include <math.h>

static void fb_shseqr_set_identity(float *z, int n, int ldz) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            z[row + col * ldz] = (row == col) ? 1.0f : 0.0f;
        }
    }
}

static int fb_shseqr_subdiag_small(float subdiag, float diag0, float diag1) {
    float scale = fabsf(subdiag) + fabsf(diag0) + fabsf(diag1) + 1.0f;
    return fabsf(subdiag) <= 16.0f * FLT_EPSILON * scale;
}

static void fb_shseqr_2x2_eigs(float a, float b, float c, float d, float *wr0, float *wi0, float *wr1, float *wi1) {
    float trace = a + d;
    float det = a * d - b * c;
    float disc = trace * trace - 4.0f * det;

    if (disc >= 0.0f) {
        float root = sqrtf(disc);
        *wr0 = 0.5f * (trace + root);
        *wr1 = 0.5f * (trace - root);
        *wi0 = 0.0f;
        *wi1 = 0.0f;
    } else {
        *wr0 = 0.5f * trace;
        *wr1 = 0.5f * trace;
        *wi0 = 0.5f * sqrtf(-disc);
        *wi1 = -*wi0;
    }
}

LAPACK_KERNEL FBR_EXPORT void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr,
                                      float *wi, float *z, int *ldz, float *work, int *lwork, int *info) {
    int n_val;
    int ilo_val;
    int ihi_val;
    int ldh_val;
    int ldz_val;
    char job_val;
    char compz_val;
    int index;

    if (!info) {
        return;
    }
    *info = 0;

    if (!job) {
        *info = -1;
        return;
    }
    if (!compz) {
        *info = -2;
        return;
    }
    if (!n || !ilo || !ihi || !ldh || !ldz || !lwork) {
        return;
    }

    n_val = *n;
    ilo_val = *ilo;
    ihi_val = *ihi;
    ldh_val = *ldh;
    ldz_val = *ldz;
    job_val = job[0];
    compz_val = compz[0];

    if (job_val != 'E' && job_val != 'S') {
        *info = -1;
        return;
    }
    if (compz_val != 'N' && compz_val != 'I' && compz_val != 'V') {
        *info = -2;
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (n_val > 0 && (ilo_val < 1 || ilo_val > n_val)) {
        *info = -4;
        return;
    }
    if (n_val > 0 && (ihi_val < ilo_val || ihi_val > n_val)) {
        *info = -5;
        return;
    }
    if (ldh_val < ((n_val > 0) ? n_val : 1)) {
        *info = -7;
        return;
    }
    if (compz_val != 'N' && ldz_val < ((n_val > 0) ? n_val : 1)) {
        *info = -11;
        return;
    }
    if (*lwork != -1 && *lwork < ((n_val > 0) ? n_val : 1)) {
        *info = -13;
        return;
    }

    if (work) {
        work[0] = (float)((n_val > 0) ? n_val : 1);
    }
    if (*lwork == -1) {
        return;
    }
    if (n_val == 0) {
        return;
    }

    if (compz_val == 'I' && z) {
        fb_shseqr_set_identity(z, n_val, ldz_val);
    }

    for (index = 0; index < n_val; ++index) {
        wr[index] = h[index + index * ldh_val];
        wi[index] = 0.0f;
    }

    if (job_val == 'S') {
        for (int col = 0; col < n_val; ++col) {
            for (int row = col + 2; row < n_val; ++row) {
                h[row + col * ldh_val] = 0.0f;
            }
        }
    }

    index = ilo_val - 1;
    while (index <= ihi_val - 1) {
        if (index == ihi_val - 1 ||
            fb_shseqr_subdiag_small(h[(index + 1) + index * ldh_val], h[index + index * ldh_val],
                                    h[(index + 1) + (index + 1) * ldh_val])) {
            if (index < ihi_val - 1 && job_val == 'S') {
                h[(index + 1) + index * ldh_val] = 0.0f;
            }
            wr[index] = h[index + index * ldh_val];
            wi[index] = 0.0f;
            ++index;
            continue;
        }

        if (index + 1 < ihi_val - 1 &&
            !fb_shseqr_subdiag_small(h[(index + 2) + (index + 1) * ldh_val], h[(index + 1) + (index + 1) * ldh_val],
                                     h[(index + 2) + (index + 2) * ldh_val])) {
            *info = index + 1;
            return;
        }

        fb_shseqr_2x2_eigs(h[index + index * ldh_val], h[index + (index + 1) * ldh_val],
                           h[(index + 1) + index * ldh_val], h[(index + 1) + (index + 1) * ldh_val], &wr[index],
                           &wi[index], &wr[index + 1], &wi[index + 1]);
        index += 2;
    }
}
