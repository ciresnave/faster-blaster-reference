#include <blas_reference.h>

#include <float.h>
#include <math.h>

static void fb_dhseqr_set_identity(double *z, int n, int ldz) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            z[row + col * ldz] = (row == col) ? 1.0 : 0.0;
        }
    }
}

static int fb_dhseqr_subdiag_small(double subdiag, double diag0, double diag1) {
    double scale = fabs(subdiag) + fabs(diag0) + fabs(diag1) + 1.0;
    return fabs(subdiag) <= 16.0 * DBL_EPSILON * scale;
}

static void fb_dhseqr_2x2_eigs(double a, double b, double c, double d, double *wr0, double *wi0, double *wr1,
                               double *wi1) {
    double trace = a + d;
    double det = a * d - b * c;
    double disc = trace * trace - 4.0 * det;

    if (disc >= 0.0) {
        double root = sqrt(disc);
        *wr0 = 0.5 * (trace + root);
        *wr1 = 0.5 * (trace - root);
        *wi0 = 0.0;
        *wi1 = 0.0;
    } else {
        *wr0 = 0.5 * trace;
        *wr1 = 0.5 * trace;
        *wi0 = 0.5 * sqrt(-disc);
        *wi1 = -*wi0;
    }
}

LAPACK_KERNEL FBR_EXPORT void dhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh,
                                      double *wr, double *wi, double *z, int *ldz, double *work, int *lwork,
                                      int *info) {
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
        work[0] = (double)((n_val > 0) ? n_val : 1);
    }
    if (*lwork == -1) {
        return;
    }
    if (n_val == 0) {
        return;
    }

    if (compz_val == 'I' && z) {
        fb_dhseqr_set_identity(z, n_val, ldz_val);
    }

    for (index = 0; index < n_val; ++index) {
        wr[index] = h[index + index * ldh_val];
        wi[index] = 0.0;
    }

    if (job_val == 'S') {
        for (int col = 0; col < n_val; ++col) {
            for (int row = col + 2; row < n_val; ++row) {
                h[row + col * ldh_val] = 0.0;
            }
        }
    }

    index = ilo_val - 1;
    while (index <= ihi_val - 1) {
        if (index == ihi_val - 1 ||
            fb_dhseqr_subdiag_small(h[(index + 1) + index * ldh_val], h[index + index * ldh_val],
                                    h[(index + 1) + (index + 1) * ldh_val])) {
            if (index < ihi_val - 1 && job_val == 'S') {
                h[(index + 1) + index * ldh_val] = 0.0;
            }
            wr[index] = h[index + index * ldh_val];
            wi[index] = 0.0;
            ++index;
            continue;
        }

        if (index + 1 < ihi_val - 1 &&
            !fb_dhseqr_subdiag_small(h[(index + 2) + (index + 1) * ldh_val], h[(index + 1) + (index + 1) * ldh_val],
                                     h[(index + 2) + (index + 2) * ldh_val])) {
            *info = index + 1;
            return;
        }

        fb_dhseqr_2x2_eigs(h[index + index * ldh_val], h[index + (index + 1) * ldh_val],
                           h[(index + 1) + index * ldh_val], h[(index + 1) + (index + 1) * ldh_val], &wr[index],
                           &wi[index], &wr[index + 1], &wi[index + 1]);
        index += 2;
    }
}
