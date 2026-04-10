#include <blas_reference.h>

static double fb_absd(double value) {
    return value < 0.0 ? -value : value;
}

LAPACK_AUX FBR_EXPORT void dlar1v_(const int *n, const int *b1, const int *bn, const double *lamb, const double *d,
                                   const double *l, const double *ld, const double *lld, const double *pivmin,
                                   const double *gaptol, double *z, const int *wantnc, int *negcnt, double *ztz,
                                   double *mingma, int *r, int *isuppz, double *work) {
    int size = *n;
    int first = *b1;
    int last = *bn;
    double lambda = *lamb;
    double pivot = (*pivmin > 0.0) ? *pivmin : 1.0e-12;
    double gap = (*gaptol > 0.0) ? *gaptol : 0.0;
    double best_weight = -1.0;
    double min_gamma = 0.0;
    int best_index = 0;

    *negcnt = 0;
    *ztz = 0.0;
    *mingma = 0.0;
    *r = 0;
    isuppz[0] = 0;
    isuppz[1] = 0;

    if (size <= 0 || first < 1 || last < first || first > size) {
        return;
    }
    if (last > size) {
        last = size;
    }

    for (int i = 0; i < size; ++i) {
        z[i] = 0.0;
        work[i] = 0.0;
    }

    for (int i = first - 1; i < last; ++i) {
        double gamma = d[i] - lambda;
        if (i > 0) {
            gamma -= ld[i - 1];
        }
        if (i < size - 1) {
            gamma -= l[i] * ld[i];
            gamma += 0.5 * lld[i];
        }

        if (fb_absd(gamma) < pivot) {
            gamma = (gamma < 0.0) ? -pivot : pivot;
        }

        if (gamma < 0.0) {
            (*negcnt)++;
        }

        z[i] = 1.0 / gamma;
        work[i] = fb_absd(z[i]);
        *ztz += z[i] * z[i];

        if (best_index == 0 || work[i] > best_weight) {
            best_weight = work[i];
            best_index = i + 1;
        }

        if (min_gamma == 0.0 || fb_absd(gamma) < min_gamma) {
            min_gamma = fb_absd(gamma);
        }
    }

    *mingma = min_gamma;
    *r = best_index;
    isuppz[0] = first;
    isuppz[1] = last;

    if (*wantnc != 0 && gap > 0.0) {
        while (isuppz[0] <= isuppz[1] && fb_absd(z[isuppz[0] - 1]) <= gap) {
            isuppz[0]++;
        }
        while (isuppz[1] >= isuppz[0] && fb_absd(z[isuppz[1] - 1]) <= gap) {
            isuppz[1]--;
        }
        if (isuppz[0] > isuppz[1]) {
            isuppz[0] = best_index;
            isuppz[1] = best_index;
        }
    }
}
