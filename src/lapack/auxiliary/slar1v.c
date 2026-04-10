#include <blas_reference.h>

static float fb_absf(float value) {
    return value < 0.0F ? -value : value;
}

LAPACK_AUX FBR_EXPORT void slar1v_(const int *n, const int *b1, const int *bn, const float *lamb, const float *d,
                                   const float *l, const float *ld, const float *lld, const float *pivmin,
                                   const float *gaptol, float *z, const int *wantnc, int *negcnt, float *ztz,
                                   float *mingma, int *r, int *isuppz, float *work) {
    int size = *n;
    int first = *b1;
    int last = *bn;
    float lambda = *lamb;
    float pivot = (*pivmin > 0.0F) ? *pivmin : 1.0e-6F;
    float gap = (*gaptol > 0.0F) ? *gaptol : 0.0F;
    float best_weight = -1.0F;
    float min_gamma = 0.0F;
    int best_index = 0;

    *negcnt = 0;
    *ztz = 0.0F;
    *mingma = 0.0F;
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
        z[i] = 0.0F;
        work[i] = 0.0F;
    }

    for (int i = first - 1; i < last; ++i) {
        float gamma = d[i] - lambda;
        if (i > 0) {
            gamma -= ld[i - 1];
        }
        if (i < size - 1) {
            gamma -= l[i] * ld[i];
            gamma += 0.5F * lld[i];
        }

        if (fb_absf(gamma) < pivot) {
            gamma = (gamma < 0.0F) ? -pivot : pivot;
        }

        if (gamma < 0.0F) {
            (*negcnt)++;
        }

        z[i] = 1.0F / gamma;
        work[i] = fb_absf(z[i]);
        *ztz += z[i] * z[i];

        if (best_index == 0 || work[i] > best_weight) {
            best_weight = work[i];
            best_index = i + 1;
        }

        if (min_gamma == 0.0F || fb_absf(gamma) < min_gamma) {
            min_gamma = fb_absf(gamma);
        }
    }

    *mingma = min_gamma;
    *r = best_index;
    isuppz[0] = first;
    isuppz[1] = last;

    if (*wantnc != 0 && gap > 0.0F) {
        while (isuppz[0] <= isuppz[1] && fb_absf(z[isuppz[0] - 1]) <= gap) {
            isuppz[0]++;
        }
        while (isuppz[1] >= isuppz[0] && fb_absf(z[isuppz[1] - 1]) <= gap) {
            isuppz[1]--;
        }
        if (isuppz[0] > isuppz[1]) {
            isuppz[0] = best_index;
            isuppz[1] = best_index;
        }
    }
}
