#include <blas_reference.h>
#include <float.h>
#include <math.h>

static float fbr_slagts_default_tol(const float *a, const float *b, const float *d, int n) {
    float tol = fabsf(a[0]);

    if (n > 1) {
        tol = fmaxf(tol, fmaxf(fabsf(a[1]), fabsf(b[0])));
    }
    for (int k = 2; k < n; ++k) {
        tol = fmaxf(tol, fmaxf(fabsf(a[k]), fmaxf(fabsf(b[k - 1]), fabsf(d[k - 2]))));
    }

    tol *= FLT_EPSILON;
    if (tol == 0.0F) {
        tol = FLT_EPSILON;
    }
    return tol;
}

LAPACK_AUX FBR_EXPORT void slagts_(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y,
                                   float *tol, int *info) {
    *info = 0;
    if ((*job == 0) || (*job < -2) || (*job > 2)) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*n == 0) {
        return;
    }

    const int nn = *n;
    const float sfmin = FLT_MIN;
    const float bignum = 1.0F / sfmin;
    const int abs_job = (*job < 0) ? -(*job) : *job;

    if ((*job < 0) && (*tol <= 0.0F)) {
        *tol = fbr_slagts_default_tol(a, b, d, nn);
    }

    if (abs_job == 1) {
        for (int k = 1; k < nn; ++k) {
            if (in[k - 1] == 0) {
                y[k] -= c[k - 1] * y[k - 1];
            } else {
                float temp = y[k - 1];
                y[k - 1] = y[k];
                y[k] = temp - (c[k - 1] * y[k]);
            }
        }

        for (int k = nn - 1; k >= 0; --k) {
            float temp = y[k];
            if (k <= nn - 2) {
                temp -= b[k] * y[k + 1];
            }
            if (k <= nn - 3) {
                temp -= d[k] * y[k + 2];
            }

            float ak = a[k];
            if (*job > 0) {
                const float abs_ak = fabsf(ak);
                if (abs_ak < 1.0F) {
                    if (abs_ak < sfmin) {
                        if ((abs_ak == 0.0F) || ((fabsf(temp) * sfmin) > abs_ak)) {
                            *info = k + 1;
                            return;
                        }
                        temp *= bignum;
                        ak *= bignum;
                    } else if (fabsf(temp) > (abs_ak * bignum)) {
                        *info = k + 1;
                        return;
                    }
                }
            } else {
                float pert = copysignf(*tol, ak);
                for (;;) {
                    const float abs_ak = fabsf(ak);
                    if (abs_ak < 1.0F) {
                        if (abs_ak < sfmin) {
                            if ((abs_ak == 0.0F) || ((fabsf(temp) * sfmin) > abs_ak)) {
                                ak += pert;
                                pert += pert;
                                continue;
                            }
                            temp *= bignum;
                            ak *= bignum;
                        } else if (fabsf(temp) > (abs_ak * bignum)) {
                            ak += pert;
                            pert += pert;
                            continue;
                        }
                    }
                    break;
                }
            }

            y[k] = temp / ak;
        }
        return;
    }

    for (int k = 0; k < nn; ++k) {
        float temp = y[k];
        if (k >= 1) {
            temp -= b[k - 1] * y[k - 1];
        }
        if (k >= 2) {
            temp -= d[k - 2] * y[k - 2];
        }

        float ak = a[k];
        if (*job > 0) {
            const float abs_ak = fabsf(ak);
            if (abs_ak < 1.0F) {
                if (abs_ak < sfmin) {
                    if ((abs_ak == 0.0F) || ((fabsf(temp) * sfmin) > abs_ak)) {
                        *info = k + 1;
                        return;
                    }
                    temp *= bignum;
                    ak *= bignum;
                } else if (fabsf(temp) > (abs_ak * bignum)) {
                    *info = k + 1;
                    return;
                }
            }
        } else {
            float pert = copysignf(*tol, ak);
            for (;;) {
                const float abs_ak = fabsf(ak);
                if (abs_ak < 1.0F) {
                    if (abs_ak < sfmin) {
                        if ((abs_ak == 0.0F) || ((fabsf(temp) * sfmin) > abs_ak)) {
                            ak += pert;
                            pert += pert;
                            continue;
                        }
                        temp *= bignum;
                        ak *= bignum;
                    } else if (fabsf(temp) > (abs_ak * bignum)) {
                        ak += pert;
                        pert += pert;
                        continue;
                    }
                }
                break;
            }
        }

        y[k] = temp / ak;
    }

    for (int k = nn - 1; k >= 1; --k) {
        if (in[k - 1] == 0) {
            y[k - 1] -= c[k - 1] * y[k];
        } else {
            float temp = y[k - 1];
            y[k - 1] = y[k];
            y[k] = temp - (c[k - 1] * y[k]);
        }
    }
}
