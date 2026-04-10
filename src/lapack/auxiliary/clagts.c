#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <float.h>
#include <math.h>

static float fbr_clagts_abs(float _Complex value) {
    return hypotf(crealf(value), cimagf(value));
}

static float fbr_clagts_default_tol(const float _Complex *a, const float _Complex *b, const float _Complex *d, int n) {
    float tol = fbr_clagts_abs(a[0]);

    if (n > 1) {
        tol = fmaxf(tol, fmaxf(fbr_clagts_abs(a[1]), fbr_clagts_abs(b[0])));
    }
    for (int k = 2; k < n; ++k) {
        tol = fmaxf(tol, fmaxf(fbr_clagts_abs(a[k]), fmaxf(fbr_clagts_abs(b[k - 1]), fbr_clagts_abs(d[k - 2]))));
    }

    tol *= FLT_EPSILON;
    if (tol == 0.0F) {
        tol = FLT_EPSILON;
    }
    return tol;
}

static float _Complex fbr_clagts_perturb(float tol, float _Complex value) {
    const float magnitude = fbr_clagts_abs(value);
    if (magnitude == 0.0F) {
        return tol + (0.0F * _Complex_I);
    }
    return (tol / magnitude) * value;
}

LAPACK_AUX FBR_EXPORT void clagts_(int *job, int *n, float _Complex *a, float _Complex *b, float _Complex *c,
                                   float _Complex *d, int *in, float _Complex *y, float _Complex *tol, int *info) {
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

    if ((*job < 0) && (fbr_clagts_abs(*tol) == 0.0F)) {
        *tol = fbr_clagts_default_tol(a, b, d, nn) + (0.0F * _Complex_I);
    }

    if (abs_job == 1) {
        for (int k = 1; k < nn; ++k) {
            if (in[k - 1] == 0) {
                y[k] -= c[k - 1] * y[k - 1];
            } else {
                float _Complex temp = y[k - 1];
                y[k - 1] = y[k];
                y[k] = temp - (c[k - 1] * y[k]);
            }
        }

        for (int k = nn - 1; k >= 0; --k) {
            float _Complex temp = y[k];
            if (k <= nn - 2) {
                temp -= b[k] * y[k + 1];
            }
            if (k <= nn - 3) {
                temp -= d[k] * y[k + 2];
            }

            float _Complex ak = a[k];
            if (*job > 0) {
                const float abs_ak = fbr_clagts_abs(ak);
                if (abs_ak < 1.0F) {
                    if (abs_ak < sfmin) {
                        if ((abs_ak == 0.0F) || ((fbr_clagts_abs(temp) * sfmin) > abs_ak)) {
                            *info = k + 1;
                            return;
                        }
                        temp *= bignum;
                        ak *= bignum;
                    } else if (fbr_clagts_abs(temp) > (abs_ak * bignum)) {
                        *info = k + 1;
                        return;
                    }
                }
            } else {
                float _Complex pert = fbr_clagts_perturb(fbr_clagts_abs(*tol), ak);
                for (;;) {
                    const float abs_ak = fbr_clagts_abs(ak);
                    if (abs_ak < 1.0F) {
                        if (abs_ak < sfmin) {
                            if ((abs_ak == 0.0F) || ((fbr_clagts_abs(temp) * sfmin) > abs_ak)) {
                                ak += pert;
                                pert += pert;
                                continue;
                            }
                            temp *= bignum;
                            ak *= bignum;
                        } else if (fbr_clagts_abs(temp) > (abs_ak * bignum)) {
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
        float _Complex temp = y[k];
        if (k >= 1) {
            temp -= b[k - 1] * y[k - 1];
        }
        if (k >= 2) {
            temp -= d[k - 2] * y[k - 2];
        }

        float _Complex ak = a[k];
        if (*job > 0) {
            const float abs_ak = fbr_clagts_abs(ak);
            if (abs_ak < 1.0F) {
                if (abs_ak < sfmin) {
                    if ((abs_ak == 0.0F) || ((fbr_clagts_abs(temp) * sfmin) > abs_ak)) {
                        *info = k + 1;
                        return;
                    }
                    temp *= bignum;
                    ak *= bignum;
                } else if (fbr_clagts_abs(temp) > (abs_ak * bignum)) {
                    *info = k + 1;
                    return;
                }
            }
        } else {
            float _Complex pert = fbr_clagts_perturb(fbr_clagts_abs(*tol), ak);
            for (;;) {
                const float abs_ak = fbr_clagts_abs(ak);
                if (abs_ak < 1.0F) {
                    if (abs_ak < sfmin) {
                        if ((abs_ak == 0.0F) || ((fbr_clagts_abs(temp) * sfmin) > abs_ak)) {
                            ak += pert;
                            pert += pert;
                            continue;
                        }
                        temp *= bignum;
                        ak *= bignum;
                    } else if (fbr_clagts_abs(temp) > (abs_ak * bignum)) {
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
            float _Complex temp = y[k - 1];
            y[k - 1] = y[k];
            y[k] = temp - (c[k - 1] * y[k]);
        }
    }
}
