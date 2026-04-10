#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <float.h>
#include <math.h>

static double fbr_zlagts_abs(double _Complex value) {
    return hypot(creal(value), cimag(value));
}

static double fbr_zlagts_default_tol(const double _Complex *a, const double _Complex *b, const double _Complex *d,
                                     int n) {
    double tol = fbr_zlagts_abs(a[0]);

    if (n > 1) {
        tol = fmax(tol, fmax(fbr_zlagts_abs(a[1]), fbr_zlagts_abs(b[0])));
    }
    for (int k = 2; k < n; ++k) {
        tol = fmax(tol, fmax(fbr_zlagts_abs(a[k]), fmax(fbr_zlagts_abs(b[k - 1]), fbr_zlagts_abs(d[k - 2]))));
    }

    tol *= DBL_EPSILON;
    if (tol == 0.0) {
        tol = DBL_EPSILON;
    }
    return tol;
}

static double _Complex fbr_zlagts_perturb(double tol, double _Complex value) {
    const double magnitude = fbr_zlagts_abs(value);
    if (magnitude == 0.0) {
        return tol + (0.0 * _Complex_I);
    }
    return (tol / magnitude) * value;
}

LAPACK_AUX FBR_EXPORT void zlagts_(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c,
                                   double _Complex *d, int *in, double _Complex *y, double _Complex *tol, int *info) {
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
    const double sfmin = DBL_MIN;
    const double bignum = 1.0 / sfmin;
    const int abs_job = (*job < 0) ? -(*job) : *job;

    if ((*job < 0) && (fbr_zlagts_abs(*tol) == 0.0)) {
        *tol = fbr_zlagts_default_tol(a, b, d, nn) + (0.0 * _Complex_I);
    }

    if (abs_job == 1) {
        for (int k = 1; k < nn; ++k) {
            if (in[k - 1] == 0) {
                y[k] -= c[k - 1] * y[k - 1];
            } else {
                double _Complex temp = y[k - 1];
                y[k - 1] = y[k];
                y[k] = temp - (c[k - 1] * y[k]);
            }
        }

        for (int k = nn - 1; k >= 0; --k) {
            double _Complex temp = y[k];
            if (k <= nn - 2) {
                temp -= b[k] * y[k + 1];
            }
            if (k <= nn - 3) {
                temp -= d[k] * y[k + 2];
            }

            double _Complex ak = a[k];
            if (*job > 0) {
                const double abs_ak = fbr_zlagts_abs(ak);
                if (abs_ak < 1.0) {
                    if (abs_ak < sfmin) {
                        if ((abs_ak == 0.0) || ((fbr_zlagts_abs(temp) * sfmin) > abs_ak)) {
                            *info = k + 1;
                            return;
                        }
                        temp *= bignum;
                        ak *= bignum;
                    } else if (fbr_zlagts_abs(temp) > (abs_ak * bignum)) {
                        *info = k + 1;
                        return;
                    }
                }
            } else {
                double _Complex pert = fbr_zlagts_perturb(fbr_zlagts_abs(*tol), ak);
                for (;;) {
                    const double abs_ak = fbr_zlagts_abs(ak);
                    if (abs_ak < 1.0) {
                        if (abs_ak < sfmin) {
                            if ((abs_ak == 0.0) || ((fbr_zlagts_abs(temp) * sfmin) > abs_ak)) {
                                ak += pert;
                                pert += pert;
                                continue;
                            }
                            temp *= bignum;
                            ak *= bignum;
                        } else if (fbr_zlagts_abs(temp) > (abs_ak * bignum)) {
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
        double _Complex temp = y[k];
        if (k >= 1) {
            temp -= b[k - 1] * y[k - 1];
        }
        if (k >= 2) {
            temp -= d[k - 2] * y[k - 2];
        }

        double _Complex ak = a[k];
        if (*job > 0) {
            const double abs_ak = fbr_zlagts_abs(ak);
            if (abs_ak < 1.0) {
                if (abs_ak < sfmin) {
                    if ((abs_ak == 0.0) || ((fbr_zlagts_abs(temp) * sfmin) > abs_ak)) {
                        *info = k + 1;
                        return;
                    }
                    temp *= bignum;
                    ak *= bignum;
                } else if (fbr_zlagts_abs(temp) > (abs_ak * bignum)) {
                    *info = k + 1;
                    return;
                }
            }
        } else {
            double _Complex pert = fbr_zlagts_perturb(fbr_zlagts_abs(*tol), ak);
            for (;;) {
                const double abs_ak = fbr_zlagts_abs(ak);
                if (abs_ak < 1.0) {
                    if (abs_ak < sfmin) {
                        if ((abs_ak == 0.0) || ((fbr_zlagts_abs(temp) * sfmin) > abs_ak)) {
                            ak += pert;
                            pert += pert;
                            continue;
                        }
                        temp *= bignum;
                        ak *= bignum;
                    } else if (fbr_zlagts_abs(temp) > (abs_ak * bignum)) {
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
            double _Complex temp = y[k - 1];
            y[k - 1] = y[k];
            y[k] = temp - (c[k - 1] * y[k]);
        }
    }
}
