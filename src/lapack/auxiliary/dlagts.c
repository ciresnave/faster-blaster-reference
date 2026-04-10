#include <blas_reference.h>
#include <float.h>
#include <math.h>

static double fbr_dlagts_default_tol(const double *a, const double *b, const double *d, int n) {
    double tol = fabs(a[0]);

    if (n > 1) {
        tol = fmax(tol, fmax(fabs(a[1]), fabs(b[0])));
    }
    for (int k = 2; k < n; ++k) {
        tol = fmax(tol, fmax(fabs(a[k]), fmax(fabs(b[k - 1]), fabs(d[k - 2]))));
    }

    tol *= DBL_EPSILON;
    if (tol == 0.0) {
        tol = DBL_EPSILON;
    }
    return tol;
}

LAPACK_AUX FBR_EXPORT void dlagts_(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y,
                                   double *tol, int *info) {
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

    if ((*job < 0) && (*tol <= 0.0)) {
        *tol = fbr_dlagts_default_tol(a, b, d, nn);
    }

    if (abs_job == 1) {
        for (int k = 1; k < nn; ++k) {
            if (in[k - 1] == 0) {
                y[k] -= c[k - 1] * y[k - 1];
            } else {
                double temp = y[k - 1];
                y[k - 1] = y[k];
                y[k] = temp - (c[k - 1] * y[k]);
            }
        }

        for (int k = nn - 1; k >= 0; --k) {
            double temp = y[k];
            if (k <= nn - 2) {
                temp -= b[k] * y[k + 1];
            }
            if (k <= nn - 3) {
                temp -= d[k] * y[k + 2];
            }

            double ak = a[k];
            if (*job > 0) {
                const double abs_ak = fabs(ak);
                if (abs_ak < 1.0) {
                    if (abs_ak < sfmin) {
                        if ((abs_ak == 0.0) || ((fabs(temp) * sfmin) > abs_ak)) {
                            *info = k + 1;
                            return;
                        }
                        temp *= bignum;
                        ak *= bignum;
                    } else if (fabs(temp) > (abs_ak * bignum)) {
                        *info = k + 1;
                        return;
                    }
                }
            } else {
                double pert = copysign(*tol, ak);
                for (;;) {
                    const double abs_ak = fabs(ak);
                    if (abs_ak < 1.0) {
                        if (abs_ak < sfmin) {
                            if ((abs_ak == 0.0) || ((fabs(temp) * sfmin) > abs_ak)) {
                                ak += pert;
                                pert += pert;
                                continue;
                            }
                            temp *= bignum;
                            ak *= bignum;
                        } else if (fabs(temp) > (abs_ak * bignum)) {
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
        double temp = y[k];
        if (k >= 1) {
            temp -= b[k - 1] * y[k - 1];
        }
        if (k >= 2) {
            temp -= d[k - 2] * y[k - 2];
        }

        double ak = a[k];
        if (*job > 0) {
            const double abs_ak = fabs(ak);
            if (abs_ak < 1.0) {
                if (abs_ak < sfmin) {
                    if ((abs_ak == 0.0) || ((fabs(temp) * sfmin) > abs_ak)) {
                        *info = k + 1;
                        return;
                    }
                    temp *= bignum;
                    ak *= bignum;
                } else if (fabs(temp) > (abs_ak * bignum)) {
                    *info = k + 1;
                    return;
                }
            }
        } else {
            double pert = copysign(*tol, ak);
            for (;;) {
                const double abs_ak = fabs(ak);
                if (abs_ak < 1.0) {
                    if (abs_ak < sfmin) {
                        if ((abs_ak == 0.0) || ((fabs(temp) * sfmin) > abs_ak)) {
                            ak += pert;
                            pert += pert;
                            continue;
                        }
                        temp *= bignum;
                        ak *= bignum;
                    } else if (fabs(temp) > (abs_ak * bignum)) {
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
            double temp = y[k - 1];
            y[k - 1] = y[k];
            y[k] = temp - (c[k - 1] * y[k]);
        }
    }
}
