#include <blas_reference.h>
#include <float.h>
#include <math.h>

static double fb_dlaic1_dot(int n, const double *x, const double *w) {
    double sum = 0.0;

    for (int i = 0; i < n; ++i) {
        sum += x[i] * w[i];
    }

    return sum;
}

FBR_EXPORT void dlaic1_(int *job, int *j, double *x, double *sest, double *w, double *gamma, double *sestpr, double *s,
                        double *c__) {
    const double one = 1.0;
    const double eps = DBL_EPSILON;
    const int length = (*j > 0) ? *j : 0;
    const double alpha = fb_dlaic1_dot(length, x, w);
    const double absalp = fabs(alpha);
    const double absgam = fabs(*gamma);
    const double absest = fabs(*sest);
    double b;
    double cosine;
    double norma;
    double s1;
    double s2;
    double sine;
    double t;
    double test;
    double tmp;
    double zeta1;
    double zeta2;

    if (*job == 1) {
        if (*sest == 0.0) {
            s1 = fmax(absgam, absalp);
            if (s1 == 0.0) {
                *s = 0.0;
                *c__ = 1.0;
                *sestpr = 0.0;
            } else {
                *s = alpha / s1;
                *c__ = *gamma / s1;
                tmp = sqrt((*s * *s) + (*c__ * *c__));
                *s /= tmp;
                *c__ /= tmp;
                *sestpr = s1 * tmp;
            }
            return;
        }

        if (absgam <= eps * absest) {
            *s = 1.0;
            *c__ = 0.0;
            tmp = fmax(absest, absalp);
            s1 = absest / tmp;
            s2 = absalp / tmp;
            *sestpr = tmp * sqrt((s1 * s1) + (s2 * s2));
            return;
        }

        if (absalp <= eps * absest) {
            s1 = absgam;
            s2 = absest;
            if (s1 <= s2) {
                *s = 1.0;
                *c__ = 0.0;
                *sestpr = s2;
            } else {
                *s = 0.0;
                *c__ = 1.0;
                *sestpr = s1;
            }
            return;
        }

        if (absest <= eps * absalp || absest <= eps * absgam) {
            s1 = absgam;
            s2 = absalp;
            if (s1 <= s2) {
                tmp = s1 / s2;
                *s = sqrt((tmp * tmp) + 1.0);
                *sestpr = s2 * *s;
                *c__ = *gamma / (s2 * *s);
                *s = copysign(one, alpha) / *s;
            } else {
                tmp = s2 / s1;
                *c__ = sqrt((tmp * tmp) + 1.0);
                *sestpr = s1 * *c__;
                *s = alpha / (s1 * *c__);
                *c__ = copysign(one, *gamma) / *c__;
            }
            return;
        }

        zeta1 = alpha / absest;
        zeta2 = *gamma / absest;
        b = (1.0 - (zeta1 * zeta1) - (zeta2 * zeta2)) * 0.5;
        *c__ = zeta1 * zeta1;
        if (b > 0.0) {
            t = *c__ / (b + sqrt((b * b) + *c__));
        } else {
            t = sqrt((b * b) + *c__) - b;
        }

        sine = -zeta1 / t;
        cosine = -zeta2 / (t + 1.0);
        tmp = sqrt((sine * sine) + (cosine * cosine));
        *s = sine / tmp;
        *c__ = cosine / tmp;
        *sestpr = sqrt(t + 1.0) * absest;
        return;
    }

    if (*job == 2) {
        if (*sest == 0.0) {
            *sestpr = 0.0;
            if (fmax(absgam, absalp) == 0.0) {
                sine = 1.0;
                cosine = 0.0;
            } else {
                sine = -(*gamma);
                cosine = alpha;
            }
            s1 = fmax(fabs(sine), fabs(cosine));
            *s = sine / s1;
            *c__ = cosine / s1;
            tmp = sqrt((*s * *s) + (*c__ * *c__));
            *s /= tmp;
            *c__ /= tmp;
            return;
        }

        if (absgam <= eps * absest) {
            *s = 0.0;
            *c__ = 1.0;
            *sestpr = absgam;
            return;
        }

        if (absalp <= eps * absest) {
            s1 = absgam;
            s2 = absest;
            if (s1 <= s2) {
                *s = 0.0;
                *c__ = 1.0;
                *sestpr = s1;
            } else {
                *s = 1.0;
                *c__ = 0.0;
                *sestpr = s2;
            }
            return;
        }

        if (absest <= eps * absalp || absest <= eps * absgam) {
            s1 = absgam;
            s2 = absalp;
            if (s1 <= s2) {
                tmp = s1 / s2;
                *c__ = sqrt((tmp * tmp) + 1.0);
                *sestpr = absest * (tmp / *c__);
                *s = -(*gamma / s2) / *c__;
                *c__ = copysign(one, alpha) / *c__;
            } else {
                tmp = s2 / s1;
                *s = sqrt((tmp * tmp) + 1.0);
                *sestpr = absest / *s;
                *c__ = alpha / (s1 * *s);
                *s = -copysign(one, *gamma) / *s;
            }
            return;
        }

        zeta1 = alpha / absest;
        zeta2 = *gamma / absest;
        norma = fmax((zeta1 * zeta1) + 1.0 + fabs(zeta1 * zeta2), fabs(zeta1 * zeta2) + (zeta2 * zeta2));
        test = ((zeta1 - zeta2) * 2.0 * (zeta1 + zeta2)) + 1.0;
        if (test >= 0.0) {
            b = ((zeta1 * zeta1) + (zeta2 * zeta2) + 1.0) * 0.5;
            *c__ = zeta2 * zeta2;
            t = *c__ / (b + sqrt(fabs((b * b) - *c__)));
            sine = zeta1 / (1.0 - t);
            cosine = -zeta2 / t;
            *sestpr = sqrt(t + (eps * 4.0 * eps * norma)) * absest;
        } else {
            b = ((zeta2 * zeta2) + (zeta1 * zeta1) - 1.0) * 0.5;
            *c__ = zeta1 * zeta1;
            if (b >= 0.0) {
                t = -(*c__) / (b + sqrt((b * b) + *c__));
            } else {
                t = b - sqrt((b * b) + *c__);
            }
            sine = -zeta1 / t;
            cosine = -zeta2 / (t + 1.0);
            *sestpr = sqrt(t + 1.0 + (eps * 4.0 * eps * norma)) * absest;
        }

        tmp = sqrt((sine * sine) + (cosine * cosine));
        *s = sine / tmp;
        *c__ = cosine / tmp;
        return;
    }

    *sestpr = *sest;
    *s = 1.0;
    *c__ = 0.0;
}
