#include <blas_reference.h>
#include <float.h>
#include <math.h>

static float fb_slaic1_dot(int n, const float *x, const float *w) {
    float sum = 0.0f;

    for (int i = 0; i < n; ++i) {
        sum += x[i] * w[i];
    }

    return sum;
}

FBR_EXPORT void slaic1_(int *job, int *j, float *x, float *sest, float *w, float *gamma,
                        float *sestpr, float *s, float *c__) {
    const float one = 1.0f;
    const float eps = FLT_EPSILON;
    const int length = (*j > 0) ? *j : 0;
    const float alpha = fb_slaic1_dot(length, x, w);
    const float absalp = fabsf(alpha);
    const float absgam = fabsf(*gamma);
    const float absest = fabsf(*sest);
    float b;
    float cosine;
    float norma;
    float s1;
    float s2;
    float sine;
    float t;
    float test;
    float tmp;
    float zeta1;
    float zeta2;

    if (*job == 1) {
        if (*sest == 0.0f) {
            s1 = fmaxf(absgam, absalp);
            if (s1 == 0.0f) {
                *s = 0.0f;
                *c__ = 1.0f;
                *sestpr = 0.0f;
            } else {
                *s = alpha / s1;
                *c__ = *gamma / s1;
                tmp = sqrtf((*s * *s) + (*c__ * *c__));
                *s /= tmp;
                *c__ /= tmp;
                *sestpr = s1 * tmp;
            }
            return;
        }

        if (absgam <= eps * absest) {
            *s = 1.0f;
            *c__ = 0.0f;
            tmp = fmaxf(absest, absalp);
            s1 = absest / tmp;
            s2 = absalp / tmp;
            *sestpr = tmp * sqrtf((s1 * s1) + (s2 * s2));
            return;
        }

        if (absalp <= eps * absest) {
            s1 = absgam;
            s2 = absest;
            if (s1 <= s2) {
                *s = 1.0f;
                *c__ = 0.0f;
                *sestpr = s2;
            } else {
                *s = 0.0f;
                *c__ = 1.0f;
                *sestpr = s1;
            }
            return;
        }

        if (absest <= eps * absalp || absest <= eps * absgam) {
            s1 = absgam;
            s2 = absalp;
            if (s1 <= s2) {
                tmp = s1 / s2;
                *s = sqrtf((tmp * tmp) + 1.0f);
                *sestpr = s2 * *s;
                *c__ = *gamma / (s2 * *s);
                *s = copysignf(one, alpha) / *s;
            } else {
                tmp = s2 / s1;
                *c__ = sqrtf((tmp * tmp) + 1.0f);
                *sestpr = s1 * *c__;
                *s = alpha / (s1 * *c__);
                *c__ = copysignf(one, *gamma) / *c__;
            }
            return;
        }

        zeta1 = alpha / absest;
        zeta2 = *gamma / absest;
        b = (1.0f - (zeta1 * zeta1) - (zeta2 * zeta2)) * 0.5f;
        *c__ = zeta1 * zeta1;
        if (b > 0.0f) {
            t = *c__ / (b + sqrtf((b * b) + *c__));
        } else {
            t = sqrtf((b * b) + *c__) - b;
        }

        sine = -zeta1 / t;
        cosine = -zeta2 / (t + 1.0f);
        tmp = sqrtf((sine * sine) + (cosine * cosine));
        *s = sine / tmp;
        *c__ = cosine / tmp;
        *sestpr = sqrtf(t + 1.0f) * absest;
        return;
    }

    if (*job == 2) {
        if (*sest == 0.0f) {
            *sestpr = 0.0f;
            if (fmaxf(absgam, absalp) == 0.0f) {
                sine = 1.0f;
                cosine = 0.0f;
            } else {
                sine = -(*gamma);
                cosine = alpha;
            }
            s1 = fmaxf(fabsf(sine), fabsf(cosine));
            *s = sine / s1;
            *c__ = cosine / s1;
            tmp = sqrtf((*s * *s) + (*c__ * *c__));
            *s /= tmp;
            *c__ /= tmp;
            return;
        }

        if (absgam <= eps * absest) {
            *s = 0.0f;
            *c__ = 1.0f;
            *sestpr = absgam;
            return;
        }

        if (absalp <= eps * absest) {
            s1 = absgam;
            s2 = absest;
            if (s1 <= s2) {
                *s = 0.0f;
                *c__ = 1.0f;
                *sestpr = s1;
            } else {
                *s = 1.0f;
                *c__ = 0.0f;
                *sestpr = s2;
            }
            return;
        }

        if (absest <= eps * absalp || absest <= eps * absgam) {
            s1 = absgam;
            s2 = absalp;
            if (s1 <= s2) {
                tmp = s1 / s2;
                *c__ = sqrtf((tmp * tmp) + 1.0f);
                *sestpr = absest * (tmp / *c__);
                *s = -(*gamma / s2) / *c__;
                *c__ = copysignf(one, alpha) / *c__;
            } else {
                tmp = s2 / s1;
                *s = sqrtf((tmp * tmp) + 1.0f);
                *sestpr = absest / *s;
                *c__ = alpha / (s1 * *s);
                *s = -copysignf(one, *gamma) / *s;
            }
            return;
        }

        zeta1 = alpha / absest;
        zeta2 = *gamma / absest;
        norma = fmaxf((zeta1 * zeta1) + 1.0f + fabsf(zeta1 * zeta2), fabsf(zeta1 * zeta2) + (zeta2 * zeta2));
        test = ((zeta1 - zeta2) * 2.0f * (zeta1 + zeta2)) + 1.0f;
        if (test >= 0.0f) {
            b = ((zeta1 * zeta1) + (zeta2 * zeta2) + 1.0f) * 0.5f;
            *c__ = zeta2 * zeta2;
            t = *c__ / (b + sqrtf(fabsf((b * b) - *c__)));
            sine = zeta1 / (1.0f - t);
            cosine = -zeta2 / t;
            *sestpr = sqrtf(t + (eps * 4.0f * eps * norma)) * absest;
        } else {
            b = ((zeta2 * zeta2) + (zeta1 * zeta1) - 1.0f) * 0.5f;
            *c__ = zeta1 * zeta1;
            if (b >= 0.0f) {
                t = -(*c__) / (b + sqrtf((b * b) + *c__));
            } else {
                t = b - sqrtf((b * b) + *c__);
            }
            sine = -zeta1 / t;
            cosine = -zeta2 / (t + 1.0f);
            *sestpr = sqrtf(t + 1.0f + (eps * 4.0f * eps * norma)) * absest;
        }

        tmp = sqrtf((sine * sine) + (cosine * cosine));
        *s = sine / tmp;
        *c__ = cosine / tmp;
        return;
    }

    *sestpr = *sest;
    *s = 1.0f;
    *c__ = 0.0f;
}

