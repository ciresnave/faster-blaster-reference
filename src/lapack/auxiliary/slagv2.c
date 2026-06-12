#include <blas_reference.h>
#include <math.h>

extern float slamch_(char *cmach);
extern void slartg_(const float *f, const float *g, float *cs, float *sn, float *r);
extern void slasv2_(float *f, float *g, float *h, float *ssmin, float *ssmax, float *snr, float *csr, float *snl,
                    float *csl);
extern void srot_(const int *n, float *x, const int *incx, float *y, const int *incy, const float *c, const float *s);

static float fb_max3f(float first, float second, float third) {
    return fmaxf(first, fmaxf(second, third));
}

static float fb_max4f(float first, float second, float third, float fourth) {
    return fmaxf(fmaxf(first, second), fmaxf(third, fourth));
}

static void apply_left_rotation_float(float *matrix, int leading_dim, float cs, float sn) {
    const int count = 2;

    srot_(&count, &matrix[0], &leading_dim, &matrix[1], &leading_dim, &cs, &sn);
}

static void apply_right_rotation_float(float *matrix, int leading_dim, float cs, float sn) {
    const int count = 2;
    const int increment = 1;

    srot_(&count, &matrix[0], &increment, &matrix[leading_dim], &increment, &cs, &sn);
}

static void slag2_local(float *a, int lda, float *b, int ldb, float safmin, float *scale1, float *scale2, float *wr1,
                        float *wr2, float *wi) {
    const float zero = 0.0F;
    const float one = 1.0F;
    const float half = 0.5F;
    const float fuzzy1 = 1.0F + 1.0e-5F;
    const float rtmin = sqrtf(safmin);
    const float rtmax = one / rtmin;
    const float safmax = one / safmin;
    const float a11_input = a[0];
    const float a21_input = a[1];
    const float a12_input = a[lda];
    const float a22_input = a[lda + 1];
    float anorm = fb_max3f(fabsf(a11_input) + fabsf(a21_input), fabsf(a12_input) + fabsf(a22_input), safmin);
    float ascale = one / anorm;
    float a11 = ascale * a11_input;
    float a21 = ascale * a21_input;
    float a12 = ascale * a12_input;
    float a22 = ascale * a22_input;
    float b11 = b[0];
    float b12 = b[ldb];
    float b22 = b[ldb + 1];
    float bmin = rtmin * fb_max4f(fabsf(b11), fabsf(b12), fabsf(b22), rtmin);
    float bnorm;
    float bsize;
    float bscale;
    float binv11;
    float binv22;
    float s1;
    float s2;
    float as12;
    float as22;
    float as11;
    float ss;
    float abi22;
    float pp;
    float qq;
    float shift;
    float discr;
    float radius;
    float sum;
    float diff;
    float wbig;
    float wsmall;
    float wdet;
    float c1;
    float c2;
    float c3;
    float c4;
    float c5;
    float wabs;
    float wsize;
    float wscale;

    if (fabsf(b11) < bmin) {
        b11 = copysignf(bmin, b11);
    }
    if (fabsf(b22) < bmin) {
        b22 = copysignf(bmin, b22);
    }

    bnorm = fb_max3f(fabsf(b11), fabsf(b12) + fabsf(b22), safmin);
    bsize = fmaxf(fabsf(b11), fabsf(b22));
    bscale = one / bsize;
    b11 *= bscale;
    b12 *= bscale;
    b22 *= bscale;

    binv11 = one / b11;
    binv22 = one / b22;
    s1 = a11 * binv11;
    s2 = a22 * binv22;

    if (fabsf(s1) <= fabsf(s2)) {
        as12 = a12 - (s1 * b12);
        as22 = a22 - (s1 * b22);
        ss = a21 * (binv11 * binv22);
        abi22 = (as22 * binv22) - (ss * b12);
        pp = half * abi22;
        shift = s1;
    } else {
        as12 = a12 - (s2 * b12);
        as11 = a11 - (s2 * b11);
        ss = a21 * (binv11 * binv22);
        abi22 = -(ss * b12);
        pp = half * ((as11 * binv11) + abi22);
        shift = s2;
    }

    qq = ss * as12;
    if (fabsf(pp * rtmin) >= one) {
        discr = ((rtmin * pp) * (rtmin * pp)) + (qq * safmin);
        radius = sqrtf(fabsf(discr)) * rtmax;
    } else if ((pp * pp) + fabsf(qq) <= safmin) {
        discr = ((rtmax * pp) * (rtmax * pp)) + (qq * safmax);
        radius = sqrtf(fabsf(discr)) * rtmin;
    } else {
        discr = (pp * pp) + qq;
        radius = sqrtf(fabsf(discr));
    }

    if (discr >= zero || radius == zero) {
        sum = pp + copysignf(radius, pp);
        diff = pp - copysignf(radius, pp);
        wbig = shift + sum;
        wsmall = shift + diff;
        if ((half * fabsf(wbig)) > fmaxf(fabsf(wsmall), safmin)) {
            wdet = ((a11 * a22) - (a12 * a21)) * (binv11 * binv22);
            wsmall = wdet / wbig;
        }

        if (pp > abi22) {
            *wr1 = fminf(wbig, wsmall);
            *wr2 = fmaxf(wbig, wsmall);
        } else {
            *wr1 = fmaxf(wbig, wsmall);
            *wr2 = fminf(wbig, wsmall);
        }
        *wi = zero;
    } else {
        *wr1 = shift + pp;
        *wr2 = *wr1;
        *wi = radius;
    }

    c1 = bsize * (safmin * fmaxf(one, ascale));
    c2 = safmin * fmaxf(one, bnorm);
    c3 = bsize * safmin;
    if (ascale <= one && bsize <= one) {
        c4 = fminf(one, (ascale / safmin) * bsize);
    } else {
        c4 = one;
    }
    if (ascale <= one || bsize <= one) {
        c5 = fminf(one, ascale * bsize);
    } else {
        c5 = one;
    }

    wabs = fabsf(*wr1) + fabsf(*wi);
    wsize = fb_max4f(safmin, c1, fuzzy1 * ((wabs * c2) + c3), fminf(c4, half * fmaxf(wabs, c5)));
    if (wsize != one) {
        wscale = one / wsize;
        if (wsize > one) {
            *scale1 = (fmaxf(ascale, bsize) * wscale) * fminf(ascale, bsize);
        } else {
            *scale1 = (fminf(ascale, bsize) * wscale) * fmaxf(ascale, bsize);
        }
        *wr1 *= wscale;
        if (*wi != zero) {
            *wi *= wscale;
            *wr2 = *wr1;
            *scale2 = *scale1;
        }
    } else {
        *scale1 = ascale * bsize;
        *scale2 = *scale1;
    }

    if (*wi == zero) {
        wsize = fb_max4f(safmin, c1, fuzzy1 * ((fabsf(*wr2) * c2) + c3), fminf(c4, half * fmaxf(fabsf(*wr2), c5)));
        if (wsize != one) {
            wscale = one / wsize;
            if (wsize > one) {
                *scale2 = (fmaxf(ascale, bsize) * wscale) * fminf(ascale, bsize);
            } else {
                *scale2 = (fminf(ascale, bsize) * wscale) * fmaxf(ascale, bsize);
            }
            *wr2 *= wscale;
        } else {
            *scale2 = ascale * bsize;
        }
    }
}

LAPACK_AUX FBR_EXPORT void slagv2_(float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta,
                                   float *csl, float *snl, float *csr, float *snr) {
    const float zero = 0.0F;
    const float one = 1.0F;
    char safmin_code = 'S';
    char ulp_code = 'P';
    float safmin = slamch_(&safmin_code);
    float ulp = slamch_(&ulp_code);
    float anorm = fb_max3f(fabsf(a[0]) + fabsf(a[1]), fabsf(a[*lda]) + fabsf(a[*lda + 1]), safmin);
    float ascale = one / anorm;
    float bnorm = fb_max3f(fabsf(b[0]), fabsf(b[*ldb]) + fabsf(b[*ldb + 1]), safmin);
    float bscale = one / bnorm;
    float scale1 = zero;
    float scale2 = zero;
    float wr1 = zero;
    float wr2 = zero;
    float wi = zero;
    float h1;
    float h2;
    float h3;
    float rr;
    float qq;
    float rotation_value;
    float singular_min;
    float singular_max;

    a[0] *= ascale;
    a[1] *= ascale;
    a[*lda] *= ascale;
    a[*lda + 1] *= ascale;

    b[0] *= bscale;
    b[*ldb] *= bscale;
    b[*ldb + 1] *= bscale;

    if (fabsf(a[1]) <= ulp) {
        *csl = one;
        *snl = zero;
        *csr = one;
        *snr = zero;
        a[1] = zero;
        b[1] = zero;
        wi = zero;
    } else if (fabsf(b[0]) <= ulp) {
        slartg_(&a[0], &a[1], csl, snl, &rotation_value);
        *csr = one;
        *snr = zero;
        apply_left_rotation_float(a, *lda, *csl, *snl);
        apply_left_rotation_float(b, *ldb, *csl, *snl);
        a[1] = zero;
        b[0] = zero;
        b[1] = zero;
        wi = zero;
    } else if (fabsf(b[*ldb + 1]) <= ulp) {
        slartg_(&a[*lda + 1], &a[1], csr, snr, &rotation_value);
        *snr = -*snr;
        apply_right_rotation_float(a, *lda, *csr, *snr);
        apply_right_rotation_float(b, *ldb, *csr, *snr);
        *csl = one;
        *snl = zero;
        a[1] = zero;
        b[1] = zero;
        b[*ldb + 1] = zero;
        wi = zero;
    } else {
        slag2_local(a, *lda, b, *ldb, safmin, &scale1, &scale2, &wr1, &wr2, &wi);
        if (wi == zero) {
            h1 = (scale1 * a[0]) - (wr1 * b[0]);
            h2 = (scale1 * a[*lda]) - (wr1 * b[*ldb]);
            h3 = (scale1 * a[*lda + 1]) - (wr1 * b[*ldb + 1]);

            rr = hypotf(h1, h2);
            qq = hypotf(scale1 * a[1], h3);

            if (rr > qq) {
                slartg_(&h2, &h1, csr, snr, &rotation_value);
            } else {
                slartg_(&h3, &a[1], csr, snr, &rotation_value);
            }

            *snr = -*snr;
            apply_right_rotation_float(a, *lda, *csr, *snr);
            apply_right_rotation_float(b, *ldb, *csr, *snr);

            h1 = fmaxf(fabsf(a[0]) + fabsf(a[*lda]), fabsf(a[1]) + fabsf(a[*lda + 1]));
            h2 = fmaxf(fabsf(b[0]) + fabsf(b[*ldb]), fabsf(b[1]) + fabsf(b[*ldb + 1]));

            if ((scale1 * h1) >= (fabsf(wr1) * h2)) {
                slartg_(&b[0], &b[1], csl, snl, &rotation_value);
            } else {
                slartg_(&a[0], &a[1], csl, snl, &rotation_value);
            }

            apply_left_rotation_float(a, *lda, *csl, *snl);
            apply_left_rotation_float(b, *ldb, *csl, *snl);
            a[1] = zero;
            b[1] = zero;
        } else {
            slasv2_(&b[0], &b[*ldb], &b[*ldb + 1], &singular_min, &singular_max, snr, csr, snl, csl);
            apply_left_rotation_float(a, *lda, *csl, *snl);
            apply_left_rotation_float(b, *ldb, *csl, *snl);
            apply_right_rotation_float(a, *lda, *csr, *snr);
            apply_right_rotation_float(b, *ldb, *csr, *snr);
            b[1] = zero;
            b[*ldb] = zero;
        }
    }

    a[0] *= anorm;
    a[1] *= anorm;
    a[*lda] *= anorm;
    a[*lda + 1] *= anorm;

    b[0] *= bnorm;
    b[1] *= bnorm;
    b[*ldb] *= bnorm;
    b[*ldb + 1] *= bnorm;

    if (wi == zero) {
        alphar[0] = a[0];
        alphar[1] = a[*lda + 1];
        alphai[0] = zero;
        alphai[1] = zero;
        beta[0] = b[0];
        beta[1] = b[*ldb + 1];
    } else {
        alphar[0] = (anorm * wr1) / (scale1 * bnorm);
        alphai[0] = (anorm * wi) / (scale1 * bnorm);
        alphar[1] = alphar[0];
        alphai[1] = -alphai[0];
        beta[0] = one;
        beta[1] = one;
    }
}
