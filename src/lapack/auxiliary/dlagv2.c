#include <blas_reference.h>
#include <math.h>

extern double dlamch_(char *cmach);
extern void dlartg_(const double *f, const double *g, double *cs, double *sn, double *r);
extern void dlasv2_(double *f, double *g, double *h, double *ssmin, double *ssmax, double *snr, double *csr,
                    double *snl, double *csl);
extern void drot_(const int *n, double *x, const int *incx, double *y, const int *incy, const double *c,
                  const double *s);

static double fb_max3d(double first, double second, double third) {
    return fmax(first, fmax(second, third));
}

static double fb_max4d(double first, double second, double third, double fourth) {
    return fmax(fmax(first, second), fmax(third, fourth));
}

static void apply_left_rotation_double(double *matrix, int leading_dim, double cs, double sn) {
    const int count = 2;

    drot_(&count, &matrix[0], &leading_dim, &matrix[1], &leading_dim, &cs, &sn);
}

static void apply_right_rotation_double(double *matrix, int leading_dim, double cs, double sn) {
    const int count = 2;
    const int increment = 1;

    drot_(&count, &matrix[0], &increment, &matrix[leading_dim], &increment, &cs, &sn);
}

static void dlag2_local(double *a, int lda, double *b, int ldb, double safmin, double *scale1, double *scale2,
                        double *wr1, double *wr2, double *wi) {
    const double zero = 0.0;
    const double one = 1.0;
    const double half = 0.5;
    const double fuzzy1 = 1.0 + 1.0e-5;
    const double rtmin = sqrt(safmin);
    const double rtmax = one / rtmin;
    const double safmax = one / safmin;
    const double a11_input = a[0];
    const double a21_input = a[1];
    const double a12_input = a[lda];
    const double a22_input = a[lda + 1];
    double anorm = fb_max3d(fabs(a11_input) + fabs(a21_input), fabs(a12_input) + fabs(a22_input), safmin);
    double ascale = one / anorm;
    double a11 = ascale * a11_input;
    double a21 = ascale * a21_input;
    double a12 = ascale * a12_input;
    double a22 = ascale * a22_input;
    double b11 = b[0];
    double b12 = b[ldb];
    double b22 = b[ldb + 1];
    double bmin = rtmin * fb_max4d(fabs(b11), fabs(b12), fabs(b22), rtmin);
    double bnorm;
    double bsize;
    double bscale;
    double binv11;
    double binv22;
    double s1;
    double s2;
    double as12;
    double as22;
    double as11;
    double ss;
    double abi22;
    double pp;
    double qq;
    double shift;
    double discr;
    double radius;
    double sum;
    double diff;
    double wbig;
    double wsmall;
    double wdet;
    double c1;
    double c2;
    double c3;
    double c4;
    double c5;
    double wabs;
    double wsize;
    double wscale;

    if (fabs(b11) < bmin) {
        b11 = copysign(bmin, b11);
    }
    if (fabs(b22) < bmin) {
        b22 = copysign(bmin, b22);
    }

    bnorm = fb_max3d(fabs(b11), fabs(b12) + fabs(b22), safmin);
    bsize = fmax(fabs(b11), fabs(b22));
    bscale = one / bsize;
    b11 *= bscale;
    b12 *= bscale;
    b22 *= bscale;

    binv11 = one / b11;
    binv22 = one / b22;
    s1 = a11 * binv11;
    s2 = a22 * binv22;

    if (fabs(s1) <= fabs(s2)) {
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
    if (fabs(pp * rtmin) >= one) {
        discr = ((rtmin * pp) * (rtmin * pp)) + (qq * safmin);
        radius = sqrt(fabs(discr)) * rtmax;
    } else if ((pp * pp) + fabs(qq) <= safmin) {
        discr = ((rtmax * pp) * (rtmax * pp)) + (qq * safmax);
        radius = sqrt(fabs(discr)) * rtmin;
    } else {
        discr = (pp * pp) + qq;
        radius = sqrt(fabs(discr));
    }

    if (discr >= zero || radius == zero) {
        sum = pp + copysign(radius, pp);
        diff = pp - copysign(radius, pp);
        wbig = shift + sum;
        wsmall = shift + diff;
        if ((half * fabs(wbig)) > fmax(fabs(wsmall), safmin)) {
            wdet = ((a11 * a22) - (a12 * a21)) * (binv11 * binv22);
            wsmall = wdet / wbig;
        }

        if (pp > abi22) {
            *wr1 = fmin(wbig, wsmall);
            *wr2 = fmax(wbig, wsmall);
        } else {
            *wr1 = fmax(wbig, wsmall);
            *wr2 = fmin(wbig, wsmall);
        }
        *wi = zero;
    } else {
        *wr1 = shift + pp;
        *wr2 = *wr1;
        *wi = radius;
    }

    c1 = bsize * (safmin * fmax(one, ascale));
    c2 = safmin * fmax(one, bnorm);
    c3 = bsize * safmin;
    if (ascale <= one && bsize <= one) {
        c4 = fmin(one, (ascale / safmin) * bsize);
    } else {
        c4 = one;
    }
    if (ascale <= one || bsize <= one) {
        c5 = fmin(one, ascale * bsize);
    } else {
        c5 = one;
    }

    wabs = fabs(*wr1) + fabs(*wi);
    wsize = fb_max4d(safmin, c1, fuzzy1 * ((wabs * c2) + c3), fmin(c4, half * fmax(wabs, c5)));
    if (wsize != one) {
        wscale = one / wsize;
        if (wsize > one) {
            *scale1 = (fmax(ascale, bsize) * wscale) * fmin(ascale, bsize);
        } else {
            *scale1 = (fmin(ascale, bsize) * wscale) * fmax(ascale, bsize);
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
        wsize = fb_max4d(safmin, c1, fuzzy1 * ((fabs(*wr2) * c2) + c3), fmin(c4, half * fmax(fabs(*wr2), c5)));
        if (wsize != one) {
            wscale = one / wsize;
            if (wsize > one) {
                *scale2 = (fmax(ascale, bsize) * wscale) * fmin(ascale, bsize);
            } else {
                *scale2 = (fmin(ascale, bsize) * wscale) * fmax(ascale, bsize);
            }
            *wr2 *= wscale;
        } else {
            *scale2 = ascale * bsize;
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlagv2_(double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai,
                                   double *beta, double *csl, double *snl, double *csr, double *snr) {
    const double zero = 0.0;
    const double one = 1.0;
    char safmin_code = 'S';
    char ulp_code = 'P';
    double safmin = dlamch_(&safmin_code);
    double ulp = dlamch_(&ulp_code);
    double anorm = fb_max3d(fabs(a[0]) + fabs(a[1]), fabs(a[*lda]) + fabs(a[*lda + 1]), safmin);
    double ascale = one / anorm;
    double bnorm = fb_max3d(fabs(b[0]), fabs(b[*ldb]) + fabs(b[*ldb + 1]), safmin);
    double bscale = one / bnorm;
    double scale1 = zero;
    double scale2 = zero;
    double wr1 = zero;
    double wr2 = zero;
    double wi = zero;
    double h1;
    double h2;
    double h3;
    double rr;
    double qq;
    double rotation_value;
    double singular_min;
    double singular_max;

    a[0] *= ascale;
    a[1] *= ascale;
    a[*lda] *= ascale;
    a[*lda + 1] *= ascale;

    b[0] *= bscale;
    b[*ldb] *= bscale;
    b[*ldb + 1] *= bscale;

    if (fabs(a[1]) <= ulp) {
        *csl = one;
        *snl = zero;
        *csr = one;
        *snr = zero;
        a[1] = zero;
        b[1] = zero;
        wi = zero;
    } else if (fabs(b[0]) <= ulp) {
        dlartg_(&a[0], &a[1], csl, snl, &rotation_value);
        *csr = one;
        *snr = zero;
        apply_left_rotation_double(a, *lda, *csl, *snl);
        apply_left_rotation_double(b, *ldb, *csl, *snl);
        a[1] = zero;
        b[0] = zero;
        b[1] = zero;
        wi = zero;
    } else if (fabs(b[*ldb + 1]) <= ulp) {
        dlartg_(&a[*lda + 1], &a[1], csr, snr, &rotation_value);
        *snr = -*snr;
        apply_right_rotation_double(a, *lda, *csr, *snr);
        apply_right_rotation_double(b, *ldb, *csr, *snr);
        *csl = one;
        *snl = zero;
        a[1] = zero;
        b[1] = zero;
        b[*ldb + 1] = zero;
        wi = zero;
    } else {
        dlag2_local(a, *lda, b, *ldb, safmin, &scale1, &scale2, &wr1, &wr2, &wi);
        if (wi == zero) {
            h1 = (scale1 * a[0]) - (wr1 * b[0]);
            h2 = (scale1 * a[*lda]) - (wr1 * b[*ldb]);
            h3 = (scale1 * a[*lda + 1]) - (wr1 * b[*ldb + 1]);

            rr = hypot(h1, h2);
            qq = hypot(scale1 * a[1], h3);

            if (rr > qq) {
                dlartg_(&h2, &h1, csr, snr, &rotation_value);
            } else {
                dlartg_(&h3, &a[1], csr, snr, &rotation_value);
            }

            *snr = -*snr;
            apply_right_rotation_double(a, *lda, *csr, *snr);
            apply_right_rotation_double(b, *ldb, *csr, *snr);

            h1 = fmax(fabs(a[0]) + fabs(a[*lda]), fabs(a[1]) + fabs(a[*lda + 1]));
            h2 = fmax(fabs(b[0]) + fabs(b[*ldb]), fabs(b[1]) + fabs(b[*ldb + 1]));

            if ((scale1 * h1) >= (fabs(wr1) * h2)) {
                dlartg_(&b[0], &b[1], csl, snl, &rotation_value);
            } else {
                dlartg_(&a[0], &a[1], csl, snl, &rotation_value);
            }

            apply_left_rotation_double(a, *lda, *csl, *snl);
            apply_left_rotation_double(b, *ldb, *csl, *snl);
            a[1] = zero;
            b[1] = zero;
        } else {
            dlasv2_(&b[0], &b[*ldb], &b[*ldb + 1], &singular_min, &singular_max, snr, csr, snl, csl);
            apply_left_rotation_double(a, *lda, *csl, *snl);
            apply_left_rotation_double(b, *ldb, *csl, *snl);
            apply_right_rotation_double(a, *lda, *csr, *snr);
            apply_right_rotation_double(b, *ldb, *csr, *snr);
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
