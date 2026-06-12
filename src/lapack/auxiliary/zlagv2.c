#include <blas_reference.h>
#include <float.h>
#include <math.h>

extern void zlartg_(const double _Complex *f, const double _Complex *g, double *cs, double _Complex *sn,
                    double _Complex *r);
extern void zrot_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy, const double *c,
                  const double _Complex *s);

static double _Complex zlagv2_make(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double zlagv2_abs(double _Complex value) {
    return hypot(__real__ value, __imag__ value);
}

static double _Complex zlagv2_conj(double _Complex value) {
    return zlagv2_make(__real__ value, -__imag__ value);
}

static double _Complex zlagv2_sqrt(double _Complex value) {
    const double magnitude = zlagv2_abs(value);
    const double real_part = sqrt(fmax((magnitude + __real__ value) * 0.5, 0.0));
    double imag_part = sqrt(fmax((magnitude - __real__ value) * 0.5, 0.0));

    if (__imag__ value < 0.0) {
        imag_part = -imag_part;
    }

    return zlagv2_make(real_part, imag_part);
}

static double zlagv2_matrix_norm(double _Complex *matrix, int leading_dim) {
    const double column0 = zlagv2_abs(matrix[0]) + zlagv2_abs(matrix[1]);
    const double column1 = zlagv2_abs(matrix[leading_dim]) + zlagv2_abs(matrix[leading_dim + 1]);

    return fmax(column0, column1);
}

static void zlagv2_apply_right(double _Complex *matrix, int leading_dim, double cs, double _Complex sn) {
    int count = 2;
    int increment = 1;

    zrot_(&count, &matrix[0], &increment, &matrix[leading_dim], &increment, &cs, &sn);
}

static void zlagv2_apply_left(double _Complex *matrix, int leading_dim, double cs, double _Complex sn) {
    int count = 2;

    zrot_(&count, &matrix[0], &leading_dim, &matrix[1], &leading_dim, &cs, &sn);
}

static double _Complex zlagv2_select_lambda(double _Complex *a, int lda, double _Complex *b, int ldb) {
    const double _Complex a11 = a[0];
    const double _Complex a21 = a[1];
    const double _Complex a12 = a[lda];
    const double _Complex a22 = a[lda + 1];
    const double _Complex b11 = b[0];
    const double _Complex b12 = b[ldb];
    const double _Complex b22 = b[ldb + 1];
    const double _Complex quadratic = b11 * b22;
    const double _Complex linear = (a21 * b12) - (a11 * b22) - (a22 * b11);
    const double _Complex constant = (a11 * a22) - (a21 * a12);

    if (zlagv2_abs(quadratic) == 0.0) {
        if (zlagv2_abs(linear) == 0.0) {
            return zlagv2_make(0.0, 0.0);
        }
        return -constant / linear;
    }

    {
        const double _Complex discriminant = (linear * linear) - (4.0 * quadratic * constant);
        const double _Complex root = zlagv2_sqrt(discriminant);
        const double _Complex numerator =
            (zlagv2_abs(linear + root) >= zlagv2_abs(linear - root)) ? (-linear - root) : (-linear + root);

        if (zlagv2_abs(numerator) == 0.0) {
            return (-linear) / (2.0 * quadratic);
        }

        return numerator / (2.0 * quadratic);
    }
}

static void zlagv2_build_rotation(double _Complex *a, int lda, double _Complex *b, int ldb, double _Complex lambda,
                                  double *csr, double _Complex *snr) {
    const double _Complex m11 = a[0] - (lambda * b[0]);
    const double _Complex m21 = a[1] - (lambda * b[1]);
    const double _Complex m12 = a[lda] - (lambda * b[ldb]);
    const double _Complex m22 = a[lda + 1] - (lambda * b[ldb + 1]);
    double _Complex v1;
    double _Complex v2;
    double norm;

    if ((zlagv2_abs(m11) + zlagv2_abs(m12)) >= (zlagv2_abs(m21) + zlagv2_abs(m22))) {
        v1 = -m12;
        v2 = m11;
    } else {
        v1 = -m22;
        v2 = m21;
    }

    norm = hypot(zlagv2_abs(v1), zlagv2_abs(v2));
    if (norm == 0.0) {
        *csr = 1.0;
        *snr = zlagv2_make(0.0, 0.0);
        return;
    }

    v1 /= norm;
    v2 /= norm;

    if (zlagv2_abs(v1) > 0.0) {
        const double _Complex phase = zlagv2_conj(v1) / zlagv2_abs(v1);

        v1 *= phase;
        v2 *= phase;
    }

    *csr = zlagv2_abs(v1);
    *snr = v2;
}

LAPACK_AUX FBR_EXPORT void zlagv2_(double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *alpha,
                                   double _Complex *beta, double *csl, double _Complex *snl, double *csr,
                                   double _Complex *snr) {
    const double zero_tolerance = 64.0 * DBL_EPSILON;
    double _Complex lambda;
    double _Complex rotation_value;

    if (zlagv2_abs(a[1]) <= zero_tolerance * fmax(zlagv2_matrix_norm(a, *lda), 1.0)) {
        *csl = 1.0;
        *snl = zlagv2_make(0.0, 0.0);
        *csr = 1.0;
        *snr = zlagv2_make(0.0, 0.0);
        a[1] = zlagv2_make(0.0, 0.0);
        b[1] = zlagv2_make(0.0, 0.0);
        alpha[0] = a[0];
        alpha[1] = a[*lda + 1];
        beta[0] = b[0];
        beta[1] = b[*ldb + 1];
        return;
    }

    lambda = zlagv2_select_lambda(a, *lda, b, *ldb);
    zlagv2_build_rotation(a, *lda, b, *ldb, lambda, csr, snr);
    zlagv2_apply_right(a, *lda, *csr, *snr);
    zlagv2_apply_right(b, *ldb, *csr, *snr);

    zlartg_(&b[0], &b[1], csl, snl, &rotation_value);
    zlagv2_apply_left(a, *lda, *csl, *snl);
    zlagv2_apply_left(b, *ldb, *csl, *snl);

    a[1] = zlagv2_make(0.0, 0.0);
    b[1] = zlagv2_make(0.0, 0.0);

    alpha[0] = a[0];
    alpha[1] = a[*lda + 1];
    beta[0] = b[0];
    beta[1] = b[*ldb + 1];
}
