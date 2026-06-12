#include <blas_reference.h>
#include <float.h>
#include <math.h>

extern void clartg_(const float _Complex *f, const float _Complex *g, float *cs, float _Complex *sn, float _Complex *r);
extern void crot_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, const float *c,
                  const float _Complex *s);

static float _Complex clagv2_make(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static float clagv2_abs(float _Complex value) {
    return hypotf(__real__ value, __imag__ value);
}

static float _Complex clagv2_conj(float _Complex value) {
    return clagv2_make(__real__ value, -__imag__ value);
}

static float _Complex clagv2_sqrt(float _Complex value) {
    const float magnitude = clagv2_abs(value);
    const float real_part = sqrtf(fmaxf((magnitude + __real__ value) * 0.5F, 0.0F));
    float imag_part = sqrtf(fmaxf((magnitude - __real__ value) * 0.5F, 0.0F));

    if (__imag__ value < 0.0F) {
        imag_part = -imag_part;
    }

    return clagv2_make(real_part, imag_part);
}

static float clagv2_matrix_norm(float _Complex *matrix, int leading_dim) {
    const float column0 = clagv2_abs(matrix[0]) + clagv2_abs(matrix[1]);
    const float column1 = clagv2_abs(matrix[leading_dim]) + clagv2_abs(matrix[leading_dim + 1]);

    return fmaxf(column0, column1);
}

static void clagv2_apply_right(float _Complex *matrix, int leading_dim, float cs, float _Complex sn) {
    int count = 2;
    int increment = 1;

    crot_(&count, &matrix[0], &increment, &matrix[leading_dim], &increment, &cs, &sn);
}

static void clagv2_apply_left(float _Complex *matrix, int leading_dim, float cs, float _Complex sn) {
    int count = 2;

    crot_(&count, &matrix[0], &leading_dim, &matrix[1], &leading_dim, &cs, &sn);
}

static float _Complex clagv2_select_lambda(float _Complex *a, int lda, float _Complex *b, int ldb) {
    const float _Complex a11 = a[0];
    const float _Complex a21 = a[1];
    const float _Complex a12 = a[lda];
    const float _Complex a22 = a[lda + 1];
    const float _Complex b11 = b[0];
    const float _Complex b12 = b[ldb];
    const float _Complex b22 = b[ldb + 1];
    const float _Complex quadratic = b11 * b22;
    const float _Complex linear = (a21 * b12) - (a11 * b22) - (a22 * b11);
    const float _Complex constant = (a11 * a22) - (a21 * a12);

    if (clagv2_abs(quadratic) == 0.0F) {
        if (clagv2_abs(linear) == 0.0F) {
            return clagv2_make(0.0F, 0.0F);
        }
        return -constant / linear;
    }

    {
        const float _Complex discriminant = (linear * linear) - (4.0F * quadratic * constant);
        const float _Complex root = clagv2_sqrt(discriminant);
        const float _Complex numerator =
            (clagv2_abs(linear + root) >= clagv2_abs(linear - root)) ? (-linear - root) : (-linear + root);

        if (clagv2_abs(numerator) == 0.0F) {
            return (-linear) / (2.0F * quadratic);
        }

        return numerator / (2.0F * quadratic);
    }
}

static void clagv2_build_rotation(float _Complex *a, int lda, float _Complex *b, int ldb, float _Complex lambda,
                                  float *csr, float _Complex *snr) {
    const float _Complex m11 = a[0] - (lambda * b[0]);
    const float _Complex m21 = a[1] - (lambda * b[1]);
    const float _Complex m12 = a[lda] - (lambda * b[ldb]);
    const float _Complex m22 = a[lda + 1] - (lambda * b[ldb + 1]);
    float _Complex v1;
    float _Complex v2;
    float norm;

    if ((clagv2_abs(m11) + clagv2_abs(m12)) >= (clagv2_abs(m21) + clagv2_abs(m22))) {
        v1 = -m12;
        v2 = m11;
    } else {
        v1 = -m22;
        v2 = m21;
    }

    norm = hypotf(clagv2_abs(v1), clagv2_abs(v2));
    if (norm == 0.0F) {
        *csr = 1.0F;
        *snr = clagv2_make(0.0F, 0.0F);
        return;
    }

    v1 /= norm;
    v2 /= norm;

    if (clagv2_abs(v1) > 0.0F) {
        const float _Complex phase = clagv2_conj(v1) / clagv2_abs(v1);

        v1 *= phase;
        v2 *= phase;
    }

    *csr = clagv2_abs(v1);
    *snr = v2;
}

LAPACK_AUX FBR_EXPORT void clagv2_(float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *alpha,
                                   float _Complex *beta, float *csl, float _Complex *snl, float *csr,
                                   float _Complex *snr) {
    const float zero_tolerance = 32.0F * FLT_EPSILON;
    float _Complex lambda;
    float _Complex rotation_value;

    if (clagv2_abs(a[1]) <= zero_tolerance * fmaxf(clagv2_matrix_norm(a, *lda), 1.0F)) {
        *csl = 1.0F;
        *snl = clagv2_make(0.0F, 0.0F);
        *csr = 1.0F;
        *snr = clagv2_make(0.0F, 0.0F);
        a[1] = clagv2_make(0.0F, 0.0F);
        b[1] = clagv2_make(0.0F, 0.0F);
        alpha[0] = a[0];
        alpha[1] = a[*lda + 1];
        beta[0] = b[0];
        beta[1] = b[*ldb + 1];
        return;
    }

    lambda = clagv2_select_lambda(a, *lda, b, *ldb);
    clagv2_build_rotation(a, *lda, b, *ldb, lambda, csr, snr);
    clagv2_apply_right(a, *lda, *csr, *snr);
    clagv2_apply_right(b, *ldb, *csr, *snr);

    clartg_(&b[0], &b[1], csl, snl, &rotation_value);
    clagv2_apply_left(a, *lda, *csl, *snl);
    clagv2_apply_left(b, *ldb, *csl, *snl);

    a[1] = clagv2_make(0.0F, 0.0F);
    b[1] = clagv2_make(0.0F, 0.0F);

    alpha[0] = a[0];
    alpha[1] = a[*lda + 1];
    beta[0] = b[0];
    beta[1] = b[*ldb + 1];
}
