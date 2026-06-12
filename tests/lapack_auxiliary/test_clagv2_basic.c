/* Tests for clagv2_ */
#include "../test_common.h"

extern void clagv2_(float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *alpha,
                    float _Complex *beta, float *csl, float _Complex *snl, float *csr, float _Complex *snr);

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static float abs_cf(float _Complex value) {
    return hypotf(__real__ value, __imag__ value);
}

static float diff_cf(float _Complex left, float _Complex right) {
    return abs_cf(left - right);
}

static float determinant_residual_cf(const float _Complex *a, const float _Complex *b, float _Complex lambda) {
    const float _Complex m11 = a[0] - (lambda * b[0]);
    const float _Complex m21 = a[1] - (lambda * b[1]);
    const float _Complex m12 = a[2] - (lambda * b[2]);
    const float _Complex m22 = a[3] - (lambda * b[3]);

    return abs_cf((m11 * m22) - (m21 * m12));
}

static void assert_unitary_rotation(float cs, float _Complex sn, const char *label) {
    ASSERT_EQ_FLT((cs * cs) + (abs_cf(sn) * abs_cf(sn)), 1.0F, 2.0e-4F, label);
}

static void assert_eigen_pair_matches(float _Complex first, float _Complex second, float _Complex expected_first,
                                      float _Complex expected_second, const char *label) {
    const float forward = fmaxf(diff_cf(first, expected_first), diff_cf(second, expected_second));
    const float reverse = fmaxf(diff_cf(first, expected_second), diff_cf(second, expected_first));

    ASSERT_TRUE(fminf(forward, reverse) <= 5.0e-4F, label);
}

static void test_clagv2_diagonal_case(void) {
    TEST_CASE("Diagonal pencil returns diagonal alpha/beta and identity rotations");
    {
        int lda = 2;
        int ldb = 2;
        float _Complex a[4] = {make_cf(2.0F, 1.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(-1.0F, 3.0F)};
        float _Complex b[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float _Complex alpha[2] = {0.0F, 0.0F};
        float _Complex beta[2] = {0.0F, 0.0F};
        float csl = 0.0F;
        float _Complex snl = 0.0F;
        float csr = 0.0F;
        float _Complex snr = 0.0F;

        clagv2_(a, &lda, b, &ldb, alpha, beta, &csl, &snl, &csr, &snr);

        ASSERT_TRUE(compare_complex_float_array_ieee(
                        alpha, (float _Complex[]){make_cf(2.0F, 1.0F), make_cf(-1.0F, 3.0F)}, 2, 1.0e-6F),
                    "alpha matches diagonal");
        ASSERT_TRUE(compare_complex_float_array_ieee(beta, (float _Complex[]){make_cf(1.0F, 0.0F), make_cf(1.0F, 0.0F)},
                                                     2, 1.0e-6F),
                    "beta matches identity");
        ASSERT_EQ_FLT(csl, 1.0F, 1.0e-6F, "left cosine identity");
        ASSERT_EQ_FLT(abs_cf(snl), 0.0F, 1.0e-6F, "left sine identity");
        ASSERT_EQ_FLT(csr, 1.0F, 1.0e-6F, "right cosine identity");
        ASSERT_EQ_FLT(abs_cf(snr), 0.0F, 1.0e-6F, "right sine identity");
    }
}

static void test_clagv2_rotation_pencil(void) {
    TEST_CASE("Rotation pencil yields conjugate imaginary eigenvalues");
    {
        int lda = 2;
        int ldb = 2;
        float _Complex a[4] = {make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F), make_cf(-1.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex b[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float _Complex alpha[2] = {0.0F, 0.0F};
        float _Complex beta[2] = {0.0F, 0.0F};
        float csl = 0.0F;
        float _Complex snl = 0.0F;
        float csr = 0.0F;
        float _Complex snr = 0.0F;
        float _Complex lambda0;
        float _Complex lambda1;

        clagv2_(a, &lda, b, &ldb, alpha, beta, &csl, &snl, &csr, &snr);

        lambda0 = alpha[0] / beta[0];
        lambda1 = alpha[1] / beta[1];

        assert_eigen_pair_matches(lambda0, lambda1, make_cf(0.0F, 1.0F), make_cf(0.0F, -1.0F), "rotation eigenvalues");
        ASSERT_EQ_FLT(abs_cf(a[1]), 0.0F, 2.0e-4F, "A(2,1) zeroed");
        ASSERT_EQ_FLT(abs_cf(b[1]), 0.0F, 2.0e-4F, "B(2,1) zeroed");
        assert_unitary_rotation(csl, snl, "left rotation normalized");
        assert_unitary_rotation(csr, snr, "right rotation normalized");
    }
}

static void test_clagv2_general_pencil(void) {
    TEST_CASE("General complex pencil returns generalized eigenvalues of original matrix pair");
    {
        int lda = 2;
        int ldb = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.5F), make_cf(1.0F, -0.25F), make_cf(0.5F, 1.0F), make_cf(3.0F, -0.5F)};
        float _Complex b[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.25F, -0.5F), make_cf(2.0F, 0.0F)};
        const float _Complex original_a[4] = {make_cf(2.0F, 0.5F), make_cf(1.0F, -0.25F), make_cf(0.5F, 1.0F),
                                              make_cf(3.0F, -0.5F)};
        const float _Complex original_b[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.25F, -0.5F),
                                              make_cf(2.0F, 0.0F)};
        float _Complex alpha[2] = {0.0F, 0.0F};
        float _Complex beta[2] = {0.0F, 0.0F};
        float csl = 0.0F;
        float _Complex snl = 0.0F;
        float csr = 0.0F;
        float _Complex snr = 0.0F;
        float _Complex lambda0;
        float _Complex lambda1;

        clagv2_(a, &lda, b, &ldb, alpha, beta, &csl, &snl, &csr, &snr);

        lambda0 = alpha[0] / beta[0];
        lambda1 = alpha[1] / beta[1];

        ASSERT_EQ_FLT(determinant_residual_cf(original_a, original_b, lambda0), 0.0F, 5.0e-3F,
                      "lambda0 satisfies det(A-lambdaB)=0");
        ASSERT_EQ_FLT(determinant_residual_cf(original_a, original_b, lambda1), 0.0F, 5.0e-3F,
                      "lambda1 satisfies det(A-lambdaB)=0");
        ASSERT_EQ_FLT(abs_cf(a[1]), 0.0F, 5.0e-4F, "general A(2,1) zeroed");
        ASSERT_EQ_FLT(abs_cf(b[1]), 0.0F, 5.0e-4F, "general B(2,1) zeroed");
        assert_unitary_rotation(csl, snl, "general left rotation normalized");
        assert_unitary_rotation(csr, snr, "general right rotation normalized");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("clagv2_ basic");
    test_clagv2_diagonal_case();
    test_clagv2_rotation_pencil();
    test_clagv2_general_pencil();
    print_test_summary("clagv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
