/* Tests for zlagv2_ */
#include "../test_common.h"

extern void zlagv2_(double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *alpha,
                    double _Complex *beta, double *csl, double _Complex *snl, double *csr, double _Complex *snr);

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static double abs_zc(double _Complex value) {
    return hypot(__real__ value, __imag__ value);
}

static double diff_zc(double _Complex left, double _Complex right) {
    return abs_zc(left - right);
}

static double determinant_residual_zc(const double _Complex *a, const double _Complex *b, double _Complex lambda) {
    const double _Complex m11 = a[0] - (lambda * b[0]);
    const double _Complex m21 = a[1] - (lambda * b[1]);
    const double _Complex m12 = a[2] - (lambda * b[2]);
    const double _Complex m22 = a[3] - (lambda * b[3]);

    return abs_zc((m11 * m22) - (m21 * m12));
}

static void assert_unitary_rotation(double cs, double _Complex sn, const char *label) {
    ASSERT_EQ_DBL((cs * cs) + (abs_zc(sn) * abs_zc(sn)), 1.0, 2.0e-12, label);
}

static void assert_eigen_pair_matches(double _Complex first, double _Complex second, double _Complex expected_first,
                                      double _Complex expected_second, const char *label) {
    const double forward = fmax(diff_zc(first, expected_first), diff_zc(second, expected_second));
    const double reverse = fmax(diff_zc(first, expected_second), diff_zc(second, expected_first));

    ASSERT_TRUE(fmin(forward, reverse) <= 5.0e-12, label);
}

static void test_zlagv2_diagonal_case(void) {
    TEST_CASE("Diagonal pencil returns diagonal alpha/beta and identity rotations");
    {
        int lda = 2;
        int ldb = 2;
        double _Complex a[4] = {make_zc(2.0, 1.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(-1.0, 3.0)};
        double _Complex b[4] = {make_zc(1.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(1.0, 0.0)};
        double _Complex alpha[2] = {0.0, 0.0};
        double _Complex beta[2] = {0.0, 0.0};
        double csl = 0.0;
        double _Complex snl = 0.0;
        double csr = 0.0;
        double _Complex snr = 0.0;

        zlagv2_(a, &lda, b, &ldb, alpha, beta, &csl, &snl, &csr, &snr);

        ASSERT_TRUE(compare_complex_double_array_ieee(alpha, (double _Complex[]){make_zc(2.0, 1.0), make_zc(-1.0, 3.0)},
                                                      2, 1.0e-12),
                    "alpha matches diagonal");
        ASSERT_TRUE(compare_complex_double_array_ieee(beta, (double _Complex[]){make_zc(1.0, 0.0), make_zc(1.0, 0.0)},
                                                      2, 1.0e-12),
                    "beta matches identity");
        ASSERT_EQ_DBL(csl, 1.0, 1.0e-12, "left cosine identity");
        ASSERT_EQ_DBL(abs_zc(snl), 0.0, 1.0e-12, "left sine identity");
        ASSERT_EQ_DBL(csr, 1.0, 1.0e-12, "right cosine identity");
        ASSERT_EQ_DBL(abs_zc(snr), 0.0, 1.0e-12, "right sine identity");
    }
}

static void test_zlagv2_rotation_pencil(void) {
    TEST_CASE("Rotation pencil yields conjugate imaginary eigenvalues");
    {
        int lda = 2;
        int ldb = 2;
        double _Complex a[4] = {make_zc(0.0, 0.0), make_zc(1.0, 0.0), make_zc(-1.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex b[4] = {make_zc(1.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(1.0, 0.0)};
        double _Complex alpha[2] = {0.0, 0.0};
        double _Complex beta[2] = {0.0, 0.0};
        double csl = 0.0;
        double _Complex snl = 0.0;
        double csr = 0.0;
        double _Complex snr = 0.0;
        double _Complex lambda0;
        double _Complex lambda1;

        zlagv2_(a, &lda, b, &ldb, alpha, beta, &csl, &snl, &csr, &snr);

        lambda0 = alpha[0] / beta[0];
        lambda1 = alpha[1] / beta[1];

        assert_eigen_pair_matches(lambda0, lambda1, make_zc(0.0, 1.0), make_zc(0.0, -1.0), "rotation eigenvalues");
        ASSERT_EQ_DBL(abs_zc(a[1]), 0.0, 2.0e-12, "A(2,1) zeroed");
        ASSERT_EQ_DBL(abs_zc(b[1]), 0.0, 2.0e-12, "B(2,1) zeroed");
        assert_unitary_rotation(csl, snl, "left rotation normalized");
        assert_unitary_rotation(csr, snr, "right rotation normalized");
    }
}

static void test_zlagv2_general_pencil(void) {
    TEST_CASE("General complex pencil returns generalized eigenvalues of original matrix pair");
    {
        int lda = 2;
        int ldb = 2;
        double _Complex a[4] = {make_zc(2.0, 0.5), make_zc(1.0, -0.25), make_zc(0.5, 1.0), make_zc(3.0, -0.5)};
        double _Complex b[4] = {make_zc(1.0, 0.0), make_zc(0.0, 0.0), make_zc(0.25, -0.5), make_zc(2.0, 0.0)};
        const double _Complex original_a[4] = {make_zc(2.0, 0.5), make_zc(1.0, -0.25), make_zc(0.5, 1.0),
                                               make_zc(3.0, -0.5)};
        const double _Complex original_b[4] = {make_zc(1.0, 0.0), make_zc(0.0, 0.0), make_zc(0.25, -0.5),
                                               make_zc(2.0, 0.0)};
        double _Complex alpha[2] = {0.0, 0.0};
        double _Complex beta[2] = {0.0, 0.0};
        double csl = 0.0;
        double _Complex snl = 0.0;
        double csr = 0.0;
        double _Complex snr = 0.0;
        double _Complex lambda0;
        double _Complex lambda1;

        zlagv2_(a, &lda, b, &ldb, alpha, beta, &csl, &snl, &csr, &snr);

        lambda0 = alpha[0] / beta[0];
        lambda1 = alpha[1] / beta[1];

        ASSERT_EQ_DBL(determinant_residual_zc(original_a, original_b, lambda0), 0.0, 5.0e-10,
                      "lambda0 satisfies det(A-lambdaB)=0");
        ASSERT_EQ_DBL(determinant_residual_zc(original_a, original_b, lambda1), 0.0, 5.0e-10,
                      "lambda1 satisfies det(A-lambdaB)=0");
        ASSERT_EQ_DBL(abs_zc(a[1]), 0.0, 5.0e-12, "general A(2,1) zeroed");
        ASSERT_EQ_DBL(abs_zc(b[1]), 0.0, 5.0e-12, "general B(2,1) zeroed");
        assert_unitary_rotation(csl, snl, "general left rotation normalized");
        assert_unitary_rotation(csr, snr, "general right rotation normalized");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("zlagv2_ basic");
    test_zlagv2_diagonal_case();
    test_zlagv2_rotation_pencil();
    test_zlagv2_general_pencil();
    print_test_summary("zlagv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
