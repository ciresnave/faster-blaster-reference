/* Tests for dlagv2_ */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void dlagv2_(double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai, double *beta, double *csl,
                    double *snl, double *csr, double *snr);

static void sort_pair(double *first, double *second) {
    if (*first > *second) {
        double temporary = *first;
        *first = *second;
        *second = temporary;
    }
}

static void assert_rotation(double cs, double sn, const char *label) {
    ASSERT_EQ_DBL((cs * cs) + (sn * sn), 1.0, 1.0e-12, label);
}

static void test_dlagv2_diagonal_case(void) {
    TEST_CASE("Diagonal pencil keeps identity rotations and diagonal eigenpairs");
    {
        int lda = 2;
        int ldb = 2;
        double a[4] = {6.0, 0.0, 0.0, 2.0};
        double b[4] = {2.0, 0.0, 0.0, 1.0};
        double alphar[2] = {0.0, 0.0};
        double alphai[2] = {0.0, 0.0};
        double beta[2] = {0.0, 0.0};
        double csl = 0.0;
        double snl = 0.0;
        double csr = 0.0;
        double snr = 0.0;

        dlagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        ASSERT_EQ_DBL(alphar[0], 6.0, 1.0e-12, "alpha_r(1)");
        ASSERT_EQ_DBL(alphar[1], 2.0, 1.0e-12, "alpha_r(2)");
        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0e-12, "alpha_i(1)");
        ASSERT_EQ_DBL(alphai[1], 0.0, 1.0e-12, "alpha_i(2)");
        ASSERT_EQ_DBL(beta[0], 2.0, 1.0e-12, "beta(1)");
        ASSERT_EQ_DBL(beta[1], 1.0, 1.0e-12, "beta(2)");
        ASSERT_EQ_DBL(csl, 1.0, 1.0e-12, "left cosine");
        ASSERT_EQ_DBL(snl, 0.0, 1.0e-12, "left sine");
        ASSERT_EQ_DBL(csr, 1.0, 1.0e-12, "right cosine");
        ASSERT_EQ_DBL(snr, 0.0, 1.0e-12, "right sine");
        ASSERT_EQ_DBL(a[1], 0.0, 1.0e-12, "A(2,1) stays zero");
        ASSERT_EQ_DBL(b[1], 0.0, 1.0e-12, "B(2,1) stays zero");
    }
}

static void test_dlagv2_distinct_real_eigenvalues(void) {
    TEST_CASE("Coupled real pencil produces distinct real eigenvalues");
    {
        int lda = 2;
        int ldb = 2;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {2.0, 0.0, 1.0, 1.0};
        double alphar[2] = {0.0, 0.0};
        double alphai[2] = {0.0, 0.0};
        double beta[2] = {0.0, 0.0};
        double csl = 0.0;
        double snl = 0.0;
        double csr = 0.0;
        double snr = 0.0;
        double lambda0;
        double lambda1;
        double expected0 = (3.0 - sqrt(13.0)) * 0.5;
        double expected1 = (3.0 + sqrt(13.0)) * 0.5;

        dlagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        lambda0 = alphar[0] / beta[0];
        lambda1 = alphar[1] / beta[1];
        sort_pair(&lambda0, &lambda1);

        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0e-12, "alpha_i(1) real branch");
        ASSERT_EQ_DBL(alphai[1], 0.0, 1.0e-12, "alpha_i(2) real branch");
        ASSERT_EQ_DBL(lambda0, expected0, 1.0e-10, "smaller eigenvalue");
        ASSERT_EQ_DBL(lambda1, expected1, 1.0e-10, "larger eigenvalue");
        ASSERT_EQ_DBL(a[1], 0.0, 1.0e-10, "A(2,1) zeroed in Schur form");
        ASSERT_EQ_DBL(b[1], 0.0, 1.0e-10, "B(2,1) zeroed in Schur form");
        assert_rotation(csl, snl, "left rotation normalized");
        assert_rotation(csr, snr, "right rotation normalized");
    }
}

static void test_dlagv2_complex_pair(void) {
    TEST_CASE("Rotation matrix pencil returns conjugate imaginary eigenvalues");
    {
        int lda = 2;
        int ldb = 2;
        double a[4] = {0.0, 1.0, -1.0, 0.0};
        double b[4] = {1.0, 0.0, 0.0, 1.0};
        double alphar[2] = {0.0, 0.0};
        double alphai[2] = {0.0, 0.0};
        double beta[2] = {0.0, 0.0};
        double csl = 0.0;
        double snl = 0.0;
        double csr = 0.0;
        double snr = 0.0;

        dlagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        ASSERT_EQ_DBL(alphar[0], 0.0, 1.0e-12, "alpha_r(1) complex branch");
        ASSERT_EQ_DBL(alphar[1], 0.0, 1.0e-12, "alpha_r(2) complex branch");
        ASSERT_EQ_DBL(alphai[0], 1.0, 1.0e-10, "alpha_i(1) complex branch");
        ASSERT_EQ_DBL(alphai[1], -1.0, 1.0e-10, "alpha_i(2) complex branch");
        ASSERT_EQ_DBL(beta[0], 1.0, 1.0e-12, "beta(1) complex branch");
        ASSERT_EQ_DBL(beta[1], 1.0, 1.0e-12, "beta(2) complex branch");
        ASSERT_EQ_DBL(b[1], 0.0, 1.0e-12, "B(2,1) cleared in complex branch");
        ASSERT_EQ_DBL(b[lda], 0.0, 1.0e-12, "B(1,2) cleared in complex branch");
        assert_rotation(csl, snl, "left complex rotation normalized");
        assert_rotation(csr, snr, "right complex rotation normalized");
    }
}

static void test_dlagv2_singular_b11(void) {
    TEST_CASE("Singular leading B diagonal uses left rotation path");
    {
        int lda = 2;
        int ldb = 2;
        double a[4] = {1.0, 2.0, 0.0, 3.0};
        double b[4] = {0.0, 0.0, 4.0, 5.0};
        double alphar[2] = {0.0, 0.0};
        double alphai[2] = {0.0, 0.0};
        double beta[2] = {0.0, 0.0};
        double csl = 0.0;
        double snl = 0.0;
        double csr = 0.0;
        double snr = 0.0;

        dlagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0e-12, "alpha_i(1) singular b11");
        ASSERT_EQ_DBL(alphai[1], 0.0, 1.0e-12, "alpha_i(2) singular b11");
        ASSERT_EQ_DBL(a[1], 0.0, 1.0e-12, "A(2,1) cleared in singular b11 path");
        ASSERT_EQ_DBL(b[0], 0.0, 1.0e-12, "B(1,1) cleared in singular b11 path");
        ASSERT_EQ_DBL(b[1], 0.0, 1.0e-12, "B(2,1) cleared in singular b11 path");
        assert_rotation(csl, snl, "left singular-b11 rotation normalized");
        assert_rotation(csr, snr, "right singular-b11 rotation normalized");
    }
}

static void test_dlagv2_singular_b22(void) {
    TEST_CASE("Singular trailing B diagonal uses right rotation path");
    {
        int lda = 2;
        int ldb = 2;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {2.0, 0.0, 5.0, 0.0};
        double alphar[2] = {0.0, 0.0};
        double alphai[2] = {0.0, 0.0};
        double beta[2] = {0.0, 0.0};
        double csl = 0.0;
        double snl = 0.0;
        double csr = 0.0;
        double snr = 0.0;

        dlagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0e-12, "alpha_i(1) singular b22");
        ASSERT_EQ_DBL(alphai[1], 0.0, 1.0e-12, "alpha_i(2) singular b22");
        ASSERT_EQ_DBL(a[1], 0.0, 1.0e-12, "A(2,1) cleared in singular b22 path");
        ASSERT_EQ_DBL(b[1], 0.0, 1.0e-12, "B(2,1) cleared in singular b22 path");
        ASSERT_EQ_DBL(b[ldb + 1], 0.0, 1.0e-12, "B(2,2) cleared in singular b22 path");
        assert_rotation(csl, snl, "left singular-b22 rotation normalized");
        assert_rotation(csr, snr, "right singular-b22 rotation normalized");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("dlagv2_ basic");
    test_dlagv2_diagonal_case();
    test_dlagv2_distinct_real_eigenvalues();
    test_dlagv2_complex_pair();
    test_dlagv2_singular_b11();
    test_dlagv2_singular_b22();
    print_test_summary("dlagv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
