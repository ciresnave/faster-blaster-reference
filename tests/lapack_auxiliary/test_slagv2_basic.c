/* Tests for slagv2_ */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void slagv2_(float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *csl,
                    float *snl, float *csr, float *snr);

static void sort_pair(float *first, float *second) {
    if (*first > *second) {
        float temporary = *first;
        *first = *second;
        *second = temporary;
    }
}

static void assert_rotation(float cs, float sn, const char *label) {
    ASSERT_EQ_FLT((cs * cs) + (sn * sn), 1.0F, 1.0e-5F, label);
}

static void test_slagv2_diagonal_case(void) {
    TEST_CASE("Diagonal pencil keeps identity rotations and diagonal eigenpairs");
    {
        int lda = 2;
        int ldb = 2;
        float a[4] = {6.0F, 0.0F, 0.0F, 2.0F};
        float b[4] = {2.0F, 0.0F, 0.0F, 1.0F};
        float alphar[2] = {0.0F, 0.0F};
        float alphai[2] = {0.0F, 0.0F};
        float beta[2] = {0.0F, 0.0F};
        float csl = 0.0F;
        float snl = 0.0F;
        float csr = 0.0F;
        float snr = 0.0F;

        slagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        ASSERT_EQ_FLT(alphar[0], 6.0F, 1.0e-6F, "alpha_r(1)");
        ASSERT_EQ_FLT(alphar[1], 2.0F, 1.0e-6F, "alpha_r(2)");
        ASSERT_EQ_FLT(alphai[0], 0.0F, 1.0e-6F, "alpha_i(1)");
        ASSERT_EQ_FLT(alphai[1], 0.0F, 1.0e-6F, "alpha_i(2)");
        ASSERT_EQ_FLT(beta[0], 2.0F, 1.0e-6F, "beta(1)");
        ASSERT_EQ_FLT(beta[1], 1.0F, 1.0e-6F, "beta(2)");
        ASSERT_EQ_FLT(csl, 1.0F, 1.0e-6F, "left cosine");
        ASSERT_EQ_FLT(snl, 0.0F, 1.0e-6F, "left sine");
        ASSERT_EQ_FLT(csr, 1.0F, 1.0e-6F, "right cosine");
        ASSERT_EQ_FLT(snr, 0.0F, 1.0e-6F, "right sine");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-6F, "A(2,1) stays zero");
        ASSERT_EQ_FLT(b[1], 0.0F, 1.0e-6F, "B(2,1) stays zero");
    }
}

static void test_slagv2_distinct_real_eigenvalues(void) {
    TEST_CASE("Coupled real pencil produces distinct real eigenvalues");
    {
        int lda = 2;
        int ldb = 2;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {2.0F, 0.0F, 1.0F, 1.0F};
        float alphar[2] = {0.0F, 0.0F};
        float alphai[2] = {0.0F, 0.0F};
        float beta[2] = {0.0F, 0.0F};
        float csl = 0.0F;
        float snl = 0.0F;
        float csr = 0.0F;
        float snr = 0.0F;
        float lambda0;
        float lambda1;
        float expected0 = (3.0F - sqrtf(13.0F)) * 0.5F;
        float expected1 = (3.0F + sqrtf(13.0F)) * 0.5F;

        slagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        lambda0 = alphar[0] / beta[0];
        lambda1 = alphar[1] / beta[1];
        sort_pair(&lambda0, &lambda1);

        ASSERT_EQ_FLT(alphai[0], 0.0F, 1.0e-5F, "alpha_i(1) real branch");
        ASSERT_EQ_FLT(alphai[1], 0.0F, 1.0e-5F, "alpha_i(2) real branch");
        ASSERT_EQ_FLT(lambda0, expected0, 1.0e-4F, "smaller eigenvalue");
        ASSERT_EQ_FLT(lambda1, expected1, 1.0e-4F, "larger eigenvalue");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-4F, "A(2,1) zeroed in Schur form");
        ASSERT_EQ_FLT(b[1], 0.0F, 1.0e-4F, "B(2,1) zeroed in Schur form");
        assert_rotation(csl, snl, "left rotation normalized");
        assert_rotation(csr, snr, "right rotation normalized");
    }
}

static void test_slagv2_complex_pair(void) {
    TEST_CASE("Rotation matrix pencil returns conjugate imaginary eigenvalues");
    {
        int lda = 2;
        int ldb = 2;
        float a[4] = {0.0F, 1.0F, -1.0F, 0.0F};
        float b[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float alphar[2] = {0.0F, 0.0F};
        float alphai[2] = {0.0F, 0.0F};
        float beta[2] = {0.0F, 0.0F};
        float csl = 0.0F;
        float snl = 0.0F;
        float csr = 0.0F;
        float snr = 0.0F;

        slagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        ASSERT_EQ_FLT(alphar[0], 0.0F, 1.0e-5F, "alpha_r(1) complex branch");
        ASSERT_EQ_FLT(alphar[1], 0.0F, 1.0e-5F, "alpha_r(2) complex branch");
        ASSERT_EQ_FLT(alphai[0], 1.0F, 1.0e-4F, "alpha_i(1) complex branch");
        ASSERT_EQ_FLT(alphai[1], -1.0F, 1.0e-4F, "alpha_i(2) complex branch");
        ASSERT_EQ_FLT(beta[0], 1.0F, 1.0e-5F, "beta(1) complex branch");
        ASSERT_EQ_FLT(beta[1], 1.0F, 1.0e-5F, "beta(2) complex branch");
        ASSERT_EQ_FLT(b[1], 0.0F, 1.0e-5F, "B(2,1) cleared in complex branch");
        ASSERT_EQ_FLT(b[lda], 0.0F, 1.0e-5F, "B(1,2) cleared in complex branch");
        assert_rotation(csl, snl, "left complex rotation normalized");
        assert_rotation(csr, snr, "right complex rotation normalized");
    }
}

static void test_slagv2_singular_b11(void) {
    TEST_CASE("Singular leading B diagonal uses left rotation path");
    {
        int lda = 2;
        int ldb = 2;
        float a[4] = {1.0F, 2.0F, 0.0F, 3.0F};
        float b[4] = {0.0F, 0.0F, 4.0F, 5.0F};
        float alphar[2] = {0.0F, 0.0F};
        float alphai[2] = {0.0F, 0.0F};
        float beta[2] = {0.0F, 0.0F};
        float csl = 0.0F;
        float snl = 0.0F;
        float csr = 0.0F;
        float snr = 0.0F;

        slagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        ASSERT_EQ_FLT(alphai[0], 0.0F, 1.0e-5F, "alpha_i(1) singular b11");
        ASSERT_EQ_FLT(alphai[1], 0.0F, 1.0e-5F, "alpha_i(2) singular b11");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-5F, "A(2,1) cleared in singular b11 path");
        ASSERT_EQ_FLT(b[0], 0.0F, 1.0e-5F, "B(1,1) cleared in singular b11 path");
        ASSERT_EQ_FLT(b[1], 0.0F, 1.0e-5F, "B(2,1) cleared in singular b11 path");
        assert_rotation(csl, snl, "left singular-b11 rotation normalized");
        assert_rotation(csr, snr, "right singular-b11 rotation normalized");
    }
}

static void test_slagv2_singular_b22(void) {
    TEST_CASE("Singular trailing B diagonal uses right rotation path");
    {
        int lda = 2;
        int ldb = 2;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {2.0F, 0.0F, 5.0F, 0.0F};
        float alphar[2] = {0.0F, 0.0F};
        float alphai[2] = {0.0F, 0.0F};
        float beta[2] = {0.0F, 0.0F};
        float csl = 0.0F;
        float snl = 0.0F;
        float csr = 0.0F;
        float snr = 0.0F;

        slagv2_(a, &lda, b, &ldb, alphar, alphai, beta, &csl, &snl, &csr, &snr);

        ASSERT_EQ_FLT(alphai[0], 0.0F, 1.0e-5F, "alpha_i(1) singular b22");
        ASSERT_EQ_FLT(alphai[1], 0.0F, 1.0e-5F, "alpha_i(2) singular b22");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-5F, "A(2,1) cleared in singular b22 path");
        ASSERT_EQ_FLT(b[1], 0.0F, 1.0e-5F, "B(2,1) cleared in singular b22 path");
        ASSERT_EQ_FLT(b[ldb + 1], 0.0F, 1.0e-5F, "B(2,2) cleared in singular b22 path");
        assert_rotation(csl, snl, "left singular-b22 rotation normalized");
        assert_rotation(csr, snr, "right singular-b22 rotation normalized");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("slagv2_ basic");
    test_slagv2_diagonal_case();
    test_slagv2_distinct_real_eigenvalues();
    test_slagv2_complex_pair();
    test_slagv2_singular_b11();
    test_slagv2_singular_b22();
    print_test_summary("slagv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
