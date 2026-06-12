/* Test for corghr_ compatibility alias. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_complexf(float real, float imag) {
    return real + (imag * _Complex_I);
}

static void build_expected_q(float tau, float _Complex v2, float _Complex *q) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + (col * 3)] = (row == col) ? make_complexf(1.0F, 0.0F) : make_complexf(0.0F, 0.0F);
        }
    }

    const float _Complex v[2] = {make_complexf(1.0F, 0.0F), v2};
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + ((col + 1) * 3)] -= tau * v[row] * conjf(v[col]);
        }
    }
}

static void test_corghr_basic(void) {
    TEST_SUITE("corghr_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {make_complexf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_complexf(1.0F, 0.0F)};
        float _Complex work[1] = {make_complexf(0.0F, 0.0F)};

        corghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "corghr_ negative n");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = -1;
        int info = -1;
        float _Complex a[9] = {make_complexf(0.0F, 0.0F)};
        float _Complex tau[2] = {make_complexf(1.5238096F, 0.0F), make_complexf(0.0F, 0.0F)};
        float _Complex work[1] = {make_complexf(0.0F, 0.0F)};

        corghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "corghr_ workspace query info");
        ASSERT_TRUE(crealf(work[0]) >= 3.0F, "corghr_ workspace query size");
    }

    TEST_CASE("Builds explicit unitary matrix from one reflector");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        float _Complex a[9] = {make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(0.25F, 0.5F),
                               make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F),
                               make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        float _Complex tau[2] = {make_complexf(1.5238096F, 0.0F), make_complexf(0.0F, 0.0F)};
        float _Complex work[3] = {make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        float _Complex expected[9];

        build_expected_q(crealf(tau[0]), a[2], expected);
        corghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "corghr_ reflector case info");
        for (int idx = 0; idx < 9; ++idx) {
            ASSERT_EQ_FLT(crealf(a[idx]), crealf(expected[idx]), 1.0E-5F, "corghr_ matrix real matches expected Q");
            ASSERT_EQ_FLT(cimagf(a[idx]), cimagf(expected[idx]), 1.0E-5F, "corghr_ matrix imag matches expected Q");
        }
    }
}

int main(void) {
    test_corghr_basic();
    print_test_summary("corghr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
