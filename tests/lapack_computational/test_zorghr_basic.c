/* Test for zorghr_ compatibility alias. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_complex(double real, double imag) {
    return real + (imag * _Complex_I);
}

static void build_expected_q(double tau, double _Complex v2, double _Complex *q) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + (col * 3)] = (row == col) ? make_complex(1.0, 0.0) : make_complex(0.0, 0.0);
        }
    }

    const double _Complex v[2] = {make_complex(1.0, 0.0), v2};
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + ((col + 1) * 3)] -= tau * v[row] * conj(v[col]);
        }
    }
}

static void test_zorghr_basic(void) {
    TEST_SUITE("zorghr_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {make_complex(0.0, 0.0)};
        double _Complex tau[1] = {make_complex(1.0, 0.0)};
        double _Complex work[1] = {make_complex(0.0, 0.0)};

        zorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zorghr_ negative n");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = -1;
        int info = -1;
        double _Complex a[9] = {make_complex(0.0, 0.0)};
        double _Complex tau[2] = {make_complex(1.5238095238095237, 0.0), make_complex(0.0, 0.0)};
        double _Complex work[1] = {make_complex(0.0, 0.0)};

        zorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zorghr_ workspace query info");
        ASSERT_TRUE(creal(work[0]) >= 3.0, "zorghr_ workspace query size");
    }

    TEST_CASE("Builds explicit unitary matrix from one reflector");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        double _Complex a[9] = {make_complex(0.0, 0.0), make_complex(0.0, 0.0), make_complex(0.25, 0.5),
                                make_complex(0.0, 0.0), make_complex(0.0, 0.0), make_complex(0.0, 0.0),
                                make_complex(0.0, 0.0), make_complex(0.0, 0.0), make_complex(0.0, 0.0)};
        double _Complex tau[2] = {make_complex(1.5238095238095237, 0.0), make_complex(0.0, 0.0)};
        double _Complex work[3] = {make_complex(0.0, 0.0), make_complex(0.0, 0.0), make_complex(0.0, 0.0)};
        double _Complex expected[9];

        build_expected_q(creal(tau[0]), a[2], expected);
        zorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zorghr_ reflector case info");
        for (int idx = 0; idx < 9; ++idx) {
            ASSERT_EQ_DBL(creal(a[idx]), creal(expected[idx]), 1.0e-12, "zorghr_ matrix real matches expected Q");
            ASSERT_EQ_DBL(cimag(a[idx]), cimag(expected[idx]), 1.0e-12, "zorghr_ matrix imag matches expected Q");
        }
    }
}

int main(void) {
    test_zorghr_basic();
    print_test_summary("zorghr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
