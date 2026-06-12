/* Deterministic tests for zgttrs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zgttrs_basic(void) {
    TEST_SUITE("zgttrs_ basic");

    TEST_CASE("Invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {2.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {1.0};

        zgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -1, "zgttrs_ rejects invalid trans");
    }

    TEST_CASE("Negative n is rejected");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {2.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {1.0};

        zgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -2, "zgttrs_ rejects negative n");
    }

    TEST_CASE("Negative nrhs is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {2.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {1.0};

        zgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -3, "zgttrs_ rejects negative nrhs");
    }

    TEST_CASE("Too-small ldb is rejected");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        double _Complex dl[1] = {0.5};
        double _Complex d[2] = {2.0, 3.0};
        double _Complex du[1] = {4.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[2] = {10.0, 11.0};

        zgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -10, "zgttrs_ rejects too-small ldb");
    }

    TEST_CASE("N equals zero quick return preserves RHS");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {7};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {2.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {9.0 + 3.0 * (_Complex_I)};

        zgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zgttrs_ quick return succeeds");
        ASSERT_EQ_DBL(__real__(b[0]), 9.0, 1.0e-12, "zgttrs_ quick return preserves RHS real part");
        ASSERT_EQ_DBL(__imag__(b[0]), 3.0, 1.0e-12, "zgttrs_ quick return preserves RHS imaginary part");
    }

    TEST_CASE("No-transpose solve returns expected solution");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex dl[1] = {0.5};
        double _Complex d[2] = {2.0, 3.0};
        double _Complex du[1] = {4.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[2] = {10.0, 11.0};

        zgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zgttrs_ no-transpose solve succeeds");
        ASSERT_EQ_DBL(__real__(b[0]), 1.0, 1.0e-12, "zgttrs_ recovers first solution entry real part");
        ASSERT_EQ_DBL(__imag__(b[0]), 0.0, 1.0e-12, "zgttrs_ recovers first solution entry imaginary part");
        ASSERT_EQ_DBL(__real__(b[1]), 2.0, 1.0e-12, "zgttrs_ recovers second solution entry real part");
        ASSERT_EQ_DBL(__imag__(b[1]), 0.0, 1.0e-12, "zgttrs_ recovers second solution entry imaginary part");
    }

    TEST_CASE("Conjugate-transpose solve returns expected solution");
    {
        char trans = 'C';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {1.0 + 2.0 * (_Complex_I)};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {-5.0 * (_Complex_I)};

        zgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zgttrs_ conjugate-transpose solve succeeds");
        ASSERT_EQ_DBL(__real__(b[0]), 2.0, 1.0e-12, "zgttrs_ conjugate-transpose recovers real part");
        ASSERT_EQ_DBL(__imag__(b[0]), -1.0, 1.0e-12, "zgttrs_ conjugate-transpose recovers imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zgttrs_basic();
    print_test_summary("zgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
