/* Deterministic tests for cgttrs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cgttrs_basic(void) {
    TEST_SUITE("cgttrs_ basic");

    TEST_CASE("Invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {2.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {1.0F};

        cgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -1, "cgttrs_ rejects invalid trans");
    }

    TEST_CASE("Negative n is rejected");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {2.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {1.0F};

        cgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -2, "cgttrs_ rejects negative n");
    }

    TEST_CASE("Negative nrhs is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {2.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {1.0F};

        cgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -3, "cgttrs_ rejects negative nrhs");
    }

    TEST_CASE("Too-small ldb is rejected");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        float _Complex dl[1] = {0.5F};
        float _Complex d[2] = {2.0F, 3.0F};
        float _Complex du[1] = {4.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[2] = {10.0F, 11.0F};

        cgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -10, "cgttrs_ rejects too-small ldb");
    }

    TEST_CASE("N equals zero quick return preserves RHS");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {7};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {2.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {9.0F + 3.0F * (_Complex_I)};

        cgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cgttrs_ quick return succeeds");
        ASSERT_EQ_FLT(__real__(b[0]), 9.0F, 1.0e-6F, "cgttrs_ quick return preserves RHS real part");
        ASSERT_EQ_FLT(__imag__(b[0]), 3.0F, 1.0e-6F, "cgttrs_ quick return preserves RHS imaginary part");
    }

    TEST_CASE("No-transpose solve returns expected solution");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex dl[1] = {0.5F};
        float _Complex d[2] = {2.0F, 3.0F};
        float _Complex du[1] = {4.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[2] = {10.0F, 11.0F};

        cgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cgttrs_ no-transpose solve succeeds");
        ASSERT_EQ_FLT(__real__(b[0]), 1.0F, 1.0e-5F, "cgttrs_ recovers first solution entry real part");
        ASSERT_EQ_FLT(__imag__(b[0]), 0.0F, 1.0e-5F, "cgttrs_ recovers first solution entry imaginary part");
        ASSERT_EQ_FLT(__real__(b[1]), 2.0F, 1.0e-5F, "cgttrs_ recovers second solution entry real part");
        ASSERT_EQ_FLT(__imag__(b[1]), 0.0F, 1.0e-5F, "cgttrs_ recovers second solution entry imaginary part");
    }

    TEST_CASE("Conjugate-transpose solve returns expected solution");
    {
        char trans = 'C';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {1.0F + 2.0F * (_Complex_I)};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {-5.0F * (_Complex_I)};

        cgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cgttrs_ conjugate-transpose solve succeeds");
        ASSERT_EQ_FLT(__real__(b[0]), 2.0F, 1.0e-5F, "cgttrs_ conjugate-transpose recovers real part");
        ASSERT_EQ_FLT(__imag__(b[0]), -1.0F, 1.0e-5F, "cgttrs_ conjugate-transpose recovers imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cgttrs_basic();
    print_test_summary("cgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
