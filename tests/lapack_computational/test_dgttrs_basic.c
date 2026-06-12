/* Deterministic tests for dgttrs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dgttrs_basic(void) {
    TEST_SUITE("dgttrs_ basic");

    TEST_CASE("Invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double dl[1] = {0.0};
        double d[1] = {2.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {1.0};

        dgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -1, "dgttrs_ rejects invalid trans");
    }

    TEST_CASE("Negative n is rejected");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double dl[1] = {0.0};
        double d[1] = {2.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {1.0};

        dgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -2, "dgttrs_ rejects negative n");
    }

    TEST_CASE("Negative nrhs is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double dl[1] = {0.0};
        double d[1] = {2.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {1.0};

        dgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -3, "dgttrs_ rejects negative nrhs");
    }

    TEST_CASE("Too-small ldb is rejected");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        double dl[1] = {0.5};
        double d[2] = {2.0, 3.0};
        double du[1] = {4.0};
        double du2[1] = {0.0};
        double b[2] = {10.0, 11.0};

        dgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -10, "dgttrs_ rejects too-small ldb");
    }

    TEST_CASE("N equals zero quick return preserves RHS");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {7};
        double dl[1] = {0.0};
        double d[1] = {2.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {9.0};

        dgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dgttrs_ quick return succeeds");
        ASSERT_EQ_DBL(b[0], 9.0, 1.0e-12, "dgttrs_ quick return preserves RHS data");
    }

    TEST_CASE("No-transpose solve returns expected solution");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double dl[1] = {0.5};
        double d[2] = {2.0, 3.0};
        double du[1] = {4.0};
        double du2[1] = {0.0};
        double b[2] = {10.0, 11.0};

        dgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dgttrs_ no-transpose solve succeeds");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dgttrs_ recovers first solution entry");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dgttrs_ recovers second solution entry");
    }

    TEST_CASE("Transpose solve returns expected solution");
    {
        char trans = 'T';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double dl[1] = {0.5};
        double d[2] = {2.0, 3.0};
        double du[1] = {4.0};
        double du2[1] = {0.0};
        double b[2] = {4.0, 14.0};

        dgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dgttrs_ transpose solve succeeds");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dgttrs_ transpose solve recovers first entry");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dgttrs_ transpose solve recovers second entry");
    }
}

int main(void) {
    srand(42);
    test_dgttrs_basic();
    print_test_summary("dgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
