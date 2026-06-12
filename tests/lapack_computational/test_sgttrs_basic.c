/* Deterministic tests for sgttrs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sgttrs_basic(void) {
    TEST_SUITE("sgttrs_ basic");

    TEST_CASE("Invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float dl[1] = {0.0F};
        float d[1] = {2.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {1.0F};

        sgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -1, "sgttrs_ rejects invalid trans");
    }

    TEST_CASE("Negative n is rejected");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float dl[1] = {0.0F};
        float d[1] = {2.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {1.0F};

        sgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -2, "sgttrs_ rejects negative n");
    }

    TEST_CASE("Negative nrhs is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float dl[1] = {0.0F};
        float d[1] = {2.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {1.0F};

        sgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -3, "sgttrs_ rejects negative nrhs");
    }

    TEST_CASE("Too-small ldb is rejected");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        float dl[1] = {0.5F};
        float d[2] = {2.0F, 3.0F};
        float du[1] = {4.0F};
        float du2[1] = {0.0F};
        float b[2] = {10.0F, 11.0F};

        sgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -10, "sgttrs_ rejects too-small ldb");
    }

    TEST_CASE("N equals zero quick return preserves RHS");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {7};
        float dl[1] = {0.0F};
        float d[1] = {2.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {9.0F};

        sgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sgttrs_ quick return succeeds");
        ASSERT_EQ_FLT(b[0], 9.0F, 1.0e-6F, "sgttrs_ quick return preserves RHS data");
    }

    TEST_CASE("No-transpose solve returns expected solution");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float dl[1] = {0.5F};
        float d[2] = {2.0F, 3.0F};
        float du[1] = {4.0F};
        float du2[1] = {0.0F};
        float b[2] = {10.0F, 11.0F};

        sgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sgttrs_ no-transpose solve succeeds");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "sgttrs_ recovers first solution entry");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "sgttrs_ recovers second solution entry");
    }

    TEST_CASE("Transpose solve returns expected solution");
    {
        char trans = 'T';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float dl[1] = {0.5F};
        float d[2] = {2.0F, 3.0F};
        float du[1] = {4.0F};
        float du2[1] = {0.0F};
        float b[2] = {4.0F, 14.0F};

        sgttrs_(&trans, &n, &nrhs, dl, d, du, du2, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sgttrs_ transpose solve succeeds");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "sgttrs_ transpose solve recovers first entry");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "sgttrs_ transpose solve recovers second entry");
    }
}

int main(void) {
    srand(42);
    test_sgttrs_basic();
    print_test_summary("sgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
