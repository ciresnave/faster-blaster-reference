#include "../test_common.h"
#include <blas_reference.h>

static void test_sbdsqr_basic(void) {
    TEST_SUITE("sbdsqr_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        char uplo = 'X';
        int n = 1;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[1] = {1.0F};
        float e[1] = {0.0F};
        float vt[1] = {0.0F};
        int ldvt = 1;
        float u[1] = {0.0F};
        int ldu = 1;
        float c[1] = {0.0F};
        int ldc = 1;
        float work[1] = {0.0F};
        int info = 0;

        sbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, -1, "sbdsqr invalid UPLO info");
    }

    TEST_CASE("Rejects negative N");
    {
        char uplo = 'U';
        int n = -1;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float vt[1] = {0.0F};
        int ldvt = 1;
        float u[1] = {0.0F};
        int ldu = 1;
        float c[1] = {0.0F};
        int ldc = 1;
        float work[1] = {0.0F};
        int info = 0;

        sbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, -2, "sbdsqr negative n info");
    }

    TEST_CASE("Rejects invalid LDVT when vectors requested");
    {
        char uplo = 'U';
        int n = 2;
        int ncvt = 1;
        int nru = 0;
        int ncc = 0;
        float d[2] = {1.0F, 2.0F};
        float e[1] = {0.0F};
        float vt[1] = {0.0F};
        int ldvt = 1;
        float u[1] = {0.0F};
        int ldu = 1;
        float c[1] = {0.0F};
        int ldc = 1;
        float work[2] = {0.0F, 0.0F};
        int info = 0;

        sbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, -9, "sbdsqr invalid ldvt info");
    }

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'U';
        int n = 0;
        int ncvt = 1;
        int nru = 1;
        int ncc = 1;
        float d[1] = {NAN};
        float e[1] = {-0.0F};
        float VT[1] = {11.0F};
        int ldvt = 1;
        float U[1] = {-22.0F};
        int ldu = 1;
        float C[1] = {33.0F};
        int ldc = 1;
        float work[1] = {INFINITY};
        int info = -123;
        const float expected_d[1] = {NAN};
        const float expected_e[1] = {-0.0F};
        const float expected_vt[1] = {11.0F};
        const float expected_u[1] = {-22.0F};
        const float expected_c[1] = {33.0F};
        const float expected_work[1] = {INFINITY};

        sbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, VT, &ldvt, U, &ldu, C, &ldc, work, &info);
        ASSERT_TRUE(info == 0, "sbdsqr_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "sbdsqr_ preserves d");
        ASSERT_TRUE(compare_float_array_ieee(e, expected_e, 1, 0.0F), "sbdsqr_ preserves e");
        ASSERT_TRUE(compare_float_array_ieee(VT, expected_vt, 1, 0.0F), "sbdsqr_ preserves VT");
        ASSERT_TRUE(compare_float_array_ieee(U, expected_u, 1, 0.0F), "sbdsqr_ preserves U");
        ASSERT_TRUE(compare_float_array_ieee(C, expected_c, 1, 0.0F), "sbdsqr_ preserves C");
        ASSERT_TRUE(compare_float_array_ieee(work, expected_work, 1, 0.0F), "sbdsqr_ preserves work");
    }

    TEST_CASE("1x1 normalizes sign and initializes requested vectors");
    {
        char uplo = 'L';
        int n = 1;
        int ncvt = 1;
        int nru = 1;
        int ncc = 0;
        float d[1] = {-3.0F};
        float e[1] = {7.0F};
        float vt[1] = {-9.0F};
        int ldvt = 1;
        float u[1] = {4.0F};
        int ldu = 1;
        float c[1] = {2.0F};
        int ldc = 1;
        float work[1] = {0.0F};
        int info = -1;

        sbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, 0, "sbdsqr 1x1 info");
        ASSERT_EQ_FLT(d[0], 3.0F, 0.0F, "sbdsqr 1x1 singular value");
        ASSERT_EQ_FLT(vt[0], 1.0F, 0.0F, "sbdsqr 1x1 VT identity");
        ASSERT_EQ_FLT(u[0], 1.0F, 0.0F, "sbdsqr 1x1 U identity");
        ASSERT_EQ_FLT(e[0], 7.0F, 0.0F, "sbdsqr 1x1 preserves e");
    }

    TEST_CASE("Diagonal 2x2 returns sorted nonnegative singular values");
    {
        char uplo = 'U';
        int n = 2;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[2] = {-3.0F, 1.0F};
        float e[1] = {0.0F};
        float vt[1] = {0.0F};
        int ldvt = 1;
        float u[1] = {0.0F};
        int ldu = 1;
        float c[1] = {0.0F};
        int ldc = 1;
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        sbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, 0, "sbdsqr 2x2 info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-6F, "sbdsqr smallest singular value");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "sbdsqr largest singular value");
    }
}

int main(void) {
    srand(42);
    test_sbdsqr_basic();
    print_test_summary("sbdsqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
