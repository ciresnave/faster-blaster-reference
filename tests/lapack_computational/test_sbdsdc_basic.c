#include "../test_common.h"
#include <blas_reference.h>

static void test_sbdsdc_basic(void) {
    TEST_SUITE("sbdsdc_ basic");

    TEST_CASE("Rejects invalid COMPQ");
    {
        char uplo = 'U';
        char compq = 'X';
        int n = 1;
        float d[1] = {1.0F};
        float e[1] = {0.0F};
        float u[1] = {9.0F};
        int ldu = 1;
        float vt[1] = {8.0F};
        int ldvt = 1;
        float q[1] = {7.0F};
        int iq[1] = {-1};
        float work[1] = {6.0F};
        int iwork[1] = {-2};
        int info = 0;

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "sbdsdc invalid compq info");
    }

    TEST_CASE("Rejects negative N");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F};
        int ldu = 1;
        float vt[1] = {0.0F};
        int ldvt = 1;
        float q[1] = {0.0F};
        int iq[1] = {0};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(info, -3, "sbdsdc negative n info");
    }

    TEST_CASE("n=0 quick-return zeroes scratch markers only");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 0;
        float d[1] = {NAN};
        float e[1] = {-0.0F};
        float u[1] = {11.0F};
        int ldu = 1;
        float vt[1] = {22.0F};
        int ldvt = 1;
        float q[1] = {33.0F};
        int iq[1] = {7};
        float work[1] = {INFINITY};
        int iwork[1] = {9};
        int info = -123;
        const float expected_d[1] = {NAN};
        const float expected_e[1] = {-0.0F};
        const float expected_u[1] = {11.0F};
        const float expected_vt[1] = {22.0F};
        const float expected_q[1] = {33.0F};

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sbdsdc n=0 info");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "sbdsdc preserves d");
        ASSERT_TRUE(compare_float_array_ieee(e, expected_e, 1, 0.0F), "sbdsdc preserves e");
        ASSERT_TRUE(compare_float_array_ieee(u, expected_u, 1, 0.0F), "sbdsdc preserves u");
        ASSERT_TRUE(compare_float_array_ieee(vt, expected_vt, 1, 0.0F), "sbdsdc preserves vt");
        ASSERT_TRUE(compare_float_array_ieee(q, expected_q, 1, 0.0F), "sbdsdc preserves q");
        ASSERT_EQ_INT(iq[0], 0, "sbdsdc zeroes iq");
        ASSERT_EQ_INT(iwork[0], 0, "sbdsdc zeroes iwork");
        ASSERT_EQ_FLT(work[0], 0.0F, 0.0F, "sbdsdc zeroes work[0]");
    }

    TEST_CASE("Diagonal 2x2 delegates to sbdsqr and sorts singular values");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 2;
        float d[2] = {-3.0F, 1.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F};
        int ldu = 1;
        float vt[1] = {0.0F};
        int ldvt = 1;
        float q[1] = {55.0F};
        int iq[1] = {12};
        float work[2] = {99.0F, -4.0F};
        int iwork[1] = {13};
        int info = -1;

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sbdsdc 2x2 info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-6F, "sbdsdc smallest singular value");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "sbdsdc largest singular value");
        ASSERT_EQ_INT(iq[0], 0, "sbdsdc 2x2 iq");
        ASSERT_EQ_INT(iwork[0], 0, "sbdsdc 2x2 iwork");
        ASSERT_EQ_FLT(work[0], 0.0F, 0.0F, "sbdsdc 2x2 work[0]");
    }
}

int main(void) {
    srand(42);
    test_sbdsdc_basic();
    print_test_summary("sbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}