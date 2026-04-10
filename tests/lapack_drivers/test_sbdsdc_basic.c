/* Test for sbdsdc_ */
#include "../test_common.h"

extern void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt,
                    float *q, int *iq, float *work, int *iwork, int *info);

static void test_sbdsdc_basic(void) {
    TEST_SUITE("sbdsdc_ basic");

    TEST_CASE("Rejects unsupported COMPQ modes");
    {
        char uplo = 'U';
        char compq = 'I';
        int n = 2;
        int ldu = 1;
        int ldvt = 1;
        int info = 0;
        float d[2] = {3.0F, 1.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F};
        float vt[1] = {0.0F};
        float q[1] = {0.0F};
        float work[2] = {9.0F, 9.0F};
        int iq[1] = {7};
        int iwork[2] = {5, 5};

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(-2, info, "sbdsdc invalid COMPQ info");
    }

    TEST_CASE("Rejects negative sizes");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = -1;
        int ldu = 1;
        int ldvt = 1;
        int info = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F};
        float vt[1] = {0.0F};
        float q[1] = {0.0F};
        float work[1] = {0.0F};
        int iq[1] = {0};
        int iwork[1] = {0};

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(-3, info, "sbdsdc negative n info");
    }

    TEST_CASE("Computes sorted singular values with COMPQ='N'");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 2;
        int ldu = 1;
        int ldvt = 1;
        int info = -1;
        float d[2] = {3.0F, 1.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F};
        float vt[1] = {0.0F};
        float q[1] = {0.0F};
        float work[4] = {11.0F, 0.0F, 0.0F, 0.0F};
        int iq[1] = {9};
        int iwork[2] = {8, 8};

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sbdsdc success info");
        ASSERT_EQ_FLT(1.0F, d[0], 1.0e-6F, "sbdsdc smallest singular value");
        ASSERT_EQ_FLT(3.0F, d[1], 1.0e-6F, "sbdsdc largest singular value");
        ASSERT_EQ_INT(0, iq[0], "sbdsdc iq cleared");
        ASSERT_EQ_INT(0, iwork[0], "sbdsdc iwork cleared");
        ASSERT_EQ_FLT(0.0F, work[0], 0.0F, "sbdsdc work flag cleared");
    }
}

int main(void) {
    srand(42);
    test_sbdsdc_basic();
    print_test_summary("sbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
