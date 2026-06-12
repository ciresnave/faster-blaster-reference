#include "../test_common.h"

extern void cbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float _Complex *u, int *ldu,
                    float _Complex *vt, int *ldvt, float *q, int *iq, float *work, int *iwork, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_cbdsdc_basic(void) {
    TEST_SUITE("cbdsdc_ basic");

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
        float _Complex u[1] = {make_cf(0.0F, 0.0F)};
        float _Complex vt[1] = {make_cf(0.0F, 0.0F)};
        float q[1] = {0.0F};
        float work[2] = {9.0F, 9.0F};
        int iq[1] = {7};
        int iwork[2] = {5, 5};

        cbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(-2, info, "cbdsdc invalid COMPQ info");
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
        float _Complex u[1] = {make_cf(0.0F, 0.0F)};
        float _Complex vt[1] = {make_cf(0.0F, 0.0F)};
        float q[1] = {0.0F};
        float work[1] = {0.0F};
        int iq[1] = {0};
        int iwork[1] = {0};

        cbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(-3, info, "cbdsdc negative n info");
    }

    TEST_CASE("Quick return for n=0 clears scratch state");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 0;
        int ldu = 1;
        int ldvt = 1;
        int info = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex u[1] = {make_cf(1.0F, 0.0F)};
        float _Complex vt[1] = {make_cf(1.0F, 0.0F)};
        float q[1] = {2.0F};
        float work[1] = {11.0F};
        int iq[1] = {9};
        int iwork[1] = {8};

        cbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "cbdsdc n=0 info");
        ASSERT_EQ_INT(0, iq[0], "cbdsdc n=0 iq cleared");
        ASSERT_EQ_INT(0, iwork[0], "cbdsdc n=0 iwork cleared");
        ASSERT_EQ_FLT(0.0F, work[0], 0.0F, "cbdsdc n=0 work cleared");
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
        float _Complex u[1] = {make_cf(0.0F, 0.0F)};
        float _Complex vt[1] = {make_cf(0.0F, 0.0F)};
        float q[1] = {0.0F};
        float work[4] = {11.0F, 0.0F, 0.0F, 0.0F};
        int iq[1] = {9};
        int iwork[2] = {8, 8};

        cbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "cbdsdc success info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-6F, "cbdsdc smallest singular value");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "cbdsdc largest singular value");
        ASSERT_EQ_INT(0, iq[0], "cbdsdc iq cleared");
        ASSERT_EQ_INT(0, iwork[0], "cbdsdc iwork cleared");
        ASSERT_EQ_FLT(0.0F, work[0], 0.0F, "cbdsdc work flag cleared");
    }
}

int main(void) {
    srand(42);
    test_cbdsdc_basic();
    print_test_summary("cbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
