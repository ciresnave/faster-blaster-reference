
/* Deterministic tests for cgbsv_. */
#include "../test_common.h"

extern void cgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b,
                   int *ldb, int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void fill_reference_band(float _Complex *ab) {
    memset(ab, 0, 12 * sizeof(*ab));
    ab[2] = make_complex_float(4.0F, 0.0F);
    ab[3] = make_complex_float(2.0F, 0.0F);
    ab[5] = make_complex_float(1.0F, 0.0F);
    ab[6] = make_complex_float(5.0F, 0.0F);
    ab[7] = make_complex_float(3.0F, 0.0F);
    ab[9] = make_complex_float(1.0F, 0.0F);
    ab[10] = make_complex_float(6.0F, 0.0F);
}

static void test_cgbsv_basic(void) {
    TEST_SUITE("cgbsv_ basic");

    TEST_CASE("Solves a 3x3 complex banded system");
    {
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 4;
        int ldb = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        float _Complex ab[12];
        float _Complex b[3] = {
            make_complex_float(6.0F, 3.0F),
            make_complex_float(11.0F, -1.0F),
            make_complex_float(0.0F, 9.0F),
        };

        fill_reference_band(ab);
        cgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cgbsv_ returns success");
        ASSERT_EQ_FLT(__real__ b[0], 1.0F, 1.0e-4F, "cgbsv_ solves x[0].real");
        ASSERT_EQ_FLT(__imag__ b[0], 1.0F, 1.0e-4F, "cgbsv_ solves x[0].imag");
        ASSERT_EQ_FLT(__real__ b[1], 2.0F, 1.0e-4F, "cgbsv_ solves x[1].real");
        ASSERT_EQ_FLT(__imag__ b[1], -1.0F, 1.0e-4F, "cgbsv_ solves x[1].imag");
        ASSERT_EQ_FLT(__real__ b[2], -1.0F, 1.0e-4F, "cgbsv_ solves x[2].real");
        ASSERT_EQ_FLT(__imag__ b[2], 2.0F, 1.0e-4F, "cgbsv_ solves x[2].imag");
        ASSERT_TRUE(ipiv[0] >= 1, "cgbsv_ writes pivot data");
    }

    TEST_CASE("Reports a singular 1x1 banded system");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int ldab = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex ab[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex b[1] = {make_complex_float(5.0F, -2.0F)};

        cgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 1, "cgbsv_ reports a singular pivot");
        ASSERT_EQ_FLT(__real__ b[0], 5.0F, 0.0F, "cgbsv_ leaves B.real unchanged on singular factorization");
        ASSERT_EQ_FLT(__imag__ b[0], -2.0F, 0.0F, "cgbsv_ leaves B.imag unchanged on singular factorization");
    }

    TEST_CASE("Quick-returns when there are no equations");
    {
        int n = 0;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 4;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {77};
        float _Complex ab[4] = {
            make_complex_float(9.0F, 0.0F),
            make_complex_float(8.0F, 0.0F),
            make_complex_float(7.0F, 0.0F),
            make_complex_float(6.0F, 0.0F),
        };
        float _Complex b[1] = {make_complex_float(123.0F, -4.0F)};

        cgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cgbsv_ quick-return succeeds");
        ASSERT_EQ_FLT(__real__ b[0], 123.0F, 0.0F, "cgbsv_ leaves B.real unchanged on quick return");
        ASSERT_EQ_FLT(__imag__ b[0], -4.0F, 0.0F, "cgbsv_ leaves B.imag unchanged on quick return");
        ASSERT_EQ_INT(ipiv[0], 77, "cgbsv_ leaves pivot data unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_cgbsv_basic();
    print_test_summary("cgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
