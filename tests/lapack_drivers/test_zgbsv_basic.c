
/* Deterministic tests for zgbsv_. */
#include "../test_common.h"

extern void zgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b,
                   int *ldb, int *info);

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void fill_reference_band(double _Complex *ab) {
    memset(ab, 0, 12 * sizeof(*ab));
    ab[2] = make_complex_double(4.0, 0.0);
    ab[3] = make_complex_double(2.0, 0.0);
    ab[5] = make_complex_double(1.0, 0.0);
    ab[6] = make_complex_double(5.0, 0.0);
    ab[7] = make_complex_double(3.0, 0.0);
    ab[9] = make_complex_double(1.0, 0.0);
    ab[10] = make_complex_double(6.0, 0.0);
}

static void test_zgbsv_basic(void) {
    TEST_SUITE("zgbsv_ basic");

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
        double _Complex ab[12];
        double _Complex b[3] = {
            make_complex_double(6.0, 3.0),
            make_complex_double(11.0, -1.0),
            make_complex_double(0.0, 9.0),
        };

        fill_reference_band(ab);
        zgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zgbsv_ returns success");
        ASSERT_EQ_DBL(__real__ b[0], 1.0, 1.0e-12, "zgbsv_ solves x[0].real");
        ASSERT_EQ_DBL(__imag__ b[0], 1.0, 1.0e-12, "zgbsv_ solves x[0].imag");
        ASSERT_EQ_DBL(__real__ b[1], 2.0, 1.0e-12, "zgbsv_ solves x[1].real");
        ASSERT_EQ_DBL(__imag__ b[1], -1.0, 1.0e-12, "zgbsv_ solves x[1].imag");
        ASSERT_EQ_DBL(__real__ b[2], -1.0, 1.0e-12, "zgbsv_ solves x[2].real");
        ASSERT_EQ_DBL(__imag__ b[2], 2.0, 1.0e-12, "zgbsv_ solves x[2].imag");
        ASSERT_TRUE(ipiv[0] >= 1, "zgbsv_ writes pivot data");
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
        double _Complex ab[1] = {make_complex_double(0.0, 0.0)};
        double _Complex b[1] = {make_complex_double(5.0, -2.0)};

        zgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 1, "zgbsv_ reports a singular pivot");
        ASSERT_EQ_DBL(__real__ b[0], 5.0, 0.0, "zgbsv_ leaves B.real unchanged on singular factorization");
        ASSERT_EQ_DBL(__imag__ b[0], -2.0, 0.0, "zgbsv_ leaves B.imag unchanged on singular factorization");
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
        double _Complex ab[4] = {
            make_complex_double(9.0, 0.0),
            make_complex_double(8.0, 0.0),
            make_complex_double(7.0, 0.0),
            make_complex_double(6.0, 0.0),
        };
        double _Complex b[1] = {make_complex_double(123.0, -4.0)};

        zgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zgbsv_ quick-return succeeds");
        ASSERT_EQ_DBL(__real__ b[0], 123.0, 0.0, "zgbsv_ leaves B.real unchanged on quick return");
        ASSERT_EQ_DBL(__imag__ b[0], -4.0, 0.0, "zgbsv_ leaves B.imag unchanged on quick return");
        ASSERT_EQ_INT(ipiv[0], 77, "zgbsv_ leaves pivot data unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_zgbsv_basic();
    print_test_summary("zgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
