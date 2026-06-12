/* Deterministic tests for ztzrzf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_ztzrzf_basic(void) {
    TEST_SUITE("ztzrzf_ basic");

    TEST_CASE("Reports workspace size during query without modifying inputs");
    {
        int m = 2;
        int n = 4;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        double _Complex a[8] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(3.0, 0.0), cset(4.0, 0.0),
                                cset(5.0, 0.0), cset(6.0, 0.0), cset(7.0, 0.0), cset(8.0, 0.0)};
        double _Complex tau[2] = {cset(-1.0, 0.0), cset(-2.0, 0.0)};
        double _Complex work[1] = {cset(-3.0, 0.0)};
        const double _Complex expected_a[8] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(3.0, 0.0), cset(4.0, 0.0),
                                               cset(5.0, 0.0), cset(6.0, 0.0), cset(7.0, 0.0), cset(8.0, 0.0)};
        const double _Complex expected_tau[2] = {cset(-1.0, 0.0), cset(-2.0, 0.0)};

        ztzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ztzrzf_ query returns success");
        ASSERT_EQ_DBL(creal(work[0]), 2.0, 0.0, "ztzrzf_ query reports minimum workspace real part");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 0.0, "ztzrzf_ query reports minimum workspace imaginary part");
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected_a, 8, 0.0), "ztzrzf_ query preserves A");
        ASSERT_TRUE(compare_complex_double_array_ieee(tau, expected_tau, 2, 0.0), "ztzrzf_ query preserves tau");
    }

    TEST_CASE("Reduces a 1x2 complex row to triangular form");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        double _Complex a[2] = {cset(3.0, 0.0), cset(4.0, 0.0)};
        double _Complex tau[1] = {cset(0.0, 0.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

        ztzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ztzrzf_ returns success");
        ASSERT_EQ_DBL(creal(a[0]), -5.0, 1.0e-12, "ztzrzf_ stores the R entry real part");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "ztzrzf_ stores the R entry imaginary part");
        ASSERT_EQ_DBL(creal(a[1]), 0.5, 1.0e-12, "ztzrzf_ stores the reflector tail real part");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 1.0e-12, "ztzrzf_ stores the reflector tail imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 1.6, 1.0e-12, "ztzrzf_ stores tau real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "ztzrzf_ stores tau imaginary part");
    }

    TEST_CASE("Leaves a complex row unchanged when the trailing block is already zero");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        double _Complex a[2] = {cset(3.0, 0.0), cset(0.0, 0.0)};
        double _Complex tau[1] = {cset(-1.0, 2.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

        ztzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ztzrzf_ returns success for a zero tail");
        ASSERT_EQ_DBL(creal(a[0]), 3.0, 0.0, "ztzrzf_ preserves the diagonal real part");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 0.0, "ztzrzf_ preserves the diagonal imaginary part");
        ASSERT_EQ_DBL(creal(a[1]), 0.0, 0.0, "ztzrzf_ preserves the zero tail real part");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 0.0, "ztzrzf_ preserves the zero tail imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 0.0, "ztzrzf_ sets tau real part to zero");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 0.0, "ztzrzf_ sets tau imaginary part to zero");
    }

    TEST_CASE("Leaves a square matrix unchanged and zeros tau");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        double _Complex a[4] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(3.0, 0.0), cset(4.0, 0.0)};
        double _Complex tau[2] = {cset(-1.0, 2.0), cset(-2.0, 3.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};
        const double _Complex expected_a[4] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(3.0, 0.0), cset(4.0, 0.0)};

        ztzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ztzrzf_ square case returns success");
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected_a, 4, 0.0), "ztzrzf_ square case preserves A");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 0.0, "ztzrzf_ square case zeros first tau real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 0.0, "ztzrzf_ square case zeros first tau imaginary part");
        ASSERT_EQ_DBL(creal(tau[1]), 0.0, 0.0, "ztzrzf_ square case zeros second tau real part");
        ASSERT_EQ_DBL(cimag(tau[1]), 0.0, 0.0, "ztzrzf_ square case zeros second tau imaginary part");
    }
}

int main(void) {
    srand(42);
    test_ztzrzf_basic();
    print_test_summary("ztzrzf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
