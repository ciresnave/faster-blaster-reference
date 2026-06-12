/* Deterministic tests for ctzrzf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_ctzrzf_basic(void) {
    TEST_SUITE("ctzrzf_ basic");

    TEST_CASE("Reports workspace size during query without modifying inputs");
    {
        int m = 2;
        int n = 4;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        float _Complex a[8] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F), csetf(3.0F, 0.0F), csetf(4.0F, 0.0F),
                               csetf(5.0F, 0.0F), csetf(6.0F, 0.0F), csetf(7.0F, 0.0F), csetf(8.0F, 0.0F)};
        float _Complex tau[2] = {csetf(-1.0F, 0.0F), csetf(-2.0F, 0.0F)};
        float _Complex work[1] = {csetf(-3.0F, 0.0F)};
        const float _Complex expected_a[8] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F), csetf(3.0F, 0.0F),
                                              csetf(4.0F, 0.0F), csetf(5.0F, 0.0F), csetf(6.0F, 0.0F),
                                              csetf(7.0F, 0.0F), csetf(8.0F, 0.0F)};
        const float _Complex expected_tau[2] = {csetf(-1.0F, 0.0F), csetf(-2.0F, 0.0F)};

        ctzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ctzrzf_ query returns success");
        ASSERT_EQ_FLT(crealf(work[0]), 2.0F, 0.0F, "ctzrzf_ query reports minimum workspace real part");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 0.0F, "ctzrzf_ query reports minimum workspace imaginary part");
        ASSERT_TRUE(compare_complex_float_array_ieee(a, expected_a, 8, 0.0F), "ctzrzf_ query preserves A");
        ASSERT_TRUE(compare_complex_float_array_ieee(tau, expected_tau, 2, 0.0F), "ctzrzf_ query preserves tau");
    }

    TEST_CASE("Reduces a 1x2 complex row to triangular form");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        float _Complex a[2] = {csetf(3.0F, 0.0F), csetf(4.0F, 0.0F)};
        float _Complex tau[1] = {csetf(0.0F, 0.0F)};
        float _Complex work[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

        ctzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ctzrzf_ returns success");
        ASSERT_EQ_FLT(crealf(a[0]), -5.0F, 1.0e-5F, "ctzrzf_ stores the R entry real part");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "ctzrzf_ stores the R entry imaginary part");
        ASSERT_EQ_FLT(crealf(a[1]), 0.5F, 1.0e-5F, "ctzrzf_ stores the reflector tail real part");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 1.0e-5F, "ctzrzf_ stores the reflector tail imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 1.6F, 1.0e-5F, "ctzrzf_ stores tau real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "ctzrzf_ stores tau imaginary part");
    }

    TEST_CASE("Leaves a complex row unchanged when the trailing block is already zero");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        float _Complex a[2] = {csetf(3.0F, 0.0F), csetf(0.0F, 0.0F)};
        float _Complex tau[1] = {csetf(-1.0F, 2.0F)};
        float _Complex work[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

        ctzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ctzrzf_ returns success for a zero tail");
        ASSERT_EQ_FLT(crealf(a[0]), 3.0F, 0.0F, "ctzrzf_ preserves the diagonal real part");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 0.0F, "ctzrzf_ preserves the diagonal imaginary part");
        ASSERT_EQ_FLT(crealf(a[1]), 0.0F, 0.0F, "ctzrzf_ preserves the zero tail real part");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 0.0F, "ctzrzf_ preserves the zero tail imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 0.0F, "ctzrzf_ sets tau real part to zero");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 0.0F, "ctzrzf_ sets tau imaginary part to zero");
    }

    TEST_CASE("Leaves a square matrix unchanged and zeros tau");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        float _Complex a[4] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F), csetf(3.0F, 0.0F), csetf(4.0F, 0.0F)};
        float _Complex tau[2] = {csetf(-1.0F, 2.0F), csetf(-2.0F, 3.0F)};
        float _Complex work[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
        const float _Complex expected_a[4] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F), csetf(3.0F, 0.0F),
                                              csetf(4.0F, 0.0F)};

        ctzrzf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ctzrzf_ square case returns success");
        ASSERT_TRUE(compare_complex_float_array_ieee(a, expected_a, 4, 0.0F), "ctzrzf_ square case preserves A");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 0.0F, "ctzrzf_ square case zeros first tau real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 0.0F, "ctzrzf_ square case zeros first tau imaginary part");
        ASSERT_EQ_FLT(crealf(tau[1]), 0.0F, 0.0F, "ctzrzf_ square case zeros second tau real part");
        ASSERT_EQ_FLT(cimagf(tau[1]), 0.0F, 0.0F, "ctzrzf_ square case zeros second tau imaginary part");
    }
}

int main(void) {
    srand(42);
    test_ctzrzf_basic();
    print_test_summary("ctzrzf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
