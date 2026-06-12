/* Deterministic tests for zgttrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zgttrf_basic(void) {
    TEST_SUITE("zgttrf_ basic");

    TEST_CASE("Negative n is rejected");
    {
        int n = -1;
        int info = 0;
        int ipiv[1] = {0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {1.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};

        zgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, -1, "zgttrf_ rejects negative n");
    }

    TEST_CASE("N equals zero quick return");
    {
        int n = 0;
        int info = -1;
        int ipiv[1] = {7};
        double _Complex dl[1] = {2.0};
        double _Complex d[1] = {3.0};
        double _Complex du[1] = {4.0};
        double _Complex du2[1] = {5.0};

        zgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "zgttrf_ quick return succeeds");
        ASSERT_EQ_INT(ipiv[0], 7, "zgttrf_ quick return preserves ipiv storage");
    }

    TEST_CASE("Zero pivot reports first singular index");
    {
        int n = 1;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {0.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};

        zgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 1, "zgttrf_ reports zero leading pivot");
        ASSERT_EQ_INT(ipiv[0], 1, "zgttrf_ initializes the first pivot index");
    }

    TEST_CASE("Two by two pivoting swaps first row and scales subdiagonal");
    {
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex dl[1] = {4.0};
        double _Complex d[2] = {1.0, 5.0};
        double _Complex du[1] = {6.0};
        double _Complex du2[1] = {-1.0};

        zgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "zgttrf_ factors a pivoted 2x2 system");
        ASSERT_EQ_INT(ipiv[0], 2, "zgttrf_ records the row interchange");
        ASSERT_EQ_INT(ipiv[1], 2, "zgttrf_ leaves the second pivot unchanged");
        ASSERT_EQ_DBL(__real__(d[0]), 4.0, 1.0e-12, "zgttrf_ swaps the first diagonal entry real part");
        ASSERT_EQ_DBL(__imag__(d[0]), 0.0, 1.0e-12, "zgttrf_ swaps the first diagonal entry imaginary part");
        ASSERT_EQ_DBL(__real__(dl[0]), 0.25, 1.0e-12, "zgttrf_ stores the scaled multiplier real part");
        ASSERT_EQ_DBL(__imag__(dl[0]), 0.0, 1.0e-12, "zgttrf_ stores the scaled multiplier imaginary part");
        ASSERT_EQ_DBL(__real__(d[1]), 3.5, 1.0e-12, "zgttrf_ updates the trailing pivot real part");
        ASSERT_EQ_DBL(__imag__(d[1]), 0.0, 1.0e-12, "zgttrf_ updates the trailing pivot imaginary part");
    }

    TEST_CASE("Three by three pivoting stores second superdiagonal fill");
    {
        int n = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        double _Complex dl[2] = {4.0, 1.0};
        double _Complex d[3] = {1.0, 5.0, 7.0};
        double _Complex du[2] = {6.0, 8.0};
        double _Complex du2[1] = {-1.0};

        zgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "zgttrf_ factors a pivoted 3x3 system");
        ASSERT_EQ_INT(ipiv[0], 2, "zgttrf_ records the leading interchange");
        ASSERT_EQ_DBL(__real__(du2[0]), 6.0, 1.0e-12, "zgttrf_ stores fill in the second superdiagonal real part");
        ASSERT_EQ_DBL(__imag__(du2[0]), 0.0, 1.0e-12, "zgttrf_ stores fill in the second superdiagonal imaginary part");
        ASSERT_EQ_DBL(__real__(du[0]), 8.0, 1.0e-12, "zgttrf_ shifts the first superdiagonal real part");
        ASSERT_EQ_DBL(__imag__(du[0]), 0.0, 1.0e-12, "zgttrf_ shifts the first superdiagonal imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zgttrf_basic();
    print_test_summary("zgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
