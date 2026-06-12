/* Deterministic tests for cgttrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cgttrf_basic(void) {
    TEST_SUITE("cgttrf_ basic");

    TEST_CASE("Negative n is rejected");
    {
        int n = -1;
        int info = 0;
        int ipiv[1] = {0};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {1.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};

        cgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, -1, "cgttrf_ rejects negative n");
    }

    TEST_CASE("N equals zero quick return");
    {
        int n = 0;
        int info = -1;
        int ipiv[1] = {7};
        float _Complex dl[1] = {2.0F};
        float _Complex d[1] = {3.0F};
        float _Complex du[1] = {4.0F};
        float _Complex du2[1] = {5.0F};

        cgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "cgttrf_ quick return succeeds");
        ASSERT_EQ_INT(ipiv[0], 7, "cgttrf_ quick return preserves ipiv storage");
    }

    TEST_CASE("Zero pivot reports first singular index");
    {
        int n = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {0.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};

        cgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 1, "cgttrf_ reports zero leading pivot");
        ASSERT_EQ_INT(ipiv[0], 1, "cgttrf_ initializes the first pivot index");
    }

    TEST_CASE("Two by two pivoting swaps first row and scales subdiagonal");
    {
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex dl[1] = {4.0F};
        float _Complex d[2] = {1.0F, 5.0F};
        float _Complex du[1] = {6.0F};
        float _Complex du2[1] = {-1.0F};

        cgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "cgttrf_ factors a pivoted 2x2 system");
        ASSERT_EQ_INT(ipiv[0], 2, "cgttrf_ records the row interchange");
        ASSERT_EQ_INT(ipiv[1], 2, "cgttrf_ leaves the second pivot unchanged");
        ASSERT_EQ_FLT(__real__(d[0]), 4.0F, 1.0e-6F, "cgttrf_ swaps the first diagonal entry real part");
        ASSERT_EQ_FLT(__imag__(d[0]), 0.0F, 1.0e-6F, "cgttrf_ swaps the first diagonal entry imaginary part");
        ASSERT_EQ_FLT(__real__(dl[0]), 0.25F, 1.0e-6F, "cgttrf_ stores the scaled multiplier real part");
        ASSERT_EQ_FLT(__imag__(dl[0]), 0.0F, 1.0e-6F, "cgttrf_ stores the scaled multiplier imaginary part");
        ASSERT_EQ_FLT(__real__(d[1]), 3.5F, 1.0e-6F, "cgttrf_ updates the trailing pivot real part");
        ASSERT_EQ_FLT(__imag__(d[1]), 0.0F, 1.0e-6F, "cgttrf_ updates the trailing pivot imaginary part");
    }

    TEST_CASE("Three by three pivoting stores second superdiagonal fill");
    {
        int n = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        float _Complex dl[2] = {4.0F, 1.0F};
        float _Complex d[3] = {1.0F, 5.0F, 7.0F};
        float _Complex du[2] = {6.0F, 8.0F};
        float _Complex du2[1] = {-1.0F};

        cgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "cgttrf_ factors a pivoted 3x3 system");
        ASSERT_EQ_INT(ipiv[0], 2, "cgttrf_ records the leading interchange");
        ASSERT_EQ_FLT(__real__(du2[0]), 6.0F, 1.0e-6F, "cgttrf_ stores fill in the second superdiagonal real part");
        ASSERT_EQ_FLT(__imag__(du2[0]), 0.0F, 1.0e-6F,
                      "cgttrf_ stores fill in the second superdiagonal imaginary part");
        ASSERT_EQ_FLT(__real__(du[0]), 8.0F, 1.0e-6F, "cgttrf_ shifts the first superdiagonal real part");
        ASSERT_EQ_FLT(__imag__(du[0]), 0.0F, 1.0e-6F, "cgttrf_ shifts the first superdiagonal imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cgttrf_basic();
    print_test_summary("cgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
