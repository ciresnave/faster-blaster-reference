/* Deterministic tests for dgttrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dgttrf_basic(void) {
    TEST_SUITE("dgttrf_ basic");

    TEST_CASE("Negative n is rejected");
    {
        int n = -1;
        int info = 0;
        int ipiv[1] = {0};
        double dl[1] = {0.0};
        double d[1] = {1.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};

        dgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, -1, "dgttrf_ rejects negative n");
    }

    TEST_CASE("N equals zero quick return");
    {
        int n = 0;
        int info = -1;
        int ipiv[1] = {7};
        double dl[1] = {2.0};
        double d[1] = {3.0};
        double du[1] = {4.0};
        double du2[1] = {5.0};

        dgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "dgttrf_ quick return succeeds");
        ASSERT_EQ_INT(ipiv[0], 7, "dgttrf_ quick return preserves ipiv storage");
    }

    TEST_CASE("Zero pivot reports first singular index");
    {
        int n = 1;
        int info = -1;
        int ipiv[1] = {0};
        double dl[1] = {0.0};
        double d[1] = {0.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};

        dgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 1, "dgttrf_ reports zero leading pivot");
        ASSERT_EQ_INT(ipiv[0], 1, "dgttrf_ initializes the first pivot index");
    }

    TEST_CASE("Two by two pivoting swaps first row and scales subdiagonal");
    {
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double dl[1] = {4.0};
        double d[2] = {1.0, 5.0};
        double du[1] = {6.0};
        double du2[1] = {-1.0};

        dgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "dgttrf_ factors a pivoted 2x2 system");
        ASSERT_EQ_INT(ipiv[0], 2, "dgttrf_ records the row interchange");
        ASSERT_EQ_INT(ipiv[1], 2, "dgttrf_ leaves the second pivot unchanged");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "dgttrf_ swaps the first diagonal entry");
        ASSERT_EQ_DBL(dl[0], 0.25, 1.0e-12, "dgttrf_ stores the scaled multiplier");
        ASSERT_EQ_DBL(d[1], 3.5, 1.0e-12, "dgttrf_ updates the trailing pivot");
    }

    TEST_CASE("Three by three pivoting stores second superdiagonal fill");
    {
        int n = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        double dl[2] = {4.0, 1.0};
        double d[3] = {1.0, 5.0, 7.0};
        double du[2] = {6.0, 8.0};
        double du2[1] = {-1.0};

        dgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "dgttrf_ factors a pivoted 3x3 system");
        ASSERT_EQ_INT(ipiv[0], 2, "dgttrf_ records the leading interchange");
        ASSERT_EQ_DBL(du2[0], 6.0, 1.0e-12, "dgttrf_ stores fill in the second superdiagonal");
        ASSERT_EQ_DBL(du[0], 8.0, 1.0e-12, "dgttrf_ shifts the first superdiagonal entry");
    }
}

int main(void) {
    srand(42);
    test_dgttrf_basic();
    print_test_summary("dgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
