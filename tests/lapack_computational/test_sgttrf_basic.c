/* Deterministic tests for sgttrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sgttrf_basic(void) {
    TEST_SUITE("sgttrf_ basic");

    TEST_CASE("Negative n is rejected");
    {
        int n = -1;
        int info = 0;
        int ipiv[1] = {0};
        float dl[1] = {0.0F};
        float d[1] = {1.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};

        sgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, -1, "sgttrf_ rejects negative n");
    }

    TEST_CASE("N equals zero quick return");
    {
        int n = 0;
        int info = -1;
        int ipiv[1] = {7};
        float dl[1] = {2.0F};
        float d[1] = {3.0F};
        float du[1] = {4.0F};
        float du2[1] = {5.0F};

        sgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "sgttrf_ quick return succeeds");
        ASSERT_EQ_INT(ipiv[0], 7, "sgttrf_ quick return preserves ipiv storage");
    }

    TEST_CASE("Zero pivot reports first singular index");
    {
        int n = 1;
        int info = -1;
        int ipiv[1] = {0};
        float dl[1] = {0.0F};
        float d[1] = {0.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};

        sgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 1, "sgttrf_ reports zero leading pivot");
        ASSERT_EQ_INT(ipiv[0], 1, "sgttrf_ initializes the first pivot index");
    }

    TEST_CASE("Two by two pivoting swaps first row and scales subdiagonal");
    {
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float dl[1] = {4.0F};
        float d[2] = {1.0F, 5.0F};
        float du[1] = {6.0F};
        float du2[1] = {-1.0F};

        sgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "sgttrf_ factors a pivoted 2x2 system");
        ASSERT_EQ_INT(ipiv[0], 2, "sgttrf_ records the row interchange");
        ASSERT_EQ_INT(ipiv[1], 2, "sgttrf_ leaves the second pivot unchanged");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-6F, "sgttrf_ swaps the first diagonal entry");
        ASSERT_EQ_FLT(dl[0], 0.25F, 1.0e-6F, "sgttrf_ stores the scaled multiplier");
        ASSERT_EQ_FLT(d[1], 3.5F, 1.0e-6F, "sgttrf_ updates the trailing pivot");
    }

    TEST_CASE("Three by three pivoting stores second superdiagonal fill");
    {
        int n = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        float dl[2] = {4.0F, 1.0F};
        float d[3] = {1.0F, 5.0F, 7.0F};
        float du[2] = {6.0F, 8.0F};
        float du2[1] = {-1.0F};

        sgttrf_(&n, dl, d, du, du2, ipiv, &info);

        ASSERT_EQ_INT(info, 0, "sgttrf_ factors a pivoted 3x3 system");
        ASSERT_EQ_INT(ipiv[0], 2, "sgttrf_ records the leading interchange");
        ASSERT_EQ_FLT(du2[0], 6.0F, 1.0e-6F, "sgttrf_ stores fill in the second superdiagonal");
        ASSERT_EQ_FLT(du[0], 8.0F, 1.0e-6F, "sgttrf_ shifts the first superdiagonal entry");
    }
}

int main(void) {
    srand(42);
    test_sgttrf_basic();
    print_test_summary("sgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
