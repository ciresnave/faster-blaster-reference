#include "../test_common.h"
#include <blas_reference.h>

static void test_zhbtrf_basic(void) {
    TEST_SUITE("zhbtrf_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = 0;
        double _Complex ab[1] = {4.0};

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-1, info, "zhbtrf rejects invalid uplo");
    }

    TEST_CASE("Negative n is rejected");
    {
        char uplo = 'U';
        int n = -1;
        int kd = 0;
        int ldab = 1;
        int info = 0;
        double _Complex ab[1] = {4.0};

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-2, info, "zhbtrf rejects negative n");
    }

    TEST_CASE("Negative kd is rejected");
    {
        char uplo = 'U';
        int n = 1;
        int kd = -1;
        int ldab = 1;
        int info = 0;
        double _Complex ab[1] = {4.0};

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-3, info, "zhbtrf rejects negative kd");
    }

    TEST_CASE("Too-small ldab is rejected");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 1;
        int info = 0;
        double _Complex ab[2] = {0.0, 4.0};

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-5, info, "zhbtrf rejects too-small ldab");
    }

    TEST_CASE("Quick return leaves empty matrix alone");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        double _Complex ab[1] = {7.0};

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "zhbtrf quick return succeeds");
        ASSERT_EQ_DBL((double)__real__ ab[0], 7.0, 1.0E-12, "zhbtrf quick return preserves storage");
    }

    TEST_CASE("Upper 2x2 Hermitian band factorization with padded ldab");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 3;
        int info = -1;
        double _Complex ab[6] = {
            0.0, 4.0, 0.0, (0.5 + (0.5 * (_Complex_I))), 3.0, 0.0,
        };

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "zhbtrf upper factorization succeeds");
        ASSERT_EQ_DBL((double)__real__ ab[1], 2.0, 1.0E-12, "zhbtrf upper first diagonal");
        ASSERT_EQ_DBL((double)__real__ ab[3], 0.25, 1.0E-12, "zhbtrf upper off-diagonal real part");
        ASSERT_EQ_DBL((double)__imag__ ab[3], 0.25, 1.0E-12, "zhbtrf upper off-diagonal imaginary part");
        ASSERT_EQ_DBL((double)__real__ ab[4], 1.695582495781317, 1.0E-12, "zhbtrf upper second diagonal");
    }

    TEST_CASE("Lower 2x2 Hermitian band factorization");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        double _Complex ab[4] = {
            4.0,
            (0.5 - (0.5 * (_Complex_I))),
            3.0,
            0.0,
        };

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "zhbtrf lower factorization succeeds");
        ASSERT_EQ_DBL((double)__real__ ab[0], 2.0, 1.0E-12, "zhbtrf lower first diagonal");
        ASSERT_EQ_DBL((double)__real__ ab[1], 0.25, 1.0E-12, "zhbtrf lower off-diagonal real part");
        ASSERT_EQ_DBL((double)__imag__ ab[1], -0.25, 1.0E-12, "zhbtrf lower off-diagonal imaginary part");
        ASSERT_EQ_DBL((double)__real__ ab[2], 1.695582495781317, 1.0E-12, "zhbtrf lower second diagonal");
    }

    TEST_CASE("Non-positive second leading minor reports failure");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        double _Complex ab[4] = {
            0.0,
            1.0,
            1.0,
            1.0,
        };

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(2, info, "zhbtrf reports second leading minor failure");
    }
}

int main(void) {
    srand(42);
    test_zhbtrf_basic();
    print_test_summary("zhbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
