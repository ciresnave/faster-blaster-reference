#include "../test_common.h"
#include <blas_reference.h>

static void test_chbtrf_basic(void) {
    TEST_SUITE("chbtrf_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = 0;
        float _Complex ab[1] = {4.0F};

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-1, info, "chbtrf rejects invalid uplo");
    }

    TEST_CASE("Negative n is rejected");
    {
        char uplo = 'U';
        int n = -1;
        int kd = 0;
        int ldab = 1;
        int info = 0;
        float _Complex ab[1] = {4.0F};

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-2, info, "chbtrf rejects negative n");
    }

    TEST_CASE("Negative kd is rejected");
    {
        char uplo = 'U';
        int n = 1;
        int kd = -1;
        int ldab = 1;
        int info = 0;
        float _Complex ab[1] = {4.0F};

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-3, info, "chbtrf rejects negative kd");
    }

    TEST_CASE("Too-small ldab is rejected");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 1;
        int info = 0;
        float _Complex ab[2] = {0.0F, 4.0F};

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-5, info, "chbtrf rejects too-small ldab");
    }

    TEST_CASE("Quick return leaves empty matrix alone");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        float _Complex ab[1] = {7.0F};

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "chbtrf quick return succeeds");
        ASSERT_EQ_FLT((float)__real__ ab[0], 7.0F, 1.0E-7F, "chbtrf quick return preserves storage");
    }

    TEST_CASE("Upper 2x2 Hermitian band factorization with padded ldab");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 3;
        int info = -1;
        float _Complex ab[6] = {
            0.0F, 4.0F, 0.0F, (0.5F + (0.5F * (_Complex_I))), 3.0F, 0.0F,
        };

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "chbtrf upper factorization succeeds");
        ASSERT_EQ_FLT((float)__real__ ab[1], 2.0F, 1.0E-6F, "chbtrf upper first diagonal");
        ASSERT_EQ_FLT((float)__real__ ab[3], 0.25F, 1.0E-6F, "chbtrf upper off-diagonal real part");
        ASSERT_EQ_FLT((float)__imag__ ab[3], 0.25F, 1.0E-6F, "chbtrf upper off-diagonal imaginary part");
        ASSERT_EQ_FLT((float)__real__ ab[4], 1.69558251F, 1.0E-5F, "chbtrf upper second diagonal");
    }

    TEST_CASE("Lower 2x2 Hermitian band factorization");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        float _Complex ab[4] = {
            4.0F,
            (0.5F - (0.5F * (_Complex_I))),
            3.0F,
            0.0F,
        };

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "chbtrf lower factorization succeeds");
        ASSERT_EQ_FLT((float)__real__ ab[0], 2.0F, 1.0E-6F, "chbtrf lower first diagonal");
        ASSERT_EQ_FLT((float)__real__ ab[1], 0.25F, 1.0E-6F, "chbtrf lower off-diagonal real part");
        ASSERT_EQ_FLT((float)__imag__ ab[1], -0.25F, 1.0E-6F, "chbtrf lower off-diagonal imaginary part");
        ASSERT_EQ_FLT((float)__real__ ab[2], 1.69558251F, 1.0E-5F, "chbtrf lower second diagonal");
    }

    TEST_CASE("Non-positive second leading minor reports failure");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        float _Complex ab[4] = {
            0.0F,
            1.0F,
            1.0F,
            1.0F,
        };

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(2, info, "chbtrf reports second leading minor failure");
    }
}

int main(void) {
    srand(42);
    test_chbtrf_basic();
    print_test_summary("chbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
