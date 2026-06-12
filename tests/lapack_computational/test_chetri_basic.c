#include "../test_common.h"
#include <blas_reference.h>

static void test_chetri_basic(void) {
    TEST_SUITE("chetri_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetri_(&uplo, &n, a, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(-1, info, "chetri rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetri_(&uplo, &n, a, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(-2, info, "chetri rejects negative n");

        n = 2;
        lda = 1;
        chetri_(&uplo, &n, a, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(-4, info, "chetri rejects too-small lda");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetri_(&uplo, &n, NULL, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(0, info, "chetri quick return info");
    }

    TEST_CASE("Singular factorization reports pivot failure");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetri_(&uplo, &n, a, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(1, info, "chetri singular factor info");
    }

    TEST_CASE("1x1 factored Hermitian matrix inverts correctly");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex fact_work[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex inv_work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrf_(&uplo, &n, a, &lda, ipiv, fact_work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetri 1x1 factorization info");
        chetri_(&uplo, &n, a, &lda, ipiv, inv_work, &info);
        ASSERT_EQ_INT(0, info, "chetri 1x1 inverse info");
        ASSERT_EQ_FLT(__real__ a[0], 0.25F, 1.0E-6F, "chetri 1x1 inverse value");
    }

    TEST_CASE("2x2 lower Hermitian matrix inverse matches expected values");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex fact_work[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex inv_work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        chetrf_(&uplo, &n, a, &lda, ipiv, fact_work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetri lower factorization info");
        chetri_(&uplo, &n, a, &lda, ipiv, inv_work, &info);
        ASSERT_EQ_INT(0, info, "chetri lower inverse info");
        ASSERT_EQ_FLT(__real__ a[0], 0.3125F, 1.0E-6F, "chetri lower inverse (0,0)");
        ASSERT_EQ_FLT(__real__ a[1], -0.125F, 1.0E-6F, "chetri lower inverse (1,0)");
        ASSERT_EQ_FLT(__real__ a[2], -0.125F, 1.0E-6F, "chetri lower inverse (0,1)");
        ASSERT_EQ_FLT(__real__ a[3], 0.25F, 1.0E-6F, "chetri lower inverse (1,1)");
    }

    TEST_CASE("2x2 upper Hermitian matrix inverse matches expected values");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex fact_work[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex inv_work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        chetrf_(&uplo, &n, a, &lda, ipiv, fact_work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetri upper factorization info");
        chetri_(&uplo, &n, a, &lda, ipiv, inv_work, &info);
        ASSERT_EQ_INT(0, info, "chetri upper inverse info");
        ASSERT_EQ_FLT(__real__ a[0], 0.3125F, 1.0E-6F, "chetri upper inverse (0,0)");
        ASSERT_EQ_FLT(__real__ a[1], -0.125F, 1.0E-6F, "chetri upper inverse (1,0)");
        ASSERT_EQ_FLT(__real__ a[2], -0.125F, 1.0E-6F, "chetri upper inverse (0,1)");
        ASSERT_EQ_FLT(__real__ a[3], 0.25F, 1.0E-6F, "chetri upper inverse (1,1)");
    }
}

int main(void) {
    srand(42);
    test_chetri_basic();
    print_test_summary("chetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
