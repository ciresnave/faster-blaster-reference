#include "../test_common.h"
#include <blas_reference.h>

static void test_zhetri_basic(void) {
    TEST_SUITE("zhetri_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetri_(&uplo, &n, a, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(-1, info, "zhetri rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetri_(&uplo, &n, a, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(-2, info, "zhetri rejects negative n");

        n = 2;
        lda = 1;
        zhetri_(&uplo, &n, a, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(-4, info, "zhetri rejects too-small lda");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetri_(&uplo, &n, NULL, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(0, info, "zhetri quick return info");
    }

    TEST_CASE("Singular factorization reports pivot failure");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetri_(&uplo, &n, a, &lda, ipiv, work, &info);
        ASSERT_EQ_INT(1, info, "zhetri singular factor info");
    }

    TEST_CASE("1x1 factored Hermitian matrix inverts correctly");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex fact_work[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex inv_work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, fact_work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetri 1x1 factorization info");
        zhetri_(&uplo, &n, a, &lda, ipiv, inv_work, &info);
        ASSERT_EQ_INT(0, info, "zhetri 1x1 inverse info");
        ASSERT_EQ_DBL(__real__ a[0], 0.25, 1.0E-12, "zhetri 1x1 inverse value");
    }

    TEST_CASE("2x2 lower Hermitian matrix inverse matches expected values");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex fact_work[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex inv_work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, fact_work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetri lower factorization info");
        zhetri_(&uplo, &n, a, &lda, ipiv, inv_work, &info);
        ASSERT_EQ_INT(0, info, "zhetri lower inverse info");
        ASSERT_EQ_DBL(__real__ a[0], 0.3125, 1.0E-12, "zhetri lower inverse (0,0)");
        ASSERT_EQ_DBL(__real__ a[1], -0.125, 1.0E-12, "zhetri lower inverse (1,0)");
        ASSERT_EQ_DBL(__real__ a[2], -0.125, 1.0E-12, "zhetri lower inverse (0,1)");
        ASSERT_EQ_DBL(__real__ a[3], 0.25, 1.0E-12, "zhetri lower inverse (1,1)");
    }

    TEST_CASE("2x2 upper Hermitian matrix inverse matches expected values");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex fact_work[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex inv_work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, fact_work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetri upper factorization info");
        zhetri_(&uplo, &n, a, &lda, ipiv, inv_work, &info);
        ASSERT_EQ_INT(0, info, "zhetri upper inverse info");
        ASSERT_EQ_DBL(__real__ a[0], 0.3125, 1.0E-12, "zhetri upper inverse (0,0)");
        ASSERT_EQ_DBL(__real__ a[1], -0.125, 1.0E-12, "zhetri upper inverse (1,0)");
        ASSERT_EQ_DBL(__real__ a[2], -0.125, 1.0E-12, "zhetri upper inverse (0,1)");
        ASSERT_EQ_DBL(__real__ a[3], 0.25, 1.0E-12, "zhetri upper inverse (1,1)");
    }
}

int main(void) {
    srand(42);
    test_zhetri_basic();
    print_test_summary("zhetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
