#include "../test_common.h"
#include <blas_reference.h>

static void test_zhetrf_basic(void) {
    TEST_SUITE("zhetrf_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "zhetrf rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "zhetrf rejects negative n");

        n = 2;
        lda = 1;
        zhetrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "zhetrf rejects too-small lda");
    }

    TEST_CASE("Workspace query and insufficient work handling");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = 0;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrf workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 2.0, 1.0E-12, "zhetrf workspace query size");

        lwork = 0;
        zhetrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-7, info, "zhetrf rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, NULL, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrf quick return info");
    }

    TEST_CASE("Singular diagonal reports pivot failure");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(1, info, "zhetrf singular diagonal info");
    }

    TEST_CASE("2x2 lower Hermitian SPD matrix factors into LDLH form");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrf lower factor info");
        ASSERT_EQ_INT(1, ipiv[0], "zhetrf lower pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "zhetrf lower pivot 1");
        ASSERT_EQ_DBL(__real__ a[1], 0.5, 1.0E-12, "zhetrf lower multiplier");
        ASSERT_EQ_DBL(__imag__ a[1], 0.0, 1.0E-12, "zhetrf lower multiplier imag");
        ASSERT_EQ_DBL(__real__ a[3], 4.0, 1.0E-12, "zhetrf lower trailing diagonal");
    }

    TEST_CASE("2x2 upper Hermitian SPD matrix factors into UDUH form");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrf upper factor info");
        ASSERT_EQ_INT(1, ipiv[0], "zhetrf upper pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "zhetrf upper pivot 1");
        ASSERT_EQ_DBL(__real__ a[2], 0.5, 1.0E-12, "zhetrf upper multiplier");
        ASSERT_EQ_DBL(__imag__ a[2], 0.0, 1.0E-12, "zhetrf upper multiplier imag");
        ASSERT_EQ_DBL(__real__ a[3], 4.0, 1.0E-12, "zhetrf upper trailing diagonal");
    }
}

int main(void) {
    srand(42);
    test_zhetrf_basic();
    print_test_summary("zhetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
