#include "../test_common.h"
#include <blas_reference.h>

static void test_chetrf_rook_basic(void) {
    TEST_SUITE("chetrf_rook_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, "chetrf_rook rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "chetrf_rook rejects negative n");

        n = 2;
        lda = 1;
        chetrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "chetrf_rook rejects too-small lda");
    }

    TEST_CASE("Workspace query and insufficient work handling");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = 0;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetrf_rook workspace query info");
        ASSERT_EQ_FLT(__real__ work[0], 2.0F, 1.0E-6F, "chetrf_rook workspace query size");

        lwork = 0;
        chetrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-7, info, "chetrf_rook rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrf_rook_(&uplo, &n, NULL, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetrf_rook quick return info");
    }

    TEST_CASE("Singular diagonal reports pivot failure");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(1, info, "chetrf_rook singular diagonal info");
    }

    TEST_CASE("2x2 lower Hermitian SPD matrix factors into LDLH form");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "chetrf_rook lower factor info");
        ASSERT_EQ_INT(1, ipiv[0], "chetrf_rook lower pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "chetrf_rook lower pivot 1");
        ASSERT_EQ_FLT(__real__ a[1], 0.5F, 1.0E-6F, "chetrf_rook lower multiplier");
        ASSERT_EQ_FLT(__real__ a[3], 4.0F, 1.0E-6F, "chetrf_rook lower trailing diagonal");
    }

    TEST_CASE("2x2 upper Hermitian SPD matrix factors into UDUH form");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "chetrf_rook upper factor info");
        ASSERT_EQ_INT(1, ipiv[0], "chetrf_rook upper pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "chetrf_rook upper pivot 1");
        ASSERT_EQ_FLT(__real__ a[2], 0.5F, 1.0E-6F, "chetrf_rook upper multiplier");
        ASSERT_EQ_FLT(__real__ a[3], 4.0F, 1.0E-6F, "chetrf_rook upper trailing diagonal");
    }
}

int main(void) {
    srand(42);
    test_chetrf_rook_basic();
    print_test_summary("chetrf_rook_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
