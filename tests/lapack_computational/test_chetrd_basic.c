#include "../test_common.h"
#include <blas_reference.h>

static void test_chetrd_basic(void) {
    TEST_SUITE("chetrd_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {5.0F + (0.0F * _Complex_I)};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "chetrd rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {5.0F + (0.0F * _Complex_I)};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "chetrd rejects negative n");

        n = 2;
        lda = 1;
        chetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "chetrd rejects too-small lda");
    }

    TEST_CASE("Insufficient work is rejected and query reports recommendation");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int lwork = -1;
        int info = 0;
        float _Complex a[9] = {0};
        float d[3] = {0.0F, 0.0F, 0.0F};
        float e[2] = {0.0F, 0.0F};
        float _Complex tau[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex work[3] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        chetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetrd workspace query info");
        ASSERT_EQ_FLT(__real__ work[0], 96.0F, 1.0E-5F, "chetrd workspace query size");

        lwork = 2;
        chetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-9, info, "chetrd rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrd_(&uplo, &n, NULL, &lda, NULL, NULL, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetrd quick return info");
    }

    TEST_CASE("1x1 returns the diagonal entry");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {5.0F + (0.0F * _Complex_I)};
        float d[1] = {0.0F};
        float e[1] = {-1.0F};
        float _Complex tau[1] = {-1.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        chetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetrd 1x1 info");
        ASSERT_EQ_FLT(d[0], 5.0F, 1.0E-6F, "chetrd 1x1 diagonal");
    }

    TEST_CASE("2x2 upper Hermitian matrix reduces to matching tridiagonal data");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.5F + (0.0F * _Complex_I),
                               3.0F + (0.0F * _Complex_I)};
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {9.0F + (0.0F * _Complex_I)};
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        chetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetrd upper 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0E-6F, "chetrd upper d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "chetrd upper d1");
        ASSERT_EQ_FLT(e[0], 1.5F, 1.0E-6F, "chetrd upper e0");
        ASSERT_EQ_FLT(__real__ tau[0], 0.0F, 1.0E-6F, "chetrd upper tau real");
        ASSERT_EQ_FLT(__imag__ tau[0], 0.0F, 1.0E-6F, "chetrd upper tau imag");
    }

    TEST_CASE("2x2 lower Hermitian matrix reduces to matching tridiagonal data");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 1.5F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               3.0F + (0.0F * _Complex_I)};
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {9.0F + (0.0F * _Complex_I)};
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        chetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chetrd lower 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0E-6F, "chetrd lower d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "chetrd lower d1");
        ASSERT_EQ_FLT(e[0], 1.5F, 1.0E-6F, "chetrd lower e0");
        ASSERT_EQ_FLT(__real__ tau[0], 0.0F, 1.0E-6F, "chetrd lower tau real");
        ASSERT_EQ_FLT(__imag__ tau[0], 0.0F, 1.0E-6F, "chetrd lower tau imag");
    }
}

int main(void) {
    srand(42);
    test_chetrd_basic();
    print_test_summary("chetrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
