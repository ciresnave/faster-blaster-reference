#include "../test_common.h"
#include <blas_reference.h>

static void test_zhetrd_basic(void) {
    TEST_SUITE("zhetrd_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {5.0 + (0.0 * _Complex_I)};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "zhetrd rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {5.0 + (0.0 * _Complex_I)};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "zhetrd rejects negative n");

        n = 2;
        lda = 1;
        zhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "zhetrd rejects too-small lda");
    }

    TEST_CASE("Insufficient work is rejected and query reports recommendation");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int lwork = -1;
        int info = 0;
        double _Complex a[9] = {0};
        double d[3] = {0.0, 0.0, 0.0};
        double e[2] = {0.0, 0.0};
        double _Complex tau[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex work[3] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrd workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 96.0, 1.0E-12, "zhetrd workspace query size");

        lwork = 2;
        zhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-9, info, "zhetrd rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrd_(&uplo, &n, NULL, &lda, NULL, NULL, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrd quick return info");
    }

    TEST_CASE("1x1 returns the diagonal entry");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {5.0 + (0.0 * _Complex_I)};
        double d[1] = {0.0};
        double e[1] = {-1.0};
        double _Complex tau[1] = {-1.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrd 1x1 info");
        ASSERT_EQ_DBL(d[0], 5.0, 1.0E-12, "zhetrd 1x1 diagonal");
    }

    TEST_CASE("2x2 upper Hermitian matrix reduces to matching tridiagonal data");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.5 + (0.0 * _Complex_I),
                                3.0 + (0.0 * _Complex_I)};
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrd upper 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0E-12, "zhetrd upper d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zhetrd upper d1");
        ASSERT_EQ_DBL(e[0], 1.5, 1.0E-12, "zhetrd upper e0");
        ASSERT_EQ_DBL(__real__ tau[0], 0.0, 1.0E-12, "zhetrd upper tau real");
        ASSERT_EQ_DBL(__imag__ tau[0], 0.0, 1.0E-12, "zhetrd upper tau imag");
    }

    TEST_CASE("2x2 lower Hermitian matrix reduces to matching tridiagonal data");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 1.5 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                3.0 + (0.0 * _Complex_I)};
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhetrd lower 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0E-12, "zhetrd lower d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zhetrd lower d1");
        ASSERT_EQ_DBL(e[0], 1.5, 1.0E-12, "zhetrd lower e0");
        ASSERT_EQ_DBL(__real__ tau[0], 0.0, 1.0E-12, "zhetrd lower tau real");
        ASSERT_EQ_DBL(__imag__ tau[0], 0.0, 1.0E-12, "zhetrd lower tau imag");
    }
}

int main(void) {
    srand(42);
    test_zhetrd_basic();
    print_test_summary("zhetrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
