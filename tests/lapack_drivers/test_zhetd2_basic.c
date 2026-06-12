#include "../test_common.h"
#include <blas_reference.h>

extern void zhetd2_(char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau,
                    int *info);

static void test_zhetd2_basic(void) {
    TEST_SUITE("zhetd2_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {5.0 + (0.0 * _Complex_I)};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {0.0 + (0.0 * _Complex_I)};

        zhetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(-1, info, "zhetd2 rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {5.0 + (0.0 * _Complex_I)};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {0.0 + (0.0 * _Complex_I)};

        zhetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(-2, info, "zhetd2 rejects negative n");

        n = 2;
        lda = 1;
        zhetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(-4, info, "zhetd2 rejects too-small lda");
    }

    TEST_CASE("n=0 quick return leaves outputs untouched");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double d[1] = {7.0};
        double e[1] = {8.0};
        double _Complex tau[1] = {9.0 + (0.0 * _Complex_I)};

        zhetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(0, info, "zhetd2 quick return info");
        ASSERT_EQ_DBL(d[0], 7.0, 0.0, "zhetd2 quick return d");
        ASSERT_EQ_DBL(e[0], 8.0, 0.0, "zhetd2 quick return e");
        ASSERT_EQ_DBL(__real__ tau[0], 9.0, 0.0, "zhetd2 quick return tau real");
        ASSERT_EQ_DBL(__imag__ tau[0], 0.0, 0.0, "zhetd2 quick return tau imag");
    }

    TEST_CASE("1x1 returns the diagonal entry");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        double _Complex a[1] = {5.0 + (0.0 * _Complex_I)};
        double d[1] = {0.0};
        double e[1] = {-1.0};
        double _Complex tau[1] = {-1.0 + (0.0 * _Complex_I)};

        zhetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(0, info, "zhetd2 1x1 info");
        ASSERT_EQ_DBL(d[0], 5.0, 1.0E-12, "zhetd2 1x1 diagonal");
    }

    TEST_CASE("2x2 upper Hermitian matrix reduces to matching tridiagonal data");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int info = -1;
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.5 + (0.0 * _Complex_I),
                                3.0 + (0.0 * _Complex_I)};
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {9.0 + (0.0 * _Complex_I)};

        zhetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(0, info, "zhetd2 upper 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0E-12, "zhetd2 upper d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zhetd2 upper d1");
        ASSERT_EQ_DBL(e[0], 1.5, 1.0E-12, "zhetd2 upper e0");
        ASSERT_EQ_DBL(__real__ tau[0], 0.0, 1.0E-12, "zhetd2 upper tau real");
        ASSERT_EQ_DBL(__imag__ tau[0], 0.0, 1.0E-12, "zhetd2 upper tau imag");
    }

    TEST_CASE("2x2 lower Hermitian matrix reduces to matching tridiagonal data");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        double _Complex a[4] = {4.0 + (0.0 * _Complex_I), 1.5 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                3.0 + (0.0 * _Complex_I)};
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {9.0 + (0.0 * _Complex_I)};

        zhetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(0, info, "zhetd2 lower 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0E-12, "zhetd2 lower d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zhetd2 lower d1");
        ASSERT_EQ_DBL(e[0], 1.5, 1.0E-12, "zhetd2 lower e0");
        ASSERT_EQ_DBL(__real__ tau[0], 0.0, 1.0E-12, "zhetd2 lower tau real");
        ASSERT_EQ_DBL(__imag__ tau[0], 0.0, 1.0E-12, "zhetd2 lower tau imag");
    }
}

int main(void) {
    srand(42);
    test_zhetd2_basic();
    print_test_summary("zhetd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}