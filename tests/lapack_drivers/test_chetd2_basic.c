#include "../test_common.h"
#include <blas_reference.h>

extern void chetd2_(char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau,
                    int *info);

static void test_chetd2_basic(void) {
    TEST_SUITE("chetd2_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {5.0F + (0.0F * _Complex_I)};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};

        chetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(-1, info, "chetd2 rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {5.0F + (0.0F * _Complex_I)};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};

        chetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(-2, info, "chetd2 rejects negative n");

        n = 2;
        lda = 1;
        chetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(-4, info, "chetd2 rejects too-small lda");
    }

    TEST_CASE("n=0 quick return leaves outputs untouched");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float d[1] = {7.0F};
        float e[1] = {8.0F};
        float _Complex tau[1] = {9.0F + (0.0F * _Complex_I)};

        chetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(0, info, "chetd2 quick return info");
        ASSERT_EQ_FLT(d[0], 7.0F, 0.0F, "chetd2 quick return d");
        ASSERT_EQ_FLT(e[0], 8.0F, 0.0F, "chetd2 quick return e");
        ASSERT_EQ_FLT(__real__ tau[0], 9.0F, 0.0F, "chetd2 quick return tau real");
        ASSERT_EQ_FLT(__imag__ tau[0], 0.0F, 0.0F, "chetd2 quick return tau imag");
    }

    TEST_CASE("1x1 returns the diagonal entry");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        float _Complex a[1] = {5.0F + (0.0F * _Complex_I)};
        float d[1] = {0.0F};
        float e[1] = {-1.0F};
        float _Complex tau[1] = {-1.0F + (0.0F * _Complex_I)};

        chetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(0, info, "chetd2 1x1 info");
        ASSERT_EQ_FLT(d[0], 5.0F, 1.0E-6F, "chetd2 1x1 diagonal");
    }

    TEST_CASE("2x2 upper Hermitian matrix reduces to matching tridiagonal data");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int info = -1;
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.5F + (0.0F * _Complex_I),
                               3.0F + (0.0F * _Complex_I)};
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {9.0F + (0.0F * _Complex_I)};

        chetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(0, info, "chetd2 upper 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0E-6F, "chetd2 upper d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "chetd2 upper d1");
        ASSERT_EQ_FLT(e[0], 1.5F, 1.0E-6F, "chetd2 upper e0");
        ASSERT_EQ_FLT(__real__ tau[0], 0.0F, 1.0E-6F, "chetd2 upper tau real");
        ASSERT_EQ_FLT(__imag__ tau[0], 0.0F, 1.0E-6F, "chetd2 upper tau imag");
    }

    TEST_CASE("2x2 lower Hermitian matrix reduces to matching tridiagonal data");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 1.5F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               3.0F + (0.0F * _Complex_I)};
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {9.0F + (0.0F * _Complex_I)};

        chetd2_(&uplo, &n, a, &lda, d, e, tau, &info);
        ASSERT_EQ_INT(0, info, "chetd2 lower 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0E-6F, "chetd2 lower d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "chetd2 lower d1");
        ASSERT_EQ_FLT(e[0], 1.5F, 1.0E-6F, "chetd2 lower e0");
        ASSERT_EQ_FLT(__real__ tau[0], 0.0F, 1.0E-6F, "chetd2 lower tau real");
        ASSERT_EQ_FLT(__imag__ tau[0], 0.0F, 1.0E-6F, "chetd2 lower tau imag");
    }
}

int main(void) {
    srand(42);
    test_chetd2_basic();
    print_test_summary("chetd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}