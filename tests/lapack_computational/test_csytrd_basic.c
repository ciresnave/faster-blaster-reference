#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_csytrd_basic(void) {
    TEST_SUITE("csytrd_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {make_complex_float(5.0F, 0.0F)};
        float _Complex d[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex e[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex tau[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "csytrd rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[4] = {make_complex_float(5.0F, 0.0F), make_complex_float(0.0F, 0.0F),
                               make_complex_float(0.0F, 0.0F), make_complex_float(6.0F, 0.0F)};
        float _Complex d[2] = {make_complex_float(0.0F, 0.0F), make_complex_float(0.0F, 0.0F)};
        float _Complex e[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex tau[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex work[2] = {make_complex_float(0.0F, 0.0F), make_complex_float(0.0F, 0.0F)};

        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "csytrd rejects negative n");

        n = 2;
        lda = 1;
        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "csytrd rejects too-small lda");
    }

    TEST_CASE("Insufficient work is rejected and query reports recommendation");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int lwork = -1;
        int info = 0;
        float _Complex a[9] = {0};
        float _Complex d[3] = {0};
        float _Complex e[2] = {0};
        float _Complex tau[2] = {0};
        float _Complex work[3] = {0};

        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrd workspace query info");
        ASSERT_EQ_FLT(crealf(work[0]), 96.0F, 1.0E-5F, "csytrd workspace query size");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 0.0F, "csytrd workspace query imag");

        lwork = 2;
        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-9, info, "csytrd rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrd_(&uplo, &n, NULL, &lda, NULL, NULL, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrd quick return info");
    }

    TEST_CASE("1x1 returns the diagonal entry");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {make_complex_float(5.0F, 0.25F)};
        float _Complex d[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex e[1] = {make_complex_float(-1.0F, 0.0F)};
        float _Complex tau[1] = {make_complex_float(-1.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrd 1x1 info");
        ASSERT_EQ_FLT(crealf(d[0]), 5.0F, 1.0E-6F, "csytrd 1x1 diagonal real");
        ASSERT_EQ_FLT(cimagf(d[0]), 0.25F, 1.0E-6F, "csytrd 1x1 diagonal imag");
    }

    TEST_CASE("2x2 upper symmetric matrix reduces to matching tridiagonal data");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        float _Complex a[4] = {make_complex_float(4.0F, 0.0F), make_complex_float(0.0F, 0.0F),
                               make_complex_float(1.5F, 0.25F), make_complex_float(3.0F, 0.0F)};
        float _Complex d[2] = {make_complex_float(0.0F, 0.0F), make_complex_float(0.0F, 0.0F)};
        float _Complex e[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex tau[1] = {make_complex_float(9.0F, 0.0F)};
        float _Complex work[2] = {make_complex_float(0.0F, 0.0F), make_complex_float(0.0F, 0.0F)};

        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrd upper 2x2 info");
        ASSERT_EQ_FLT(crealf(d[0]), 4.0F, 1.0E-6F, "csytrd upper d0 real");
        ASSERT_EQ_FLT(crealf(d[1]), 3.0F, 1.0E-6F, "csytrd upper d1 real");
        ASSERT_EQ_FLT(crealf(e[0]), 1.5F, 1.0E-6F, "csytrd upper e0 real");
        ASSERT_EQ_FLT(cimagf(e[0]), 0.25F, 1.0E-6F, "csytrd upper e0 imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0E-6F, "csytrd upper tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0E-6F, "csytrd upper tau imag");
    }

    TEST_CASE("2x2 lower symmetric matrix reduces to matching tridiagonal data");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        float _Complex a[4] = {make_complex_float(4.0F, 0.0F), make_complex_float(1.5F, 0.25F),
                               make_complex_float(0.0F, 0.0F), make_complex_float(3.0F, 0.0F)};
        float _Complex d[2] = {make_complex_float(0.0F, 0.0F), make_complex_float(0.0F, 0.0F)};
        float _Complex e[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex tau[1] = {make_complex_float(9.0F, 0.0F)};
        float _Complex work[2] = {make_complex_float(0.0F, 0.0F), make_complex_float(0.0F, 0.0F)};

        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrd lower 2x2 info");
        ASSERT_EQ_FLT(crealf(d[0]), 4.0F, 1.0E-6F, "csytrd lower d0 real");
        ASSERT_EQ_FLT(crealf(d[1]), 3.0F, 1.0E-6F, "csytrd lower d1 real");
        ASSERT_EQ_FLT(crealf(e[0]), 1.5F, 1.0E-6F, "csytrd lower e0 real");
        ASSERT_EQ_FLT(cimagf(e[0]), 0.25F, 1.0E-6F, "csytrd lower e0 imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0E-6F, "csytrd lower tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0E-6F, "csytrd lower tau imag");
    }

    TEST_CASE("3x3 upper reduction uses the far off-diagonal entry");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        float _Complex a[9] = {
            make_complex_float(4.0F, 0.0F), make_complex_float(0.0F, 0.0F), make_complex_float(0.0F, 0.0F),
            make_complex_float(0.0F, 0.0F), make_complex_float(3.0F, 0.0F), make_complex_float(0.0F, 0.0F),
            make_complex_float(2.0F, 0.0F), make_complex_float(0.0F, 0.0F), make_complex_float(6.0F, 0.0F)};
        float _Complex d[3] = {0};
        float _Complex e[2] = {0};
        float _Complex tau[2] = {0};
        float _Complex work[3] = {0};

        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrd upper 3x3 info");
        ASSERT_EQ_FLT(crealf(d[0]), 3.0F, 1.0E-6F, "csytrd upper 3x3 d0 real");
        ASSERT_EQ_FLT(crealf(d[1]), 4.0F, 1.0E-6F, "csytrd upper 3x3 d1 real");
        ASSERT_EQ_FLT(crealf(d[2]), 6.0F, 1.0E-6F, "csytrd upper 3x3 d2 real");
        ASSERT_EQ_FLT(crealf(e[0]), 0.0F, 1.0E-6F, "csytrd upper 3x3 e0 real");
        ASSERT_EQ_FLT(crealf(e[1]), 2.0F, 1.0E-6F, "csytrd upper 3x3 e1 real");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0E-6F, "csytrd upper 3x3 tau0 real");
        ASSERT_EQ_FLT(crealf(tau[1]), 1.0F, 1.0E-6F, "csytrd upper 3x3 tau1 real");
    }

    TEST_CASE("3x3 lower reduction uses the far off-diagonal entry");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        float _Complex a[9] = {
            make_complex_float(4.0F, 0.0F), make_complex_float(0.0F, 0.0F), make_complex_float(2.0F, 0.0F),
            make_complex_float(0.0F, 0.0F), make_complex_float(3.0F, 0.0F), make_complex_float(0.0F, 0.0F),
            make_complex_float(0.0F, 0.0F), make_complex_float(0.0F, 0.0F), make_complex_float(6.0F, 0.0F)};
        float _Complex d[3] = {0};
        float _Complex e[2] = {0};
        float _Complex tau[2] = {0};
        float _Complex work[3] = {0};

        csytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrd lower 3x3 info");
        ASSERT_EQ_FLT(crealf(d[0]), 4.0F, 1.0E-6F, "csytrd lower 3x3 d0 real");
        ASSERT_EQ_FLT(crealf(d[1]), 6.0F, 1.0E-6F, "csytrd lower 3x3 d1 real");
        ASSERT_EQ_FLT(crealf(d[2]), 3.0F, 1.0E-6F, "csytrd lower 3x3 d2 real");
        ASSERT_EQ_FLT(crealf(e[0]), 2.0F, 1.0E-6F, "csytrd lower 3x3 e0 real");
        ASSERT_EQ_FLT(crealf(e[1]), 0.0F, 1.0E-6F, "csytrd lower 3x3 e1 real");
        ASSERT_EQ_FLT(crealf(tau[0]), 1.0F, 1.0E-6F, "csytrd lower 3x3 tau0 real");
        ASSERT_EQ_FLT(crealf(tau[1]), 0.0F, 1.0E-6F, "csytrd lower 3x3 tau1 real");
    }
}

int main(void) {
    srand(42);
    test_csytrd_basic();
    print_test_summary("csytrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
