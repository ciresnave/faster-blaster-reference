/* Deterministic tests for csytrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_csytrf_basic(void) {
    TEST_SUITE("csytrf_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        float _Complex a[1] = {make_complex_float(4.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "csytrf rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        float _Complex a[1] = {make_complex_float(4.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "csytrf rejects negative n");

        n = 2;
        lda = 1;
        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "csytrf rejects too-small lda");
    }

    TEST_CASE("Workspace query and insufficient work handling");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = 0;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {make_complex_float(4.0F, 0.0F), make_complex_float(0.0F, 0.0F),
                               make_complex_float(2.0F, 0.0F), make_complex_float(5.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrf workspace query info");
        ASSERT_EQ_FLT(crealf(work[0]), 2.0F, 1.0E-6F, "csytrf workspace query size");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 0.0F, "csytrf workspace query imag");

        lwork = 0;
        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-7, info, "csytrf rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrf quick return info");
    }

    TEST_CASE("Singular diagonal reports pivot failure");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(1, info, "csytrf singular diagonal info");
    }

    TEST_CASE("2x2 lower symmetric matrix factors into LDLT form");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {make_complex_float(4.0F, 0.0F), make_complex_float(2.0F, 0.0F),
                               make_complex_float(0.0F, 0.0F), make_complex_float(5.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrf lower factor info");
        ASSERT_EQ_INT(1, ipiv[0], "csytrf lower pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "csytrf lower pivot 1");
        ASSERT_EQ_FLT(crealf(a[1]), 0.5F, 1.0E-6F, "csytrf lower multiplier real");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 1.0E-6F, "csytrf lower multiplier imag");
        ASSERT_EQ_FLT(crealf(a[3]), 4.0F, 1.0E-6F, "csytrf lower trailing diagonal real");
        ASSERT_EQ_FLT(cimagf(a[3]), 0.0F, 1.0E-6F, "csytrf lower trailing diagonal imag");
    }

    TEST_CASE("2x2 upper symmetric matrix factors into UDTU form");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {make_complex_float(4.0F, 0.0F), make_complex_float(0.0F, 0.0F),
                               make_complex_float(2.0F, 0.0F), make_complex_float(5.0F, 0.0F)};
        float _Complex work[1] = {make_complex_float(0.0F, 0.0F)};

        csytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrf upper factor info");
        ASSERT_EQ_INT(1, ipiv[0], "csytrf upper pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "csytrf upper pivot 1");
        ASSERT_EQ_FLT(crealf(a[0]), 3.2F, 1.0E-6F, "csytrf upper leading diagonal real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0E-6F, "csytrf upper leading diagonal imag");
        ASSERT_EQ_FLT(crealf(a[2]), 0.4F, 1.0E-6F, "csytrf upper multiplier real");
        ASSERT_EQ_FLT(cimagf(a[2]), 0.0F, 1.0E-6F, "csytrf upper multiplier imag");
        ASSERT_EQ_FLT(crealf(a[3]), 5.0F, 1.0E-6F, "csytrf upper pivot diagonal real");
        ASSERT_EQ_FLT(cimagf(a[3]), 0.0F, 1.0E-6F, "csytrf upper pivot diagonal imag");
    }
}

int main(void) {
    srand(42);
    test_csytrf_basic();
    print_test_summary("csytrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
