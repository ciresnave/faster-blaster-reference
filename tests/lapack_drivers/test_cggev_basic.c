#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

typedef int integer;
typedef float real;

static float _Complex make_cggev_value(real real_part, real imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static real cggev_real(float _Complex value) {
    return __real__ value;
}

static real cggev_imag(float _Complex value) {
    return __imag__ value;
}

static void test_cggev_basic(void) {
    TEST_SUITE("cggev_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvl = 1;
        integer ldvr = 1;
        integer lwork = -1;
        integer info = -1;
        float _Complex a[1] = {make_cggev_value(2.0F, 0.0F)};
        float _Complex b[1] = {make_cggev_value(1.0F, 0.0F)};
        float _Complex alpha[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex vl[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex vr[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex work[1] = {make_cggev_value(0.0F, 0.0F)};
        real rwork[8] = {0.0F};

        cggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cggev_ workspace query succeeds");
        ASSERT_TRUE(cggev_real(work[0]) >= 1.0F, "cggev_ reports workspace");
        ASSERT_EQ_FLT(cggev_imag(work[0]), 0.0F, 1.0E-6F, "cggev_ keeps workspace imaginary part zero");
    }

    TEST_CASE("Invalid left eigenvector job is rejected");
    {
        char jobvl = 'X';
        char jobvr = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvl = 1;
        integer ldvr = 1;
        integer lwork = 8;
        integer info = -1;
        float _Complex a[1] = {make_cggev_value(2.0F, 0.0F)};
        float _Complex b[1] = {make_cggev_value(1.0F, 0.0F)};
        float _Complex alpha[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex vl[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex vr[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex work[8] = {make_cggev_value(0.0F, 0.0F)};
        real rwork[8] = {0.0F};

        cggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, -1, "cggev_ rejects invalid jobvl");
    }

    TEST_CASE("Invalid left eigenvector leading dimension is rejected");
    {
        char jobvl = 'V';
        char jobvr = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvl = 0;
        integer ldvr = 1;
        integer lwork = 8;
        integer info = -1;
        float _Complex a[1] = {make_cggev_value(2.0F, 0.0F)};
        float _Complex b[1] = {make_cggev_value(1.0F, 0.0F)};
        float _Complex alpha[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex vl[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex vr[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex work[8] = {make_cggev_value(0.0F, 0.0F)};
        real rwork[8] = {0.0F};

        cggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, -11, "cggev_ rejects invalid ldvl when left eigenvectors are requested");
    }

    TEST_CASE("1x1 generalized eigen fallback");
    {
        char jobvl = 'V';
        char jobvr = 'V';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvl = 1;
        integer ldvr = 1;
        integer lwork = 8;
        integer info = -1;
        float _Complex a[1] = {make_cggev_value(6.0F, 0.0F)};
        float _Complex b[1] = {make_cggev_value(2.0F, 0.0F)};
        float _Complex alpha[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex vl[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex vr[1] = {make_cggev_value(0.0F, 0.0F)};
        float _Complex work[8] = {make_cggev_value(0.0F, 0.0F)};
        real rwork[8] = {0.0F};

        cggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cggev_ 1x1 fallback succeeds");
        ASSERT_EQ_FLT(cggev_real(alpha[0]), 6.0F, 1.0E-5F, "cggev_ returns alpha real part");
        ASSERT_EQ_FLT(cggev_imag(alpha[0]), 0.0F, 1.0E-5F, "cggev_ returns alpha imaginary part");
        ASSERT_EQ_FLT(cggev_real(beta[0]), 2.0F, 1.0E-5F, "cggev_ returns beta real part");
        ASSERT_EQ_FLT(cggev_imag(beta[0]), 0.0F, 1.0E-5F, "cggev_ returns beta imaginary part");
        ASSERT_EQ_FLT(cggev_real(vl[0]), 1.0F, 1.0E-5F, "cggev_ returns left identity eigenvector real part");
        ASSERT_EQ_FLT(cggev_imag(vl[0]), 0.0F, 1.0E-5F, "cggev_ returns left identity eigenvector imaginary part");
        ASSERT_EQ_FLT(cggev_real(vr[0]), 1.0F, 1.0E-5F, "cggev_ returns right identity eigenvector real part");
        ASSERT_EQ_FLT(cggev_imag(vr[0]), 0.0F, 1.0E-5F, "cggev_ returns right identity eigenvector imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cggev_basic();
    print_test_summary("cggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
