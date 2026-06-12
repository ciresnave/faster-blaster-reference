#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

typedef int integer;
typedef int logical;
typedef float real;

static float _Complex make_cggevx_value(real real_part, real imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static real cggevx_real(float _Complex value) {
    return __real__ value;
}

static real cggevx_imag(float _Complex value) {
    return __imag__ value;
}

static void test_cggevx_basic(void) {
    TEST_SUITE("cggevx_ basic");

    TEST_CASE("Workspace query");
    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvl = 1;
        integer ldvr = 1;
        integer ilo = 0;
        integer ihi = 0;
        integer lwork = -1;
        integer info = -1;
        float _Complex a[1] = {make_cggevx_value(2.0F, 0.0F)};
        float _Complex b[1] = {make_cggevx_value(1.0F, 0.0F)};
        float _Complex alpha[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex vl[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex vr[1] = {make_cggevx_value(0.0F, 0.0F)};
        real lscale[1] = {0.0F};
        real rscale[1] = {0.0F};
        real abnrm = 0.0F;
        real bbnrm = 0.0F;
        real rconde[1] = {0.0F};
        real rcondv[1] = {0.0F};
        float _Complex work[1] = {make_cggevx_value(0.0F, 0.0F)};
        real rwork[8] = {0.0F};
        integer iwork[1] = {0};
        logical bwork[1] = {0};

        cggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi,
                lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, rwork, iwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cggevx_ workspace query succeeds");
        ASSERT_TRUE(cggevx_real(work[0]) >= 1.0F, "cggevx_ reports workspace");
        ASSERT_EQ_FLT(cggevx_imag(work[0]), 0.0F, 1.0E-6F, "cggevx_ workspace query keeps imaginary part zero");
    }

    TEST_CASE("Invalid sense is rejected");
    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'X';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvl = 1;
        integer ldvr = 1;
        integer ilo = 0;
        integer ihi = 0;
        integer lwork = 8;
        integer info = -1;
        float _Complex a[1] = {make_cggevx_value(2.0F, 0.0F)};
        float _Complex b[1] = {make_cggevx_value(1.0F, 0.0F)};
        float _Complex alpha[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex vl[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex vr[1] = {make_cggevx_value(0.0F, 0.0F)};
        real lscale[1] = {0.0F};
        real rscale[1] = {0.0F};
        real abnrm = 0.0F;
        real bbnrm = 0.0F;
        real rconde[1] = {0.0F};
        real rcondv[1] = {0.0F};
        float _Complex work[8] = {make_cggevx_value(0.0F, 0.0F)};
        real rwork[8] = {0.0F};
        integer iwork[1] = {0};
        logical bwork[1] = {0};

        cggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi,
                lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, rwork, iwork, bwork, &info);

        ASSERT_EQ_INT(info, -4, "cggevx_ rejects invalid sense");
    }

    TEST_CASE("1x1 generalized eigen fallback");
    {
        char balanc = 'N';
        char jobvl = 'V';
        char jobvr = 'V';
        char sense = 'B';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvl = 1;
        integer ldvr = 1;
        integer ilo = 0;
        integer ihi = 0;
        integer lwork = 8;
        integer info = -1;
        float _Complex a[1] = {make_cggevx_value(6.0F, 0.0F)};
        float _Complex b[1] = {make_cggevx_value(2.0F, 0.0F)};
        float _Complex alpha[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex vl[1] = {make_cggevx_value(0.0F, 0.0F)};
        float _Complex vr[1] = {make_cggevx_value(0.0F, 0.0F)};
        real lscale[1] = {0.0F};
        real rscale[1] = {0.0F};
        real abnrm = 0.0F;
        real bbnrm = 0.0F;
        real rconde[1] = {0.0F};
        real rcondv[1] = {0.0F};
        float _Complex work[8] = {make_cggevx_value(0.0F, 0.0F)};
        real rwork[8] = {0.0F};
        integer iwork[1] = {0};
        logical bwork[1] = {0};

        cggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi,
                lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, rwork, iwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cggevx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(ilo, 1, "cggevx_ sets ilo");
        ASSERT_EQ_INT(ihi, 1, "cggevx_ sets ihi");
        ASSERT_EQ_FLT(cggevx_real(alpha[0]), 6.0F, 1.0E-5F, "cggevx_ returns alpha real part");
        ASSERT_EQ_FLT(cggevx_imag(alpha[0]), 0.0F, 1.0E-5F, "cggevx_ returns alpha imaginary part");
        ASSERT_EQ_FLT(cggevx_real(beta[0]), 2.0F, 1.0E-5F, "cggevx_ returns beta real part");
        ASSERT_EQ_FLT(cggevx_imag(beta[0]), 0.0F, 1.0E-5F, "cggevx_ returns beta imaginary part");
        ASSERT_EQ_FLT(cggevx_real(vl[0]), 1.0F, 1.0E-5F, "cggevx_ returns left eigenvector real part");
        ASSERT_EQ_FLT(cggevx_imag(vl[0]), 0.0F, 1.0E-5F, "cggevx_ returns left eigenvector imaginary part");
        ASSERT_EQ_FLT(cggevx_real(vr[0]), 1.0F, 1.0E-5F, "cggevx_ returns right eigenvector real part");
        ASSERT_EQ_FLT(cggevx_imag(vr[0]), 0.0F, 1.0E-5F, "cggevx_ returns right eigenvector imaginary part");
        ASSERT_EQ_FLT(lscale[0], 1.0F, 1.0E-5F, "cggevx_ sets left scale");
        ASSERT_EQ_FLT(rscale[0], 1.0F, 1.0E-5F, "cggevx_ sets right scale");
        ASSERT_EQ_FLT(abnrm, 6.0F, 1.0E-5F, "cggevx_ reports A norm");
        ASSERT_EQ_FLT(bbnrm, 2.0F, 1.0E-5F, "cggevx_ reports B norm");
        ASSERT_TRUE(rconde[0] > 0.0F, "cggevx_ sets reciprocal condition estimate");
        ASSERT_TRUE(rcondv[0] > 0.0F, "cggevx_ sets eigenvector condition estimate");
    }
}

int main(void) {
    srand(42);
    test_cggevx_basic();
    print_test_summary("cggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
