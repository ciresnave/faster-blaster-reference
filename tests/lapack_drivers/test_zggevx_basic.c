#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

typedef int integer;
typedef int logical;
typedef double doublereal;

static double _Complex make_zggevx_value(doublereal real_part, doublereal imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static doublereal zggevx_real(double _Complex value) {
    return __real__ value;
}

static doublereal zggevx_imag(double _Complex value) {
    return __imag__ value;
}

static void test_zggevx_basic(void) {
    TEST_SUITE("zggevx_ basic");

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
        double _Complex a[1] = {make_zggevx_value(2.0, 0.0)};
        double _Complex b[1] = {make_zggevx_value(1.0, 0.0)};
        double _Complex alpha[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex beta[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex vl[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex vr[1] = {make_zggevx_value(0.0, 0.0)};
        doublereal lscale[1] = {0.0};
        doublereal rscale[1] = {0.0};
        doublereal abnrm = 0.0;
        doublereal bbnrm = 0.0;
        doublereal rconde[1] = {0.0};
        doublereal rcondv[1] = {0.0};
        double _Complex work[1] = {make_zggevx_value(0.0, 0.0)};
        doublereal rwork[8] = {0.0};
        integer iwork[1] = {0};
        logical bwork[1] = {0};

        zggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi,
                lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, rwork, iwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zggevx_ workspace query succeeds");
        ASSERT_TRUE(zggevx_real(work[0]) >= 1.0, "zggevx_ reports workspace");
        ASSERT_EQ_DBL(zggevx_imag(work[0]), 0.0, 1.0E-12, "zggevx_ workspace query keeps imaginary part zero");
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
        double _Complex a[1] = {make_zggevx_value(2.0, 0.0)};
        double _Complex b[1] = {make_zggevx_value(1.0, 0.0)};
        double _Complex alpha[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex beta[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex vl[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex vr[1] = {make_zggevx_value(0.0, 0.0)};
        doublereal lscale[1] = {0.0};
        doublereal rscale[1] = {0.0};
        doublereal abnrm = 0.0;
        doublereal bbnrm = 0.0;
        doublereal rconde[1] = {0.0};
        doublereal rcondv[1] = {0.0};
        double _Complex work[8] = {make_zggevx_value(0.0, 0.0)};
        doublereal rwork[8] = {0.0};
        integer iwork[1] = {0};
        logical bwork[1] = {0};

        zggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi,
                lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, rwork, iwork, bwork, &info);

        ASSERT_EQ_INT(info, -4, "zggevx_ rejects invalid sense");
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
        double _Complex a[1] = {make_zggevx_value(6.0, 0.0)};
        double _Complex b[1] = {make_zggevx_value(2.0, 0.0)};
        double _Complex alpha[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex beta[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex vl[1] = {make_zggevx_value(0.0, 0.0)};
        double _Complex vr[1] = {make_zggevx_value(0.0, 0.0)};
        doublereal lscale[1] = {0.0};
        doublereal rscale[1] = {0.0};
        doublereal abnrm = 0.0;
        doublereal bbnrm = 0.0;
        doublereal rconde[1] = {0.0};
        doublereal rcondv[1] = {0.0};
        double _Complex work[8] = {make_zggevx_value(0.0, 0.0)};
        doublereal rwork[8] = {0.0};
        integer iwork[1] = {0};
        logical bwork[1] = {0};

        zggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi,
                lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, rwork, iwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zggevx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(ilo, 1, "zggevx_ sets ilo");
        ASSERT_EQ_INT(ihi, 1, "zggevx_ sets ihi");
        ASSERT_EQ_DBL(zggevx_real(alpha[0]), 6.0, 1.0E-12, "zggevx_ returns alpha real part");
        ASSERT_EQ_DBL(zggevx_imag(alpha[0]), 0.0, 1.0E-12, "zggevx_ returns alpha imaginary part");
        ASSERT_EQ_DBL(zggevx_real(beta[0]), 2.0, 1.0E-12, "zggevx_ returns beta real part");
        ASSERT_EQ_DBL(zggevx_imag(beta[0]), 0.0, 1.0E-12, "zggevx_ returns beta imaginary part");
        ASSERT_EQ_DBL(zggevx_real(vl[0]), 1.0, 1.0E-12, "zggevx_ returns left eigenvector real part");
        ASSERT_EQ_DBL(zggevx_imag(vl[0]), 0.0, 1.0E-12, "zggevx_ returns left eigenvector imaginary part");
        ASSERT_EQ_DBL(zggevx_real(vr[0]), 1.0, 1.0E-12, "zggevx_ returns right eigenvector real part");
        ASSERT_EQ_DBL(zggevx_imag(vr[0]), 0.0, 1.0E-12, "zggevx_ returns right eigenvector imaginary part");
        ASSERT_EQ_DBL(lscale[0], 1.0, 1.0E-12, "zggevx_ sets left scale");
        ASSERT_EQ_DBL(rscale[0], 1.0, 1.0E-12, "zggevx_ sets right scale");
        ASSERT_EQ_DBL(abnrm, 6.0, 1.0E-12, "zggevx_ reports A norm");
        ASSERT_EQ_DBL(bbnrm, 2.0, 1.0E-12, "zggevx_ reports B norm");
        ASSERT_TRUE(rconde[0] > 0.0, "zggevx_ sets reciprocal condition estimate");
        ASSERT_TRUE(rcondv[0] > 0.0, "zggevx_ sets eigenvector condition estimate");
    }
}

int main(void) {
    srand(42);
    test_zggevx_basic();
    print_test_summary("zggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
