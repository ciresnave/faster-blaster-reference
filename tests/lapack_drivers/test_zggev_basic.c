#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

typedef int integer;
typedef double doublereal;

static double _Complex make_zggev_value(doublereal real_part, doublereal imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static doublereal zggev_real(double _Complex value) {
    return __real__ value;
}

static doublereal zggev_imag(double _Complex value) {
    return __imag__ value;
}

static void test_zggev_basic(void) {
    TEST_SUITE("zggev_ basic");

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
        double _Complex a[1] = {make_zggev_value(2.0, 0.0)};
        double _Complex b[1] = {make_zggev_value(1.0, 0.0)};
        double _Complex alpha[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex beta[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex vl[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex vr[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex work[1] = {make_zggev_value(0.0, 0.0)};
        doublereal rwork[8] = {0.0};

        zggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zggev_ workspace query succeeds");
        ASSERT_TRUE(zggev_real(work[0]) >= 1.0, "zggev_ reports workspace");
        ASSERT_EQ_DBL(zggev_imag(work[0]), 0.0, 1.0E-12, "zggev_ keeps workspace imaginary part zero");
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
        double _Complex a[1] = {make_zggev_value(2.0, 0.0)};
        double _Complex b[1] = {make_zggev_value(1.0, 0.0)};
        double _Complex alpha[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex beta[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex vl[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex vr[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex work[8] = {make_zggev_value(0.0, 0.0)};
        doublereal rwork[8] = {0.0};

        zggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, -1, "zggev_ rejects invalid jobvl");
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
        double _Complex a[1] = {make_zggev_value(2.0, 0.0)};
        double _Complex b[1] = {make_zggev_value(1.0, 0.0)};
        double _Complex alpha[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex beta[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex vl[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex vr[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex work[8] = {make_zggev_value(0.0, 0.0)};
        doublereal rwork[8] = {0.0};

        zggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, -11, "zggev_ rejects invalid ldvl when left eigenvectors are requested");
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
        double _Complex a[1] = {make_zggev_value(6.0, 0.0)};
        double _Complex b[1] = {make_zggev_value(2.0, 0.0)};
        double _Complex alpha[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex beta[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex vl[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex vr[1] = {make_zggev_value(0.0, 0.0)};
        double _Complex work[8] = {make_zggev_value(0.0, 0.0)};
        doublereal rwork[8] = {0.0};

        zggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zggev_ 1x1 fallback succeeds");
        ASSERT_EQ_DBL(zggev_real(alpha[0]), 6.0, 1.0E-12, "zggev_ returns alpha real part");
        ASSERT_EQ_DBL(zggev_imag(alpha[0]), 0.0, 1.0E-12, "zggev_ returns alpha imaginary part");
        ASSERT_EQ_DBL(zggev_real(beta[0]), 2.0, 1.0E-12, "zggev_ returns beta real part");
        ASSERT_EQ_DBL(zggev_imag(beta[0]), 0.0, 1.0E-12, "zggev_ returns beta imaginary part");
        ASSERT_EQ_DBL(zggev_real(vl[0]), 1.0, 1.0E-12, "zggev_ returns left identity eigenvector real part");
        ASSERT_EQ_DBL(zggev_imag(vl[0]), 0.0, 1.0E-12, "zggev_ returns left identity eigenvector imaginary part");
        ASSERT_EQ_DBL(zggev_real(vr[0]), 1.0, 1.0E-12, "zggev_ returns right identity eigenvector real part");
        ASSERT_EQ_DBL(zggev_imag(vr[0]), 0.0, 1.0E-12, "zggev_ returns right identity eigenvector imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zggev_basic();
    print_test_summary("zggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
