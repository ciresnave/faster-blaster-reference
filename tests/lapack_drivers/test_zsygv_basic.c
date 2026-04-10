#include "../test_common.h"

extern void zsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                   int *info);

static double _Complex make_zf(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zsygv_basic(void) {
    TEST_SUITE("zsygv_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'X';
        int n = 1;
        double _Complex a[1] = {make_zf(12.0, 0.0)};
        int lda = 1;
        double _Complex b[1] = {make_zf(4.0, 0.0)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[2] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -3, "zsygv invalid uplo");
    }

    TEST_CASE("Type 1 upper 1x1 returns expected eigenvalue");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {make_zf(12.0, 0.0)};
        int lda = 1;
        double _Complex b[1] = {make_zf(4.0, 0.0)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[2] = {0.0};
        int info = -1;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zsygv type1 info");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "zsygv type1 eigenvalue");
    }

    TEST_CASE("Type 3 lower 1x1 returns expected eigenvalue");
    {
        int itype = 3;
        char jobz = 'N';
        char uplo = 'L';
        int n = 1;
        double _Complex a[1] = {make_zf(2.0, 0.0)};
        int lda = 1;
        double _Complex b[1] = {make_zf(5.0, 0.0)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[2] = {0.0};
        int info = -1;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zsygv type3 info");
        ASSERT_EQ_DBL(w[0], 10.0, 1.0E-12, "zsygv type3 eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_zsygv_basic();
    print_test_summary("zsygv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
