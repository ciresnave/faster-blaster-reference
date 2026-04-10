#include "../test_common.h"

extern void zsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info);

static void test_zsygvd_basic(void) {
    TEST_SUITE("zsygvd_ basic");

    TEST_CASE("Type 1 upper 1x1 returns expected eigenvalue");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {12.0 + (0.0 * _Complex_I)};
        int lda = 1;
        double _Complex b[1] = {4.0 + (0.0 * _Complex_I)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[4] = {0.0};
        int lrwork = 4;
        int iwork[4] = {0};
        int liwork = 4;
        int info = -1;

        zsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zsygvd info");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "zsygvd eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_zsygvd_basic();
    print_test_summary("zsygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
