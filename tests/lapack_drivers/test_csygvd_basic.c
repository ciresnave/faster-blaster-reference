#include "../test_common.h"

extern void csygvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);

static void test_csygvd_basic(void) {
    TEST_SUITE("csygvd_ basic");

    TEST_CASE("Type 1 upper 1x1 returns expected eigenvalue");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {12.0F + (0.0F * _Complex_I)};
        int lda = 1;
        float _Complex b[1] = {4.0F + (0.0F * _Complex_I)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[4] = {0.0F};
        int lrwork = 4;
        int iwork[4] = {0};
        int liwork = 4;
        int info = -1;

        csygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "csygvd info");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-5F, "csygvd eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_csygvd_basic();
    print_test_summary("csygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
