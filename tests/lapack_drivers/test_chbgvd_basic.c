/* Test for chbgvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb, int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static void test_chbgvd_basic(void) {
    TEST_SUITE("chbgvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    int ka = 0;
    int kb = 0;
    float _Complex ab[1] = {0.0f};
    int ldab = 0;
    float _Complex bb[1] = {0.0f};
    int ldbb = 0;
    float w[1] = {0.0f};
    float _Complex z[1] = {0.0f};
    int ldz = 1;
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    float rwork[1] = {0.0f};
    int lrwork = 0;
    int iwork = 0;
    int liwork = 0;
    int info = 0;
        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, &iwork, &liwork, &info);
    ASSERT_TRUE(info == 0, "chbgvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chbgvd_basic();
    print_test_summary("chbgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
