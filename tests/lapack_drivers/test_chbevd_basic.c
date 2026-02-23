/* Test for chbevd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chbevd_(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static void test_chbevd_basic(void) {
    TEST_SUITE("chbevd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    int kd = 0;
    float _Complex ab[1] = {0.0f};
    int ldab = 0;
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
        chbevd_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, rwork, &lrwork, &iwork, &liwork, &info);
    ASSERT_TRUE(info == 0, "chbevd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chbevd_basic();
    print_test_summary("chbevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
