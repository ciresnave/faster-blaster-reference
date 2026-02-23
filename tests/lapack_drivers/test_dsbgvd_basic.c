/* Test for dsbgvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_dsbgvd_basic(void) {
    TEST_SUITE("dsbgvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char uplo = 'N';
    int n = 0;
    int ka = 0;
    int kb = 0;
    double ab[1] = {0.0};
    int ldab = 0;
    double bb[1] = {0.0};
    int ldbb = 0;
    double w[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int liwork = 0;
    int info = 0;
        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, &iwork, &liwork, &info);
    ASSERT_TRUE(info == 0, "dsbgvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsbgvd_basic();
    print_test_summary("dsbgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
