/* Test for dgesdd_ */
/* Divide-and-conquer SVD (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dgesdd_(char* jobz, int* m, int* n, double* a, int* lda, double* s, double* u, int* ldu, double* vt, int* ldvt, double* work, int* lwork, int* iwork, int* info);

static void test_dgesdd_basic(void) {
    TEST_SUITE("dgesdd_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobz = 'N';
    int m = 1;
    int n = 1;
    double a[1] = {0.0};
    int lda = 1;
    double s[1] = {0.0};
    double u[1] = {0.0};
    int ldu = 1;
    double vt[1] = {0.0};
    int ldvt = 0;
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int info = 0;

        dgesdd_(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &iwork, &info);
        ASSERT_TRUE(info == 0, "dgesdd_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dgesdd_basic();
    print_test_summary("dgesdd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
