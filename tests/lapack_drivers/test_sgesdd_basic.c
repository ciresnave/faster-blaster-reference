/* Test for sgesdd_ */
/* Divide-and-conquer SVD (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void sgesdd_(char* jobz, int* m, int* n, float* a, int* lda, float* s, float* u, int* ldu, float* vt, int* ldvt, float* work, int* lwork, int* iwork, int* info);

static void test_sgesdd_basic(void) {
    TEST_SUITE("sgesdd_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobz = 'N';
    int m = 1;
    int n = 1;
    float a[1] = {0.0f};
    int lda = 1;
    float s[1] = {0.0f};
    float u[1] = {0.0f};
    int ldu = 1;
    float vt[1] = {0.0f};
    int ldvt = 0;
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int info = 0;

        sgesdd_(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &iwork, &info);
        ASSERT_TRUE(info == 0, "sgesdd_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_sgesdd_basic();
    print_test_summary("sgesdd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
