/* Test for zggsvd3_ */
/* Generalized SVD (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zggsvd3_(char* jobu, char* jobv, char* jobq, int* m, int* n, int* p, int* k, int* l, double _Complex* a, int* lda, double _Complex* b, int* ldb, double* alpha, double* beta, double _Complex* u, int* ldu, double _Complex* v, int* ldv, double _Complex* q, int* ldq, double _Complex* work, int* lwork, double* rwork, int* iwork, int* info);

static void test_zggsvd3_basic(void) {
    TEST_SUITE("zggsvd3_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobu = 'N';
    char jobv = 'N';
    char jobq = 'N';
    int m = 1;
    int n = 1;
    int p = 1;
    int k = 0;
    int l = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double alpha[1] = {0.0};
    double beta[1] = {0.0};
    double _Complex u[1] = {0.0};
    int ldu = 1;
    double _Complex v[1] = {0.0};
    int ldv = 1;
    double _Complex q[1] = {0.0};
    int ldq = 1;
    double _Complex work[1] = {0.0};
    int lwork = 1;
    double rwork[1] = {0.0};
    int iwork = 0;
    int info = 0;

        zggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work, &lwork, rwork, &iwork, &info);
        ASSERT_TRUE(info == 0, "zggsvd3_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zggsvd3_basic();
    print_test_summary("zggsvd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
