/* Test for cggsvd3_ */
/* Generalized SVD (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cggsvd3_(char* jobu, char* jobv, char* jobq, int* m, int* n, int* p, int* k, int* l, float _Complex* a, int* lda, float _Complex* b, int* ldb, float* alpha, float* beta, float _Complex* u, int* ldu, float _Complex* v, int* ldv, float _Complex* q, int* ldq, float _Complex* work, int* lwork, float* rwork, int* iwork, int* info);

static void test_cggsvd3_basic(void) {
    TEST_SUITE("cggsvd3_ basic");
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
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float alpha[1] = {0.0f};
    float beta[1] = {0.0f};
    float _Complex u[1] = {0.0f};
    int ldu = 1;
    float _Complex v[1] = {0.0f};
    int ldv = 1;
    float _Complex q[1] = {0.0f};
    int ldq = 1;
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    float rwork[1] = {0.0f};
    int iwork = 0;
    int info = 0;

        cggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work, &lwork, rwork, &iwork, &info);
        ASSERT_TRUE(info == 0, "cggsvd3_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cggsvd3_basic();
    print_test_summary("cggsvd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
