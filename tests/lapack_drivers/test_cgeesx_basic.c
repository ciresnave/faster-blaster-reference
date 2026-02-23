/* Test for cgeesx_ */
/* Complex Schur factorization with condition (single) */
#include "../test_common.h"
#include <stdio.h>

extern void cgeesx_(char* jobvs, char* sort, void* select, char* sense, int* n, float _Complex* a, int* lda, int* sdim, float _Complex* w, float _Complex* vs, int* ldvs, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* bwork, int* info);

static void test_cgeesx_basic(void) {
    TEST_SUITE("cgeesx_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobvs = 'N';
    char sort = 'N';
    void *select = NULL;
    char sense = 'N';
    int n = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    int sdim = 0;
    float _Complex w[1] = {0.0f};
    float _Complex vs[1] = {0.0f};
    int ldvs = 0;
    float rconde[1] = {0.0f};
    float rcondv[1] = {0.0f};
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    float rwork[1] = {0.0f};
    int bwork = 0;
    int info = 0;

        cgeesx_(&jobvs, &sort, select, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork, &bwork, &info);
        ASSERT_TRUE(info == 0, "cgeesx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cgeesx_basic();
    print_test_summary("cgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
