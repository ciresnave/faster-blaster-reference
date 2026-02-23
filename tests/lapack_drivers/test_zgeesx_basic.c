/* Test for zgeesx_ */
/* Complex Schur factorization with condition (double) */
#include "../test_common.h"
#include <stdio.h>

extern void zgeesx_(char* jobvs, char* sort, void* select, char* sense, int* n, double _Complex* a, int* lda, int* sdim, double _Complex* w, double _Complex* vs, int* ldvs, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* bwork, int* info);

static void test_zgeesx_basic(void) {
    TEST_SUITE("zgeesx_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobvs = 'N';
    char sort = 'N';
    void *select = NULL;
    char sense = 'N';
    int n = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    int sdim = 0;
    double _Complex w[1] = {0.0};
    double _Complex vs[1] = {0.0};
    int ldvs = 0;
    double rconde[1] = {0.0};
    double rcondv[1] = {0.0};
    double _Complex work[1] = {0.0};
    int lwork = 1;
    double rwork[1] = {0.0};
    int bwork = 0;
    int info = 0;

        zgeesx_(&jobvs, &sort, select, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork, &bwork, &info);
        ASSERT_TRUE(info == 0, "zgeesx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zgeesx_basic();
    print_test_summary("zgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
