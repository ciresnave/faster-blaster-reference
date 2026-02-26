
/* Test for sgeev_ - single precision non-symmetric eigenvalue */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>


extern void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl, int *ldvl,
                   float *vr, int *ldvr, float *work, int *lwork, int *info);

static void test_sgeev_basic(void) {
    TEST_SUITE("sgeev_ basic");
    TEST_CASE("Eigenvalues of 2x2 symmetric matrix [[2,1],[1,2]]");
    {
        char jobvl = 'N', jobvr = 'N';
        int n = 2, lda = 2, ldvl = 1, ldvr = 1, lwork = 20, info = 0;
        float a[] = {2.0f, 1.0f, 1.0f, 2.0f};
        float wr[2], wi[2];
        float vl[1], vr[1], work[20];

        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "sgeev_ info==0");
        float ev_sum = wr[0] + wr[1];
        float ev_prod = wr[0] * wr[1];
        ASSERT_TRUE(fabsf(ev_sum - 4.0f) < 1e-4f, "sgeev_ eigenvalue sum == 4");
        ASSERT_TRUE(fabsf(ev_prod - 3.0f) < 1e-4f, "sgeev_ eigenvalue product == 3");
    }
}

int main(void) {
    srand(42);
    test_sgeev_basic();
    print_test_summary("sgeev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

