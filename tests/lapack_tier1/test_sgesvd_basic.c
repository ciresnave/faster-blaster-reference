
/* Test for sgesvd_ - single precision SVD */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>


extern void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu,
                    float *vt, int *ldvt, float *work, int *lwork, int *info);

static void test_sgesvd_basic(void) {
    TEST_SUITE("sgesvd_ basic");
    TEST_CASE("SVD of 2x2 diagonal matrix");
    {
        char jobu = 'N', jobvt = 'N';
        int m = 2, n = 2, lda = 2, ldu = 1, ldvt = 1, lwork = 20, info = 0;
        float a[] = {3.0f, 0.0f, 0.0f, 1.0f};
        float s[2], u[1], vt[1], work[20];

        sgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "sgesvd_ info==0");
        ASSERT_TRUE(fabsf(s[0] - 3.0f) < 1e-5f, "sgesvd_ s[0]==3");
        ASSERT_TRUE(fabsf(s[1] - 1.0f) < 1e-5f, "sgesvd_ s[1]==1");
    }
}

int main(void) {
    srand(42);
    test_sgesvd_basic();
    print_test_summary("sgesvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

