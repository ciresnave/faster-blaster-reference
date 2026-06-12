#include "../test_common.h"
#include <blas_reference.h>

#define TBRFS_LABEL "stbrfs"
#define TBRFS_SCALAR_TYPE float
#define TBRFS_CALL stbrfs_
#define TBRFS_ZERO 0.0F
#define TBRFS_TWO 2.0F
#define TBRFS_FOUR 4.0F
#define TBRFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "tbrfs_real_test_template.h"

static void test_stbrfs_refinement_cases(void) {
    TEST_CASE("stbrfs: upper non-transposed band refinement corrects the solution");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float ab[4] = {0.0F, 2.0F, 1.0F, 4.0F};
        float b[2] = {4.0F, 8.0F};
        float x[2] = {0.5F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        stbrfs_(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "stbrfs upper correction info");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-6F, "stbrfs upper x0");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0E-6F, "stbrfs upper x1");
        ASSERT_EQ_FLT(ferr[0], 0.5F, 1.0E-6F, "stbrfs upper ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 3.0F, 1.0E-6F, "stbrfs upper berr");
    }
}

int main(void) {
    TBRFS_RUN_REAL_TESTS();
    test_stbrfs_refinement_cases();
    print_test_summary("stbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
