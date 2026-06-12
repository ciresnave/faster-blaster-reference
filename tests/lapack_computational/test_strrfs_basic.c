#include "../test_common.h"
#include <blas_reference.h>

#define TRRFS_LABEL "strrfs"
#define TRRFS_SCALAR_TYPE float
#define TRRFS_CALL strrfs_
#define TRRFS_ZERO 0.0F
#define TRRFS_ONE 1.0F
#define TRRFS_TWO 2.0F
#define TRRFS_FOUR 4.0F
#define TRRFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-7F, (label))

#include "trrfs_real_test_template.h"

static void test_strrfs_refinement_cases(void) {
    TEST_CASE("strrfs: upper non-transposed refinement corrects the solution");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float a[4] = {2.0F, 0.0F, 1.0F, 4.0F};
        float b[2] = {3.0F, 4.0F};
        float x[2] = {0.5F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        strrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "strrfs upper correction info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "strrfs upper x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "strrfs upper x1");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "strrfs upper ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "strrfs upper berr");
    }

    TEST_CASE("strrfs: lower transposed refinement corrects the solution");
    {
        char uplo = 'L';
        char trans = 'T';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float a[4] = {2.0F, 3.0F, 0.0F, 4.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {1.0F, 0.5F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        strrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "strrfs lower trans correction info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0E-6F, "strrfs lower trans x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0E-6F, "strrfs lower trans x1");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "strrfs lower trans ferr");
        ASSERT_EQ_FLT(1.0F / 3.0F, berr[0], 1.0E-6F, "strrfs lower trans berr");
    }
}

int main(void) {
    TRRFS_RUN_REAL_TESTS();
    test_strrfs_refinement_cases();
    print_test_summary("strrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
