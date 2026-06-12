#include "../test_common.h"
#include <blas_reference.h>

#define TRRFS_LABEL "dtrrfs"
#define TRRFS_SCALAR_TYPE double
#define TRRFS_CALL dtrrfs_
#define TRRFS_ZERO 0.0
#define TRRFS_ONE 1.0
#define TRRFS_TWO 2.0
#define TRRFS_FOUR 4.0
#define TRRFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "trrfs_real_test_template.h"

static void test_dtrrfs_refinement_cases(void) {
    TEST_CASE("dtrrfs: upper non-transposed refinement corrects the solution");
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
        double a[4] = {2.0, 0.0, 1.0, 4.0};
        double b[2] = {3.0, 4.0};
        double x[2] = {0.5, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dtrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtrrfs upper correction info");
        ASSERT_EQ_DBL(1.0, x[0], 1.0E-12, "dtrrfs upper x0");
        ASSERT_EQ_DBL(1.0, x[1], 1.0E-12, "dtrrfs upper x1");
        ASSERT_EQ_DBL(0.5, ferr[0], 1.0E-12, "dtrrfs upper ferr");
        ASSERT_EQ_DBL(0.2, berr[0], 1.0E-12, "dtrrfs upper berr");
    }

    TEST_CASE("dtrrfs: lower transposed refinement corrects the solution");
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
        double a[4] = {2.0, 3.0, 0.0, 4.0};
        double b[2] = {5.0, 4.0};
        double x[2] = {1.0, 0.5};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dtrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtrrfs lower trans correction info");
        ASSERT_EQ_DBL(1.0, x[0], 1.0E-12, "dtrrfs lower trans x0");
        ASSERT_EQ_DBL(1.0, x[1], 1.0E-12, "dtrrfs lower trans x1");
        ASSERT_EQ_DBL(0.5, ferr[0], 1.0E-12, "dtrrfs lower trans ferr");
        ASSERT_EQ_DBL(1.0 / 3.0, berr[0], 1.0E-12, "dtrrfs lower trans berr");
    }
}

int main(void) {
    TRRFS_RUN_REAL_TESTS();
    test_dtrrfs_refinement_cases();
    print_test_summary("dtrrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
