#include "../test_common.h"
#include <blas_reference.h>

#define TBRFS_LABEL "dtbrfs"
#define TBRFS_SCALAR_TYPE double
#define TBRFS_CALL dtbrfs_
#define TBRFS_ZERO 0.0
#define TBRFS_TWO 2.0
#define TBRFS_FOUR 4.0
#define TBRFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tbrfs_real_test_template.h"

static void test_dtbrfs_refinement_cases(void) {
    TEST_CASE("dtbrfs: upper non-transposed band refinement corrects the solution");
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
        double ab[4] = {0.0, 2.0, 1.0, 4.0};
        double b[2] = {4.0, 8.0};
        double x[2] = {0.5, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dtbrfs_(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dtbrfs upper correction info");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0E-12, "dtbrfs upper x0");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0E-12, "dtbrfs upper x1");
        ASSERT_EQ_DBL(ferr[0], 0.5, 1.0E-12, "dtbrfs upper ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 3.0, 1.0E-12, "dtbrfs upper berr");
    }
}

int main(void) {
    TBRFS_RUN_REAL_TESTS();
    test_dtbrfs_refinement_cases();
    print_test_summary("dtbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
