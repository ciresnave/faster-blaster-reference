#include "../test_common.h"
#include <blas_reference.h>

static void test_dptrfs_basic(void) {
    TEST_SUITE("dptrfs_ basic");

    TEST_CASE("negative dimensions are rejected");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double ap[1] = {1.0};
        double b[1] = {2.0};
        double x[1] = {3.0};
        double ferr[1] = {4.0};
        double berr[1] = {5.0};
        double work[1] = {6.0};

        dptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);
        ASSERT_EQ_INT(-4, info, "dptrfs negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        dptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);
        ASSERT_EQ_INT(-5, info, "dptrfs negative nrhs info");
    }

    TEST_CASE("quick return zeros active estimates");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double ap[1] = {2.0};
        double b[1] = {1.0};
        double x[1] = {1.0};
        double ferr[1] = {-3.0};
        double berr[1] = {-4.0};
        double work[1] = {0.0};

        dptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);

        ASSERT_EQ_INT(0, info, "dptrfs n=0 info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "dptrfs n=0 ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "dptrfs n=0 berr");
    }

    TEST_CASE("1x1 inexact estimate reports one-step bounds and preserves x");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double ap[1] = {2.0};
        double b[1] = {1.0};
        double x[1] = {1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);

        ASSERT_EQ_INT(0, info, "dptrfs 1x1 info");
        ASSERT_EQ_DBL(ferr[0], 0.5, 1.0E-12, "dptrfs 1x1 ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 3.0, 1.0E-12, "dptrfs 1x1 berr");
        ASSERT_EQ_DBL(x[0], 1.0, 0.0, "dptrfs 1x1 preserves x[0]");
    }

    TEST_CASE("upper non-transposed 2x2 inexact bounds");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double ap[3] = {2.0, 1.0, 4.0};
        double b[2] = {3.0, 4.0};
        double x[2] = {0.5, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);

        ASSERT_EQ_INT(0, info, "dptrfs upper info");
        ASSERT_EQ_DBL(ferr[0], 0.5, 1.0E-12, "dptrfs upper ferr");
        ASSERT_EQ_DBL(berr[0], 0.2, 1.0E-12, "dptrfs upper berr");
        ASSERT_EQ_DBL(x[0], 0.5, 0.0, "dptrfs upper preserves x[0]");
        ASSERT_EQ_DBL(x[1], 1.0, 0.0, "dptrfs upper preserves x[1]");
    }

    TEST_CASE("lower transposed exact 2x2 solution reports zero bounds");
    {
        char uplo = 'L';
        char trans = 'T';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double ap[3] = {2.0, 3.0, 4.0};
        double b[2] = {8.0, 8.0};
        double x[2] = {1.0, 2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);

        ASSERT_EQ_INT(0, info, "dptrfs lower-trans info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dptrfs lower-trans ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dptrfs lower-trans berr");
        ASSERT_EQ_DBL(x[0], 1.0, 0.0, "dptrfs lower-trans preserves x[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 0.0, "dptrfs lower-trans preserves x[1]");
    }
}

int main(void) {
    srand(42);
    test_dptrfs_basic();
    print_test_summary("dptrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
