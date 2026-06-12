#include "../test_common.h"
#include <blas_reference.h>

static void test_sptrfs_basic(void) {
    TEST_SUITE("sptrfs_ basic");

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
        float ap[1] = {1.0F};
        float b[1] = {2.0F};
        float x[1] = {3.0F};
        float ferr[1] = {4.0F};
        float berr[1] = {5.0F};
        float work[1] = {6.0F};

        sptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);
        ASSERT_EQ_INT(-4, info, "sptrfs negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        sptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);
        ASSERT_EQ_INT(-5, info, "sptrfs negative nrhs info");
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
        float ap[1] = {2.0F};
        float b[1] = {1.0F};
        float x[1] = {1.0F};
        float ferr[1] = {-3.0F};
        float berr[1] = {-4.0F};
        float work[1] = {0.0F};

        sptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);

        ASSERT_EQ_INT(0, info, "sptrfs n=0 info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-6F, "sptrfs n=0 ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-6F, "sptrfs n=0 berr");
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
        float ap[1] = {2.0F};
        float b[1] = {1.0F};
        float x[1] = {1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);

        ASSERT_EQ_INT(0, info, "sptrfs 1x1 info");
        ASSERT_EQ_FLT(ferr[0], 0.5F, 1.0E-6F, "sptrfs 1x1 ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 3.0F, 1.0E-6F, "sptrfs 1x1 berr");
        ASSERT_EQ_FLT(x[0], 1.0F, 0.0F, "sptrfs 1x1 preserves x[0]");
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
        float ap[3] = {2.0F, 1.0F, 4.0F};
        float b[2] = {3.0F, 4.0F};
        float x[2] = {0.5F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        sptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);

        ASSERT_EQ_INT(0, info, "sptrfs upper info");
        ASSERT_EQ_FLT(ferr[0], 0.5F, 1.0E-6F, "sptrfs upper ferr");
        ASSERT_EQ_FLT(berr[0], 0.2F, 1.0E-6F, "sptrfs upper berr");
        ASSERT_EQ_FLT(x[0], 0.5F, 0.0F, "sptrfs upper preserves x[0]");
        ASSERT_EQ_FLT(x[1], 1.0F, 0.0F, "sptrfs upper preserves x[1]");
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
        float ap[3] = {2.0F, 3.0F, 4.0F};
        float b[2] = {8.0F, 8.0F};
        float x[2] = {1.0F, 2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        sptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);

        ASSERT_EQ_INT(0, info, "sptrfs lower-trans info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-6F, "sptrfs lower-trans ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-6F, "sptrfs lower-trans berr");
        ASSERT_EQ_FLT(x[0], 1.0F, 0.0F, "sptrfs lower-trans preserves x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 0.0F, "sptrfs lower-trans preserves x[1]");
    }
}

int main(void) {
    srand(42);
    test_sptrfs_basic();
    print_test_summary("sptrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
