#include "../test_common.h"
#include <blas_reference.h>

static void test_sporfs_basic(void) {
    TEST_SUITE("sporfs_ basic");

    TEST_CASE("n=0 quick return preserves error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 2;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        float a[1] = {NAN};
        float af[1] = {NAN};
        float b[1] = {NAN};
        float x[1] = {NAN};
        float ferr[2] = {-1.0F, -2.0F};
        float berr[2] = {-1.0F, -2.0F};
        float work[1] = {0.0F};

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sporfs n=0 info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "sporfs n=0 forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "sporfs n=0 backward error");
        ASSERT_EQ_FLT(ferr[1], 0.0F, 1.0E-7F, "sporfs n=0 forward error rhs1");
        ASSERT_EQ_FLT(berr[1], 0.0F, 1.0E-7F, "sporfs n=0 backward error rhs1");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "sporfs invalid uplo info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        float a[1] = {4.0F};
        float af[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-3, info, "sporfs negative nrhs info");
    }

    TEST_CASE("negative n and short lda report argument errors");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        float a[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float af[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-2, info, "sporfs negative n info");

        n = 2;
        lda = 1;
        info = 0;
        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-5, info, "sporfs short lda info");
    }

    TEST_CASE("short ldaf reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 1;
        int ldb = 2;
        int ldx = 2;
        int info = 0;
        int iwork[2] = {0, 0};
        float a[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float af[2] = {2.0F, 1.0F};
        float b[2] = {1.0F, 1.0F};
        float x[2] = {1.0F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[6] = {0};

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-7, info, "sporfs short ldaf info");
    }

    TEST_CASE("short ldb and ldx report argument errors");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        int iwork[2] = {0, 0};
        float a[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float af[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float b[2] = {1.0F, 1.0F};
        float x[2] = {1.0F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[6] = {0.0F};

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-10, info, "sporfs short ldb info");

        ldb = 2;
        ldx = 1;
        info = 0;
        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(-12, info, "sporfs short ldx info");
    }

    TEST_CASE("1x1 diagonal refinement estimates");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        float a[1] = {4.0f};
        float af[1] = {4.0f};
        float b[1] = {8.0f};
        float x[1] = {2.0f};
        float ferr[1] = {-1.0f};
        float berr[1] = {-1.0f};
        float work[1] = {0.0f};

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sporfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0f, 1.0e-7f, "sporfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0f, 1.0e-7f, "sporfs backward error");
    }

    TEST_CASE("2x2 lower refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        float a[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float af[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        spotrf_(&uplo, &n, af, &ldaf, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "sporfs lower factorization info");

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sporfs lower info");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-6F, "sporfs lower x0");
        ASSERT_EQ_FLT(x[1], 1.0F, 1.0E-6F, "sporfs lower x1");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "sporfs lower ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 9.0F, 1.0E-6F, "sporfs lower berr");
    }

    TEST_CASE("2x2 upper refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        float a[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float af[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        spotrf_(&uplo, &n, af, &ldaf, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "sporfs upper factorization info");

        sporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sporfs upper info");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-6F, "sporfs upper x0");
        ASSERT_EQ_FLT(x[1], 1.0F, 1.0E-6F, "sporfs upper x1");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "sporfs upper ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 9.0F, 1.0E-6F, "sporfs upper berr");
    }
}

int main(void) {
    srand(42);
    test_sporfs_basic();
    print_test_summary("sporfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
