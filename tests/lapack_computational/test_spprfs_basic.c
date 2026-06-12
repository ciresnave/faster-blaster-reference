#include "../test_common.h"
#include <blas_reference.h>

static void test_spprfs_basic(void) {
    TEST_SUITE("spprfs_ basic");

    TEST_CASE("n=0 quick return preserves error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        float ap[1] = {NAN};
        float afp[1] = {NAN};
        float b[1] = {NAN};
        float x[1] = {NAN};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        spprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spprfs n=0 info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "spprfs n=0 forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "spprfs n=0 backward error");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        spprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "spprfs invalid uplo info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int iwork[1] = {0};
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        spprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-3, info, "spprfs negative nrhs info");
    }

    TEST_CASE("short ldb reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        int iwork[2] = {0, 0};
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {1.0F, 1.0F};
        float x[2] = {1.0F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[6] = {0};

        spprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(-7, info, "spprfs short ldb info");
    }

    TEST_CASE("1x1 diagonal refinement estimates");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        float ap[1] = {4.0F};
        float afp[1] = {4.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        spprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spprfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "spprfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "spprfs backward error");
    }

    TEST_CASE("2x2 lower packed refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        spptrf_(&uplo, &n, afp, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "spprfs lower factorization info");

        spprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spprfs lower info");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-6F, "spprfs lower x0");
        ASSERT_EQ_FLT(x[1], 1.0F, 1.0E-6F, "spprfs lower x1");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "spprfs lower ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 9.0F, 1.0E-6F, "spprfs lower berr");
    }

    TEST_CASE("2x2 upper packed refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        spptrf_(&uplo, &n, afp, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "spprfs upper factorization info");

        spprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spprfs upper info");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-6F, "spprfs upper x0");
        ASSERT_EQ_FLT(x[1], 1.0F, 1.0E-6F, "spprfs upper x1");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "spprfs upper ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 9.0F, 1.0E-6F, "spprfs upper berr");
    }

    TEST_CASE("singular packed positive-definite correction solve is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int iwork[1] = {0};
        float ap[1] = {4.0F};
        float afp[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        spprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(1, info, "spprfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_spprfs_basic();
    print_test_summary("spprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
