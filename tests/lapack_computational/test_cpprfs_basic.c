#include "../test_common.h"
#include <blas_reference.h>

static float make_cpprfs_expected_berr(void) {
    return 1.0F / (sqrtf(26.0F) + 3.0F + sqrtf(2.0F));
}

static void test_cpprfs_basic(void) {
    TEST_SUITE("cpprfs_ basic");

    TEST_CASE("n=0 quick return preserves error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float _Complex ap[1] = {4.0F};
        float _Complex afp[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cpprfs n=0 info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "cpprfs n=0 forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "cpprfs n=0 backward error");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        float _Complex ap[1] = {4.0F};
        float _Complex afp[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "cpprfs invalid uplo info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        float _Complex ap[1] = {4.0F};
        float _Complex afp[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-3, info, "cpprfs negative nrhs info");
    }

    TEST_CASE("short ldb reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        float _Complex ap[3] = {4.0F, 1.0F, 3.0F};
        float _Complex afp[3] = {4.0F, 1.0F, 3.0F};
        float _Complex b[2] = {1.0F, 1.0F};
        float _Complex x[2] = {1.0F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-7, info, "cpprfs short ldb info");
    }

    TEST_CASE("1x1 diagonal refinement estimates");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float _Complex ap[1] = {4.0F};
        float _Complex afp[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cpprfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "cpprfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "cpprfs backward error");
    }

    TEST_CASE("2x2 lower packed Hermitian refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        float _Complex ap[3] = {4.0F, 1.0F - (1.0F * _Complex_I), 3.0F};
        float _Complex afp[3] = {4.0F, 1.0F - (1.0F * _Complex_I), 3.0F};
        float _Complex b[2] = {5.0F + (1.0F * _Complex_I), 4.0F - (1.0F * _Complex_I)};
        float _Complex x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cpptrf_(&uplo, &n, afp, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "cpprfs lower factorization info");

        cpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cpprfs lower refinement info");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "cpprfs lower x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0E-6F, "cpprfs lower x1 real");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "cpprfs lower ferr");
        ASSERT_EQ_FLT(berr[0], make_cpprfs_expected_berr(), 1.0E-6F, "cpprfs lower berr");
    }

    TEST_CASE("2x2 upper packed Hermitian refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        float _Complex ap[3] = {4.0F, 1.0F + (1.0F * _Complex_I), 3.0F};
        float _Complex afp[3] = {4.0F, 1.0F + (1.0F * _Complex_I), 3.0F};
        float _Complex b[2] = {5.0F + (1.0F * _Complex_I), 4.0F - (1.0F * _Complex_I)};
        float _Complex x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cpptrf_(&uplo, &n, afp, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "cpprfs upper factorization info");

        cpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cpprfs upper refinement info");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "cpprfs upper x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0E-6F, "cpprfs upper x1 real");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "cpprfs upper ferr");
        ASSERT_EQ_FLT(berr[0], make_cpprfs_expected_berr(), 1.0E-6F, "cpprfs upper berr");
    }

    TEST_CASE("singular packed Hermitian positive-definite correction solve is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float _Complex ap[1] = {4.0F};
        float _Complex afp[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpprfs_(&uplo, &n, &nrhs, ap, afp, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(1, info, "cpprfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_cpprfs_basic();
    print_test_summary("cpprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
