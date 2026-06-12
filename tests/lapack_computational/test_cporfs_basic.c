#include "../test_common.h"
#include <blas_reference.h>

static float make_cporfs_expected_berr(void) {
    return 1.0F / (sqrtf(26.0F) + 3.0F + sqrtf(2.0F));
}

static void test_cporfs_basic(void) {
    TEST_SUITE("cporfs_ basic");

    TEST_CASE("n=0 quick return preserves error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float _Complex a[1] = {4.0F};
        float _Complex af[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cporfs n=0 info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "cporfs n=0 forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "cporfs n=0 backward error");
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
        float _Complex a[1] = {4.0F};
        float _Complex af[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "cporfs invalid uplo info");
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
        float _Complex a[1] = {4.0F};
        float _Complex af[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-3, info, "cporfs negative nrhs info");
    }

    TEST_CASE("short lda reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int info = 0;
        float _Complex a[2] = {4.0F, 1.0F};
        float _Complex af[4] = {2.0F, 0.5F, 0.0F, 1.6583124F};
        float _Complex b[2] = {1.0F, 1.0F};
        float _Complex x[2] = {1.0F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-5, info, "cporfs short lda info");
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
        float _Complex a[1] = {4.0f};
        float _Complex af[1] = {4.0f};
        float _Complex b[1] = {8.0f};
        float _Complex x[1] = {2.0f};
        float ferr[1] = {-1.0f};
        float berr[1] = {-1.0f};
        float _Complex work[1] = {0.0f};
        float rwork[1] = {0.0f};

        cporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cporfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0f, 1.0e-7f, "cporfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0f, 1.0e-7f, "cporfs backward error");
    }

    TEST_CASE("2x2 lower Hermitian refinement corrects the solution");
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
        float _Complex a[4] = {4.0F, 1.0F - (1.0F * _Complex_I), 0.0F, 3.0F};
        float _Complex af[4] = {4.0F, 1.0F - (1.0F * _Complex_I), 0.0F, 3.0F};
        float _Complex b[2] = {5.0F + (1.0F * _Complex_I), 4.0F - (1.0F * _Complex_I)};
        float _Complex x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cpotrf_(&uplo, &n, af, &ldaf, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "cporfs lower factorization info");

        cporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cporfs lower refinement info");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "cporfs lower x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0E-6F, "cporfs lower x1 real");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "cporfs lower ferr");
        ASSERT_EQ_FLT(berr[0], make_cporfs_expected_berr(), 1.0E-6F, "cporfs lower berr");
    }

    TEST_CASE("2x2 upper Hermitian refinement corrects the solution");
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
        float _Complex a[4] = {4.0F, 0.0F, 1.0F + (1.0F * _Complex_I), 3.0F};
        float _Complex af[4] = {4.0F, 0.0F, 1.0F + (1.0F * _Complex_I), 3.0F};
        float _Complex b[2] = {5.0F + (1.0F * _Complex_I), 4.0F - (1.0F * _Complex_I)};
        float _Complex x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cpotrf_(&uplo, &n, af, &ldaf, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "cporfs upper factorization info");

        cporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cporfs upper refinement info");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "cporfs upper x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0E-6F, "cporfs upper x1 real");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "cporfs upper ferr");
        ASSERT_EQ_FLT(berr[0], make_cporfs_expected_berr(), 1.0E-6F, "cporfs upper berr");
    }
}

int main(void) {
    srand(42);
    test_cporfs_basic();
    print_test_summary("cporfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
