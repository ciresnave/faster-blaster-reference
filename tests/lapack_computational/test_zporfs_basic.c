#include "../test_common.h"
#include <blas_reference.h>

static double make_zporfs_expected_berr(void) {
    return 1.0 / (sqrt(26.0) + 3.0 + sqrt(2.0));
}

static void test_zporfs_basic(void) {
    TEST_SUITE("zporfs_ basic");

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
        double _Complex a[1] = {9.0};
        double _Complex af[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zporfs n=0 info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zporfs n=0 forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zporfs n=0 backward error");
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
        double _Complex a[1] = {9.0};
        double _Complex af[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "zporfs invalid uplo info");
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
        double _Complex a[1] = {9.0};
        double _Complex af[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-3, info, "zporfs negative nrhs info");
    }

    TEST_CASE("short ldb reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        double _Complex a[4] = {9.0, 1.0, 1.0, 8.0};
        double _Complex af[4] = {3.0, 0.333333333333, 0.0, 2.80871659106};
        double _Complex b[2] = {1.0, 1.0};
        double _Complex x[2] = {1.0, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(-10, info, "zporfs short ldb info");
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
        double _Complex a[1] = {9.0};
        double _Complex af[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zporfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "zporfs forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "zporfs backward error");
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
        double _Complex a[4] = {4.0, 1.0 - (1.0 * _Complex_I), 0.0, 3.0};
        double _Complex af[4] = {4.0, 1.0 - (1.0 * _Complex_I), 0.0, 3.0};
        double _Complex b[2] = {5.0 + (1.0 * _Complex_I), 4.0 - (1.0 * _Complex_I)};
        double _Complex x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zpotrf_(&uplo, &n, af, &ldaf, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "zporfs lower factorization info");

        zporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zporfs lower refinement info");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zporfs lower x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0E-12, "zporfs lower x1 real");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "zporfs lower ferr");
        ASSERT_EQ_DBL(berr[0], make_zporfs_expected_berr(), 1.0E-12, "zporfs lower berr");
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
        double _Complex a[4] = {4.0, 0.0, 1.0 + (1.0 * _Complex_I), 3.0};
        double _Complex af[4] = {4.0, 0.0, 1.0 + (1.0 * _Complex_I), 3.0};
        double _Complex b[2] = {5.0 + (1.0 * _Complex_I), 4.0 - (1.0 * _Complex_I)};
        double _Complex x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zpotrf_(&uplo, &n, af, &ldaf, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "zporfs upper factorization info");

        zporfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zporfs upper refinement info");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zporfs upper x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0E-12, "zporfs upper x1 real");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "zporfs upper ferr");
        ASSERT_EQ_DBL(berr[0], make_zporfs_expected_berr(), 1.0E-12, "zporfs upper berr");
    }
}

int main(void) {
    srand(42);
    test_zporfs_basic();
    print_test_summary("zporfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
