#include "../test_common.h"
#include <blas_reference.h>

static void test_csprfs_basic(void) {
    TEST_SUITE("csprfs_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {4.0F};
        float _Complex afp[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-1, info, "csprfs invalid uplo info");

        uplo = 'U';
        n = -1;
        info = 0;
        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-2, info, "csprfs negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-3, info, "csprfs negative nrhs info");

        nrhs = 1;
        ldb = 0;
        info = 0;
        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-8, info, "csprfs short ldb info");

        ldb = 1;
        ldx = 0;
        info = 0;
        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-10, info, "csprfs short ldx info");
    }

    TEST_CASE("n=0 clears active ferr and berr entries");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 2;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {1.0F};
        float _Complex afp[1] = {1.0F};
        float _Complex b[2] = {2.0F, 3.0F};
        float _Complex x[2] = {4.0F, 5.0F};
        float ferr[2] = {-1.0F, -1.0F};
        float berr[2] = {-2.0F, -2.0F};
        float _Complex work[1] = {6.0F};
        float rwork[1] = {7.0F};

        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "csprfs zero-size info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 0.0F, "csprfs zero-size ferr[0]");
        ASSERT_EQ_FLT(0.0F, ferr[1], 0.0F, "csprfs zero-size ferr[1]");
        ASSERT_EQ_FLT(0.0F, berr[0], 0.0F, "csprfs zero-size berr[0]");
        ASSERT_EQ_FLT(0.0F, berr[1], 0.0F, "csprfs zero-size berr[1]");
        ASSERT_EQ_FLT(4.0F, crealf(x[0]), 0.0F, "csprfs zero-size preserves x[0]");
    }

    TEST_CASE("1x1 packed complex symmetric refinement estimates");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {4.0F};
        float _Complex afp[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "csprfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "csprfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "csprfs backward error");
    }

    TEST_CASE("2x2 upper packed refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {4.0F, 1.0F, 3.0F};
        float _Complex afp[3] = {11.0F / 3.0F, 1.0F / 3.0F, 3.0F};
        float _Complex b[2] = {5.0F, 4.0F};
        float _Complex x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "csprfs upper info");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "csprfs upper x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0E-6F, "csprfs upper x1 real");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "csprfs upper ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 9.0F, 1.0E-6F, "csprfs upper berr");
    }

    TEST_CASE("2x2 lower packed refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {4.0F, 1.0F, 3.0F};
        float _Complex afp[3] = {4.0F, 0.25F, 2.75F};
        float _Complex b[2] = {5.0F, 4.0F};
        float _Complex x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "csprfs lower info");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "csprfs lower x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0E-6F, "csprfs lower x1 real");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "csprfs lower ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 9.0F, 1.0E-6F, "csprfs lower berr");
    }

    TEST_CASE("singular packed symmetric correction solve is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {4.0F};
        float _Complex afp[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        csprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(1, info, "csprfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_csprfs_basic();
    print_test_summary("csprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
