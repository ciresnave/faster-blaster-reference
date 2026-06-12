/* Test for dpoevd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpoevd_(const char *jobz, const char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_dpoevd_basic(void) {
    TEST_SUITE("dpoevd_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char jobz = 'N';
        char uplo = 'X';
        int n = -1;
        double ap[1] = {1.0};
        double w[1] = {2.0};
        double z[1] = {3.0};
        int ldz = 0;
        double work[1] = {4.0};
        int lwork = 1;
        int iwork[1] = {5};
        int liwork = 0;
        int info = 0;

        dpoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(-3, info, "dpoevd_ negative n info");

        n = 2;
        ldz = 1;
        info = 0;
        dpoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(-7, info, "dpoevd_ short ldz info");

        ldz = 2;
        lwork = 0;
        info = 0;
        dpoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(-9, info, "dpoevd_ short lwork info");
    }

    TEST_CASE("zero-size input succeeds when workspace is available");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        double ap[1] = {1.0};
        double w[1] = {2.0};
        double z[1] = {3.0};
        int ldz = 0;
        double work[1] = {4.0};
        int lwork = 1;
        int iwork[1] = {5};
        int liwork = 0;
        int info = -1;

        dpoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, "dpoevd_ zero-size info");
        ASSERT_EQ_DBL(2.0, w[0], 0.0, "dpoevd_ zero-size preserves w");
        ASSERT_EQ_DBL(3.0, z[0], 0.0, "dpoevd_ zero-size preserves z");
    }

    TEST_CASE("jobz=N copies only the dense diagonal into w");
    {
        char jobz = 'N';
        char uplo = 'X';
        int n = 2;
        double ap[4] = {4.0, 7.0, 8.0, 9.0};
        double w[2] = {-1.0, -1.0};
        double z[4] = {1.0, 2.0, 3.0, 4.0};
        int ldz = 2;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 0;
        int info = -1;

        dpoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, "dpoevd_ jobz=N info");
        ASSERT_EQ_DBL(4.0, w[0], 0.0, "dpoevd_ jobz=N w[0]");
        ASSERT_EQ_DBL(9.0, w[1], 0.0, "dpoevd_ jobz=N w[1]");
        ASSERT_EQ_DBL(1.0, z[0], 0.0, "dpoevd_ jobz=N preserves z[0]");
        ASSERT_EQ_DBL(4.0, z[3], 0.0, "dpoevd_ jobz=N preserves z[3]");
    }

    TEST_CASE("jobz=V initializes identity eigenvectors");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        double ap[4] = {6.0, 1.0, 2.0, 10.0};
        double w[2] = {-1.0, -1.0};
        double z[4] = {-1.0, -1.0, -1.0, -1.0};
        int ldz = 2;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 0;
        int info = -1;

        dpoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, "dpoevd_ jobz=V info");
        ASSERT_EQ_DBL(6.0, w[0], 0.0, "dpoevd_ jobz=V w[0]");
        ASSERT_EQ_DBL(10.0, w[1], 0.0, "dpoevd_ jobz=V w[1]");
        ASSERT_EQ_DBL(1.0, z[0], 0.0, "dpoevd_ jobz=V z(0,0)");
        ASSERT_EQ_DBL(0.0, z[1], 0.0, "dpoevd_ jobz=V z(1,0)");
        ASSERT_EQ_DBL(0.0, z[2], 0.0, "dpoevd_ jobz=V z(0,1)");
        ASSERT_EQ_DBL(1.0, z[3], 0.0, "dpoevd_ jobz=V z(1,1)");
    }
}

int main(void) {
    srand(42);
    test_dpoevd_basic();
    print_test_summary("dpoevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
