/* Test for spoevd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spoevd_(const char *jobz, const char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_spoevd_basic(void) {
    TEST_SUITE("spoevd_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char jobz = 'N';
        char uplo = 'X';
        int n = -1;
        float ap[1] = {1.0F};
        float w[1] = {2.0F};
        float z[1] = {3.0F};
        int ldz = 0;
        float work[1] = {4.0F};
        int lwork = 1;
        int iwork[1] = {5};
        int liwork = 0;
        int info = 0;

        spoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(-3, info, "spoevd_ negative n info");

        n = 2;
        ldz = 1;
        info = 0;
        spoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(-7, info, "spoevd_ short ldz info");

        ldz = 2;
        lwork = 0;
        info = 0;
        spoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(-9, info, "spoevd_ short lwork info");
    }

    TEST_CASE("zero-size input succeeds when workspace is available");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        float ap[1] = {1.0F};
        float w[1] = {2.0F};
        float z[1] = {3.0F};
        int ldz = 0;
        float work[1] = {4.0F};
        int lwork = 1;
        int iwork[1] = {5};
        int liwork = 0;
        int info = -1;

        spoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, "spoevd_ zero-size info");
        ASSERT_EQ_FLT(2.0F, w[0], 0.0F, "spoevd_ zero-size preserves w");
        ASSERT_EQ_FLT(3.0F, z[0], 0.0F, "spoevd_ zero-size preserves z");
    }

    TEST_CASE("jobz=N copies only the dense diagonal into w");
    {
        char jobz = 'N';
        char uplo = 'X';
        int n = 2;
        float ap[4] = {4.0F, 7.0F, 8.0F, 9.0F};
        float w[2] = {-1.0F, -1.0F};
        float z[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        int ldz = 2;
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 0;
        int info = -1;

        spoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, "spoevd_ jobz=N info");
        ASSERT_EQ_FLT(4.0F, w[0], 0.0F, "spoevd_ jobz=N w[0]");
        ASSERT_EQ_FLT(9.0F, w[1], 0.0F, "spoevd_ jobz=N w[1]");
        ASSERT_EQ_FLT(1.0F, z[0], 0.0F, "spoevd_ jobz=N preserves z[0]");
        ASSERT_EQ_FLT(4.0F, z[3], 0.0F, "spoevd_ jobz=N preserves z[3]");
    }

    TEST_CASE("jobz=V initializes identity eigenvectors");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        float ap[4] = {6.0F, 1.0F, 2.0F, 10.0F};
        float w[2] = {-1.0F, -1.0F};
        float z[4] = {-1.0F, -1.0F, -1.0F, -1.0F};
        int ldz = 2;
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 0;
        int info = -1;

        spoevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, "spoevd_ jobz=V info");
        ASSERT_EQ_FLT(6.0F, w[0], 0.0F, "spoevd_ jobz=V w[0]");
        ASSERT_EQ_FLT(10.0F, w[1], 0.0F, "spoevd_ jobz=V w[1]");
        ASSERT_EQ_FLT(1.0F, z[0], 0.0F, "spoevd_ jobz=V z(0,0)");
        ASSERT_EQ_FLT(0.0F, z[1], 0.0F, "spoevd_ jobz=V z(1,0)");
        ASSERT_EQ_FLT(0.0F, z[2], 0.0F, "spoevd_ jobz=V z(0,1)");
        ASSERT_EQ_FLT(1.0F, z[3], 0.0F, "spoevd_ jobz=V z(1,1)");
    }
}

int main(void) {
    srand(42);
    test_spoevd_basic();
    print_test_summary("spoevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
