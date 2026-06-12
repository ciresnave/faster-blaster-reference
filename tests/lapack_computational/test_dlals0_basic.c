/* Test for dlals0_ live behavior */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlals0_(int *icompq, int *nl, int *nr, int *sqre, int *nrhs, double *b, int *ldb, double *bx, int *ldbx,
                    int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, double *poles,
                    double *difl, double *difr, double *z, int *k, double *c, double *s, double *work, int *lwork,
                    int *info);

static void test_dlals0_validates_sizes(void) {
    int icompq = 0;
    int nl = 0;
    int nr = 1;
    int sqre = 0;
    int nrhs = 1;
    double b[3] = {1.0, 2.0, 3.0};
    int ldb = 3;
    double bx[3] = {4.0, 5.0, 6.0};
    int ldbx = 3;
    int perm[3] = {1, 2, 3};
    int givptr = 0;
    int givcol[2] = {1, 2};
    int ldgcol = 1;
    double givnum[2] = {1.0, 0.0};
    int ldgnum = 1;
    double poles[3] = {1.0, 1.0, 1.0};
    double difl[3] = {0.0, 0.0, 0.0};
    double difr[3] = {0.0, 0.0, 0.0};
    double z[3] = {0.0, 0.0, 0.0};
    int k = 0;
    double c[1] = {0.0};
    double s[1] = {0.0};
    double work[3] = {0.0, 0.0, 0.0};
    int lwork = 3;
    int info = 0;

    dlals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -2, "dlals0_ nl < 1 info");

    nl = 1;
    nr = 0;
    info = 0;
    dlals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -3, "dlals0_ nr < 1 info");

    nr = 1;
    sqre = 2;
    info = 0;
    dlals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -4, "dlals0_ invalid sqre info");

    sqre = 0;
    nrhs = 0;
    info = 0;
    dlals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -5, "dlals0_ nrhs < 1 info");

    nrhs = 1;
    ldb = 1;
    info = 0;
    dlals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -7, "dlals0_ short ldb info");
}

static void test_dlals0_permutes_rotates_scales_and_copies_back(void) {
    int icompq = 0;
    int nl = 1;
    int nr = 1;
    int sqre = 0;
    int nrhs = 1;
    double b[3] = {1.0, 2.0, 3.0};
    int ldb = 3;
    double bx[3] = {9.0, 8.0, 7.0};
    int ldbx = 3;
    int perm[3] = {3, 1, 2};
    int givptr = 1;
    int givcol[2] = {1, 2};
    int ldgcol = 1;
    double givnum[2] = {0.0, 1.0};
    int ldgnum = 1;
    double poles[3] = {3.0, 2.0, 1.0};
    double difl[3] = {0.0, 0.0, 0.0};
    double difr[3] = {0.0, 0.0, 0.0};
    double z[3] = {0.0, 0.0, 0.0};
    int k = 0;
    double c[1] = {0.0};
    double s[1] = {0.0};
    double work[3] = {0.0, 0.0, 0.0};
    int lwork = 3;
    int info = -1;

    dlals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, "dlals0_ valid info");
    ASSERT_EQ_DBL(bx[0], 1.0, 0.0, "dlals0_ valid bx[0]");
    ASSERT_EQ_DBL(bx[1], -1.0, 0.0, "dlals0_ valid bx[1]");
    ASSERT_EQ_DBL(bx[2], 1.0, 0.0, "dlals0_ valid bx[2]");
    ASSERT_EQ_DBL(b[0], 1.0, 0.0, "dlals0_ valid b[0]");
    ASSERT_EQ_DBL(b[1], -1.0, 0.0, "dlals0_ valid b[1]");
    ASSERT_EQ_DBL(b[2], 1.0, 0.0, "dlals0_ valid b[2]");
}

static void test_dlals0_skips_near_zero_pole_scaling(void) {
    int icompq = 0;
    int nl = 1;
    int nr = 1;
    int sqre = 0;
    int nrhs = 1;
    double b[3] = {2.0, 4.0, 6.0};
    int ldb = 3;
    double bx[3] = {0.0, 0.0, 0.0};
    int ldbx = 3;
    int perm[3] = {1, 2, 3};
    int givptr = 0;
    int givcol[2] = {1, 2};
    int ldgcol = 1;
    double givnum[2] = {1.0, 0.0};
    int ldgnum = 1;
    double poles[3] = {1.0e-12, 2.0, -1.0e-11};
    double difl[3] = {0.0, 0.0, 0.0};
    double difr[3] = {0.0, 0.0, 0.0};
    double z[3] = {0.0, 0.0, 0.0};
    int k = 0;
    double c[1] = {0.0};
    double s[1] = {0.0};
    double work[3] = {0.0, 0.0, 0.0};
    int lwork = 3;
    int info = -1;

    dlals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, "dlals0_ near-zero poles info");
    ASSERT_EQ_DBL(b[0], 2.0, 0.0, "dlals0_ near-zero poles preserve b[0]");
    ASSERT_EQ_DBL(b[1], 2.0, 0.0, "dlals0_ near-zero poles scale b[1]");
    ASSERT_EQ_DBL(b[2], 6.0, 0.0, "dlals0_ near-zero poles preserve b[2]");
}

static void test_dlals0_basic(void) {
    TEST_SUITE("dlals0_ basic");

    TEST_CASE("validates dimensions");
    test_dlals0_validates_sizes();

    TEST_CASE("valid input permutes rotates scales and copies back");
    test_dlals0_permutes_rotates_scales_and_copies_back();

    TEST_CASE("near-zero poles skip scaling");
    test_dlals0_skips_near_zero_pole_scaling();
}

int main(void) {
    srand(42);
    test_dlals0_basic();
    print_test_summary("dlals0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
