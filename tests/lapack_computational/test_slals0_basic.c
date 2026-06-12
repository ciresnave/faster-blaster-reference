/* Test for slals0_ live behavior */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slals0_(int *icompq, int *nl, int *nr, int *sqre, int *nrhs, float *b, int *ldb, float *bx, int *ldbx,
                    int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *poles,
                    float *difl, float *difr, float *z, int *k, float *c, float *s, float *work, int *lwork, int *info);

static void test_slals0_rejects_null_buffers(void) {
    int icompq = 0;
    int nl = 1;
    int nr = 1;
    int sqre = 0;
    int nrhs = 1;
    float b[2] = {1.0F, 2.0F};
    int ldb = 2;
    float bx[2] = {3.0F, 4.0F};
    int ldbx = 2;
    int perm[2] = {1, 2};
    int givptr = 0;
    int givcol[2] = {1, 2};
    int ldgcol = 1;
    float givnum[2] = {1.0F, 0.0F};
    int ldgnum = 1;
    float poles[2] = {1.0F, 1.0F};
    float difl[2] = {0.0F, 0.0F};
    float difr[2] = {0.0F, 0.0F};
    float z[2] = {0.0F, 0.0F};
    int k = 0;
    float c[1] = {0.0F};
    float s[1] = {0.0F};
    float work[2] = {0.0F, 0.0F};
    int lwork = 2;
    int info = 0;

    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, NULL, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum,
            poles, difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -1, "slals0_ null B info");

    info = 0;
    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, NULL, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum,
            poles, difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -1, "slals0_ null BX info");
}

static void test_slals0_validates_sizes(void) {
    int icompq = 0;
    int nl = -1;
    int nr = 1;
    int sqre = 0;
    int nrhs = 1;
    float b[3] = {1.0F, 2.0F, 3.0F};
    int ldb = 3;
    float bx[3] = {4.0F, 5.0F, 6.0F};
    int ldbx = 3;
    int perm[3] = {1, 2, 3};
    int givptr = 0;
    int givcol[2] = {1, 2};
    int ldgcol = 1;
    float givnum[2] = {1.0F, 0.0F};
    int ldgnum = 1;
    float poles[3] = {1.0F, 1.0F, 1.0F};
    float difl[3] = {0.0F, 0.0F, 0.0F};
    float difr[3] = {0.0F, 0.0F, 0.0F};
    float z[3] = {0.0F, 0.0F, 0.0F};
    int k = 0;
    float c[1] = {0.0F};
    float s[1] = {0.0F};
    float work[3] = {0.0F, 0.0F, 0.0F};
    int lwork = 3;
    int info = 0;

    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -2, "slals0_ negative nl info");

    nl = 1;
    nr = -1;
    info = 0;
    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -3, "slals0_ negative nr info");

    nr = 1;
    nrhs = -1;
    info = 0;
    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -5, "slals0_ negative nrhs info");

    nrhs = 1;
    ldb = 1;
    info = 0;
    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -7, "slals0_ short ldb info");

    ldb = 2;
    ldbx = 1;
    info = 0;
    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);
    ASSERT_EQ_INT(info, -9, "slals0_ short ldbx info");
}

static void test_slals0_quick_return_preserves_outputs(void) {
    int icompq = 0;
    int nl = 0;
    int nr = 2;
    int sqre = 0;
    int nrhs = 1;
    float b[2] = {1.0F, 2.0F};
    int ldb = 2;
    float bx[2] = {3.0F, 4.0F};
    int ldbx = 2;
    int perm[2] = {2, 1};
    int givptr = 1;
    int givcol[2] = {1, 2};
    int ldgcol = 1;
    float givnum[2] = {0.0F, 1.0F};
    int ldgnum = 1;
    float poles[2] = {5.0F, 6.0F};
    float difl[2] = {0.0F, 0.0F};
    float difr[2] = {0.0F, 0.0F};
    float z[2] = {0.0F, 0.0F};
    int k = 0;
    float c[1] = {0.0F};
    float s[1] = {0.0F};
    float work[2] = {7.0F, 8.0F};
    int lwork = 2;
    int info = -1;

    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, "slals0_ quick return info");
    ASSERT_EQ_FLT(bx[0], 3.0F, 0.0F, "slals0_ quick return preserves bx[0]");
    ASSERT_EQ_FLT(bx[1], 4.0F, 0.0F, "slals0_ quick return preserves bx[1]");
    ASSERT_EQ_FLT(work[0], 7.0F, 0.0F, "slals0_ quick return preserves work[0]");
    ASSERT_EQ_FLT(work[1], 8.0F, 0.0F, "slals0_ quick return preserves work[1]");
}

static void test_slals0_copies_rotates_and_permutates_into_bx(void) {
    int icompq = 0;
    int nl = 1;
    int nr = 1;
    int sqre = 1;
    int nrhs = 1;
    float b[3] = {1.0F, 2.0F, 3.0F};
    int ldb = 3;
    float bx[3] = {9.0F, 8.0F, 7.0F};
    int ldbx = 3;
    int perm[3] = {3, 1, 2};
    int givptr = 1;
    int givcol[2] = {1, 2};
    int ldgcol = 1;
    float givnum[2] = {0.0F, 1.0F};
    int ldgnum = 1;
    float poles[3] = {5.0F, 6.0F, 7.0F};
    float difl[3] = {0.0F, 0.0F, 0.0F};
    float difr[3] = {0.0F, 0.0F, 0.0F};
    float z[3] = {0.0F, 0.0F, 0.0F};
    int k = 0;
    float c[1] = {0.0F};
    float s[1] = {0.0F};
    float work[3] = {6.0F, 5.0F, 4.0F};
    int lwork = 3;
    int info = -1;

    slals0_(&icompq, &nl, &nr, &sqre, &nrhs, b, &ldb, bx, &ldbx, perm, &givptr, givcol, &ldgcol, givnum, &ldgnum, poles,
            difl, difr, z, &k, c, s, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, "slals0_ valid info");
    ASSERT_EQ_FLT(bx[0], -1.0F, 0.0F, "slals0_ valid bx[0]");
    ASSERT_EQ_FLT(bx[1], 3.0F, 0.0F, "slals0_ valid bx[1]");
    ASSERT_EQ_FLT(bx[2], 2.0F, 0.0F, "slals0_ valid bx[2]");
    ASSERT_EQ_FLT(b[0], 1.0F, 0.0F, "slals0_ valid preserves b[0]");
    ASSERT_EQ_FLT(b[1], 2.0F, 0.0F, "slals0_ valid preserves b[1]");
    ASSERT_EQ_FLT(b[2], 3.0F, 0.0F, "slals0_ valid preserves b[2]");
}

static void test_slals0_basic(void) {
    TEST_SUITE("slals0_ basic");

    TEST_CASE("rejects null buffers");
    test_slals0_rejects_null_buffers();

    TEST_CASE("validates dimensions");
    test_slals0_validates_sizes();

    TEST_CASE("quick return preserves outputs");
    test_slals0_quick_return_preserves_outputs();

    TEST_CASE("valid input fills BX only");
    test_slals0_copies_rotates_and_permutates_into_bx();
}

int main(void) {
    srand(42);
    test_slals0_basic();
    print_test_summary("slals0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
