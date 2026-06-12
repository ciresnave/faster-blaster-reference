/* Test for slalsa_ live behavior */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slalsa_(int *icompq, int *smlsiz, int *n, int *nrhs, float *b, int *ldb, float *bx, int *ldbx, float *u,
                    int *ldu, float *vt, int *ldvt, int *k, float *difl, float *difr, float *z, float *poles,
                    int *givcol, int *ldgcol, int *perm, float *givnum, float *c, float *s, float *work, int *lwork,
                    int *iwork, int *info);

static void test_slalsa_validates_parameters(void) {
    int icompq = 0;
    int smlsiz = 0;
    int n = -1;
    int nrhs = 1;
    float b[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    int ldb = 2;
    float bx[4] = {5.0F, 6.0F, 7.0F, 8.0F};
    int ldbx = 1;
    float u[1] = {0.0F};
    int ldu = 0;
    float vt[1] = {0.0F};
    int ldvt = 0;
    int k = 0;
    float difl[1] = {0.0F};
    float difr[1] = {0.0F};
    float z[1] = {0.0F};
    float poles[1] = {0.0F};
    int givcol = 0;
    int ldgcol = 0;
    int perm = 0;
    float givnum[1] = {0.0F};
    float c[1] = {0.0F};
    float s[1] = {0.0F};
    float work[1] = {0.0F};
    int lwork = 0;
    int iwork = 0;
    int info = 0;

    slalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);
    ASSERT_EQ_INT(info, -3, "slalsa_ negative n info");

    n = 1;
    nrhs = -1;
    info = 0;
    slalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);
    ASSERT_EQ_INT(info, -4, "slalsa_ negative nrhs info");

    nrhs = 1;
    ldb = 0;
    info = 0;
    slalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);
    ASSERT_EQ_INT(info, -6, "slalsa_ short ldb info");
}

static void test_slalsa_zero_size_preserves_bx(void) {
    int icompq = 0;
    int smlsiz = 0;
    int n = 0;
    int nrhs = 2;
    float b[1] = {1.0F};
    int ldb = 0;
    float bx[2] = {7.0F, 8.0F};
    int ldbx = 0;
    float u[1] = {0.0F};
    int ldu = 0;
    float vt[1] = {0.0F};
    int ldvt = 0;
    int k = 0;
    float difl[1] = {0.0F};
    float difr[1] = {0.0F};
    float z[1] = {0.0F};
    float poles[1] = {0.0F};
    int givcol = 0;
    int ldgcol = 0;
    int perm = 0;
    float givnum[1] = {0.0F};
    float c[1] = {0.0F};
    float s[1] = {0.0F};
    float work[1] = {0.0F};
    int lwork = 0;
    int iwork = 0;
    int info = -1;

    slalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);

    ASSERT_EQ_INT(info, 0, "slalsa_ zero-size info");
    ASSERT_EQ_FLT(bx[0], 7.0F, 0.0F, "slalsa_ zero-size preserves bx[0]");
    ASSERT_EQ_FLT(bx[1], 8.0F, 0.0F, "slalsa_ zero-size preserves bx[1]");
}

static void test_slalsa_copies_only_active_block(void) {
    int icompq = 1;
    int smlsiz = 2;
    int n = 2;
    int nrhs = 2;
    float b[6] = {
        1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 98.0F,
    };
    int ldb = 3;
    float bx[8] = {
        -1.0F, -2.0F, -3.0F, -4.0F, -5.0F, -6.0F, -7.0F, -8.0F,
    };
    int ldbx = 4;
    float u[1] = {5.0F};
    int ldu = 1;
    float vt[1] = {6.0F};
    int ldvt = 1;
    int k = 0;
    float difl[1] = {7.0F};
    float difr[1] = {8.0F};
    float z[1] = {9.0F};
    float poles[1] = {10.0F};
    int givcol = 11;
    int ldgcol = 12;
    int perm = 13;
    float givnum[1] = {14.0F};
    float c[1] = {15.0F};
    float s[1] = {16.0F};
    float work[1] = {17.0F};
    int lwork = 1;
    int iwork = 18;
    int info = -1;

    slalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);

    ASSERT_EQ_INT(info, 0, "slalsa_ valid info");
    ASSERT_EQ_FLT(bx[0], 1.0F, 0.0F, "slalsa_ valid bx(0,0)");
    ASSERT_EQ_FLT(bx[1], 2.0F, 0.0F, "slalsa_ valid bx(1,0)");
    ASSERT_EQ_FLT(bx[4], 3.0F, 0.0F, "slalsa_ valid bx(0,1)");
    ASSERT_EQ_FLT(bx[5], 4.0F, 0.0F, "slalsa_ valid bx(1,1)");
    ASSERT_EQ_FLT(bx[2], -3.0F, 0.0F, "slalsa_ valid preserves padding 0");
    ASSERT_EQ_FLT(bx[3], -4.0F, 0.0F, "slalsa_ valid preserves padding 1");
    ASSERT_EQ_FLT(bx[6], -7.0F, 0.0F, "slalsa_ valid preserves padding 2");
    ASSERT_EQ_FLT(bx[7], -8.0F, 0.0F, "slalsa_ valid preserves padding 3");
}

static void test_slalsa_basic(void) {
    TEST_SUITE("slalsa_ basic");

    TEST_CASE("validates parameters");
    test_slalsa_validates_parameters();

    TEST_CASE("zero size preserves bx");
    test_slalsa_zero_size_preserves_bx();

    TEST_CASE("valid input copies only active block");
    test_slalsa_copies_only_active_block();
}

int main(void) {
    srand(42);
    test_slalsa_basic();
    print_test_summary("slalsa_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
