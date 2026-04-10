/* Focused tests for slaeda_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                    float *givnum, float *q, int *qptr, float *z, float *ztemp, int *info);

static void test_slaeda_basic(void) {
    TEST_SUITE("slaeda_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        int tlvls = 0;
        int curlvl = 0;
        int curpbm = 0;
        int prmptr[1] = {0};
        int perm[1] = {0};
        int givptr[1] = {0};
        int givcol[2] = {0, 0};
        float givnum[2] = {0.0F, 0.0F};
        float q[1] = {0.0F};
        int qptr[1] = {0};
        float z[1] = {123.0F};
        float ztemp[1] = {456.0F};
        int info = 0;

        slaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, -1, "slaeda invalid n");
    }

    TEST_CASE("Quick-returns for N equal to zero");
    {
        int n = 0;
        int tlvls = 0;
        int curlvl = 0;
        int curpbm = 0;
        int prmptr[1] = {0};
        int perm[1] = {0};
        int givptr[1] = {0};
        int givcol[2] = {0, 0};
        float givnum[2] = {0.0F, 0.0F};
        float q[1] = {7.0F};
        int qptr[1] = {0};
        float z[1] = {5.0F};
        float ztemp[1] = {6.0F};
        int info = 0;

        slaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, 0, "slaeda quick-return info");
        ASSERT_EQ_FLT(z[0], 5.0F, 0.0F, "slaeda leaves z untouched on quick return");
        ASSERT_EQ_FLT(ztemp[0], 6.0F, 0.0F, "slaeda leaves ztemp untouched on quick return");
    }

    TEST_CASE("Builds the base updating vector from two 1x1 eigenblocks");
    {
        int n = 2;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        int prmptr[1] = {0};
        int perm[1] = {0};
        int givptr[1] = {0};
        int givcol[2] = {0, 0};
        float givnum[2] = {0.0F, 0.0F};
        float q[2] = {4.0F, -3.0F};
        int qptr[3] = {1, 2, 3};
        float z[2] = {0.0F, 0.0F};
        float ztemp[2] = {0.0F, 0.0F};
        int info = 0;

        slaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, 0, "slaeda base-case info");
        ASSERT_EQ_FLT(z[0], 4.0F, 1.0e-6F, "slaeda copies last row of left block");
        ASSERT_EQ_FLT(z[1], -3.0F, 1.0e-6F, "slaeda copies first row of right block");
    }

    TEST_CASE("Propagates the updating vector through one higher merge level");
    {
        int n = 2;
        int tlvls = 2;
        int curlvl = 2;
        int curpbm = 0;
        int prmptr[7] = {0, 0, 0, 0, 1, 2, 3};
        int perm[2] = {1, 1};
        int givptr[7] = {0, 0, 0, 0, 1, 1, 1};
        int givcol[2] = {0, 0};
        float givnum[2] = {0.0F, 0.0F};
        float q[5] = {2.0F, -5.0F, 0.0F, 3.0F, -4.0F};
        int qptr[7] = {1, 1, 2, 3, 4, 5, 6};
        float z[2] = {0.0F, 0.0F};
        float ztemp[2] = {0.0F, 0.0F};
        int info = 0;

        slaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, 0, "slaeda propagated info");
        ASSERT_EQ_FLT(z[0], 6.0F, 1.0e-6F, "slaeda applies upper-level left block");
        ASSERT_EQ_FLT(z[1], 20.0F, 1.0e-6F, "slaeda applies upper-level right block");
    }
}

int main(void) {
    srand(42);
    test_slaeda_basic();
    print_test_summary("slaeda_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
