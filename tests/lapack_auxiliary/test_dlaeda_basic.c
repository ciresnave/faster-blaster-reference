/* Focused tests for dlaeda_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                    double *givnum, double *q, int *qptr, double *z, double *ztemp, int *info);

static void test_dlaeda_basic(void) {
    TEST_SUITE("dlaeda_ basic");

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
        double givnum[2] = {0.0, 0.0};
        double q[1] = {0.0};
        int qptr[1] = {0};
        double z[1] = {123.0};
        double ztemp[1] = {456.0};
        int info = 0;

        dlaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, -1, "dlaeda invalid n");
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
        double givnum[2] = {0.0, 0.0};
        double q[1] = {7.0};
        int qptr[1] = {0};
        double z[1] = {5.0};
        double ztemp[1] = {6.0};
        int info = 0;

        dlaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, 0, "dlaeda quick-return info");
        ASSERT_EQ_DBL(z[0], 5.0, 0.0, "dlaeda leaves z untouched on quick return");
        ASSERT_EQ_DBL(ztemp[0], 6.0, 0.0, "dlaeda leaves ztemp untouched on quick return");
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
        double givnum[2] = {0.0, 0.0};
        double q[2] = {4.0, -3.0};
        int qptr[3] = {1, 2, 3};
        double z[2] = {0.0, 0.0};
        double ztemp[2] = {0.0, 0.0};
        int info = 0;

        dlaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, 0, "dlaeda base-case info");
        ASSERT_EQ_DBL(z[0], 4.0, 1.0e-12, "dlaeda copies last row of left block");
        ASSERT_EQ_DBL(z[1], -3.0, 1.0e-12, "dlaeda copies first row of right block");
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
        double givnum[2] = {0.0, 0.0};
        double q[5] = {2.0, -5.0, 0.0, 3.0, -4.0};
        int qptr[7] = {1, 1, 2, 3, 4, 5, 6};
        double z[2] = {0.0, 0.0};
        double ztemp[2] = {0.0, 0.0};
        int info = 0;

        dlaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, 0, "dlaeda propagated info");
        ASSERT_EQ_DBL(z[0], 6.0, 1.0e-12, "dlaeda applies upper-level left block");
        ASSERT_EQ_DBL(z[1], 20.0, 1.0e-12, "dlaeda applies upper-level right block");
    }
}

int main(void) {
    srand(42);
    test_dlaeda_basic();
    print_test_summary("dlaeda_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
