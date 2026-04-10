/* Focused tests for slaed2_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slaed2_(int *k, int *n, int *n1, float *d, float *q, int *ldq, int *indxq, float *rho, float *z,
                    float *dlamda, float *w, float *q2, int *indx, int *indxc, int *indxp, int *coltyp, int *info);

static void test_slaed2_basic(void) {
    TEST_SUITE("slaed2_ basic");

    TEST_CASE("Rejects invalid N1");
    {
        int k = 0;
        int n = 2;
        int n1 = 0;
        float d[2] = {1.0F, 2.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0F;
        float z[2] = {1.0F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float w[2] = {0.0F, 0.0F};
        float q2[2] = {0.0F, 0.0F};
        int indx[2] = {0, 0};
        int indxc[2] = {0, 0};
        int indxp[2] = {0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        slaed2_(&k, &n, &n1, d, q, &ldq, indxq, &rho, z, dlamda, w, q2, indx, indxc, indxp, coltyp, &info);

        ASSERT_EQ_INT(info, -3, "slaed2 invalid n1");
    }

    TEST_CASE("Fully deflates a tiny update and reorders the basis");
    {
        int k = 0;
        int n = 2;
        int n1 = 1;
        float d[2] = {3.0F, 1.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0e-20F;
        float z[2] = {1.0F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float w[2] = {0.0F, 0.0F};
        float q2[2] = {-1.0F, -1.0F};
        int indx[2] = {0, 0};
        int indxc[2] = {0, 0};
        int indxp[2] = {0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        slaed2_(&k, &n, &n1, d, q, &ldq, indxq, &rho, z, dlamda, w, q2, indx, indxc, indxp, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "slaed2 tiny update info");
        ASSERT_EQ_INT(k, 0, "slaed2 tiny update deflates all roots");
        ASSERT_EQ_FLT(dlamda[0], 1.0F, 1.0e-6F, "slaed2 sorted first eigenvalue");
        ASSERT_EQ_FLT(dlamda[1], 3.0F, 1.0e-6F, "slaed2 sorted second eigenvalue");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0e-6F, "slaed2 sorted first diagonal entry");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0e-6F, "slaed2 sorted second diagonal entry");
        ASSERT_EQ_INT(indx[0], 2, "slaed2 reordered first source index");
        ASSERT_EQ_INT(indx[1], 1, "slaed2 reordered second source index");
        ASSERT_EQ_INT(indxc[0], 1, "slaed2 first compact index");
        ASSERT_EQ_INT(indxc[1], 2, "slaed2 second compact index");
        ASSERT_EQ_INT(indxp[0], 1, "slaed2 first packed index");
        ASSERT_EQ_INT(indxp[1], 2, "slaed2 second packed index");
        ASSERT_EQ_FLT(q[0], 0.0F, 1.0e-6F, "slaed2 reordered q(1,1)");
        ASSERT_EQ_FLT(q[1], 1.0F, 1.0e-6F, "slaed2 reordered q(2,1)");
        ASSERT_EQ_FLT(q[2], 1.0F, 1.0e-6F, "slaed2 reordered q(1,2)");
        ASSERT_EQ_FLT(q[3], 0.0F, 1.0e-6F, "slaed2 reordered q(2,2)");
        ASSERT_EQ_INT(coltyp[0], 0, "slaed2 summary type-1 count");
        ASSERT_EQ_INT(coltyp[1], 0, "slaed2 summary type-2 count");
        ASSERT_EQ_INT(coltyp[2], 0, "slaed2 summary type-3 count");
        ASSERT_EQ_INT(coltyp[3], 2, "slaed2 summary type-4 count");
    }

    TEST_CASE("Retains separated eigenvalues and packs Q2 by column type");
    {
        const float root_half = 0.7071067811865475244F;
        int k = 0;
        int n = 2;
        int n1 = 1;
        float d[2] = {1.0F, 4.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0F;
        float z[2] = {1.0F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float w[2] = {0.0F, 0.0F};
        float q2[2] = {0.0F, 0.0F};
        int indx[2] = {0, 0};
        int indxc[2] = {0, 0};
        int indxp[2] = {0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        slaed2_(&k, &n, &n1, d, q, &ldq, indxq, &rho, z, dlamda, w, q2, indx, indxc, indxp, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "slaed2 separated roots info");
        ASSERT_EQ_INT(k, 2, "slaed2 separated roots keep both eigenvalues");
        ASSERT_EQ_FLT(rho, 2.0F, 1.0e-6F, "slaed2 rescales rho");
        ASSERT_EQ_FLT(z[0], root_half, 1.0e-6F, "slaed2 normalizes first z entry");
        ASSERT_EQ_FLT(z[1], root_half, 1.0e-6F, "slaed2 normalizes second z entry");
        ASSERT_EQ_FLT(dlamda[0], 1.0F, 1.0e-6F, "slaed2 first kept eigenvalue");
        ASSERT_EQ_FLT(dlamda[1], 4.0F, 1.0e-6F, "slaed2 second kept eigenvalue");
        ASSERT_EQ_FLT(w[0], root_half, 1.0e-6F, "slaed2 first secular weight");
        ASSERT_EQ_FLT(w[1], root_half, 1.0e-6F, "slaed2 second secular weight");
        ASSERT_EQ_INT(indx[0], 1, "slaed2 first grouped source index");
        ASSERT_EQ_INT(indx[1], 2, "slaed2 second grouped source index");
        ASSERT_EQ_INT(indxc[0], 1, "slaed2 first compacted column index");
        ASSERT_EQ_INT(indxc[1], 2, "slaed2 second compacted column index");
        ASSERT_EQ_INT(indxp[0], 1, "slaed2 first nondeflated source");
        ASSERT_EQ_INT(indxp[1], 2, "slaed2 second nondeflated source");
        ASSERT_EQ_FLT(q2[0], 1.0F, 1.0e-6F, "slaed2 packed top block vector");
        ASSERT_EQ_FLT(q2[1], 1.0F, 1.0e-6F, "slaed2 packed bottom block vector");
        ASSERT_EQ_INT(coltyp[0], 1, "slaed2 summary type-1 count after packing");
        ASSERT_EQ_INT(coltyp[1], 0, "slaed2 summary type-2 count after packing");
        ASSERT_EQ_INT(coltyp[2], 1, "slaed2 summary type-3 count after packing");
        ASSERT_EQ_INT(coltyp[3], 0, "slaed2 summary type-4 count after packing");
    }
}

int main(void) {
    srand(42);
    test_slaed2_basic();
    print_test_summary("slaed2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
