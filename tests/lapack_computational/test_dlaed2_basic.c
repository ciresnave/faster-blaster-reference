/* Focused tests for dlaed2_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlaed2_(int *k, int *n, int *n1, double *d, double *q, int *ldq, int *indxq, double *rho, double *z,
                    double *dlamda, double *w, double *q2, int *indx, int *indxc, int *indxp, int *coltyp, int *info);

static void test_dlaed2_basic(void) {
    TEST_SUITE("dlaed2_ basic");

    TEST_CASE("Rejects invalid N1");
    {
        int k = 0;
        int n = 2;
        int n1 = 0;
        double d[2] = {1.0, 2.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0;
        double z[2] = {1.0, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double w[2] = {0.0, 0.0};
        double q2[2] = {0.0, 0.0};
        int indx[2] = {0, 0};
        int indxc[2] = {0, 0};
        int indxp[2] = {0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        dlaed2_(&k, &n, &n1, d, q, &ldq, indxq, &rho, z, dlamda, w, q2, indx, indxc, indxp, coltyp, &info);

        ASSERT_EQ_INT(info, -3, "dlaed2 invalid n1");
    }

    TEST_CASE("Fully deflates a tiny update and reorders the basis");
    {
        int k = 0;
        int n = 2;
        int n1 = 1;
        double d[2] = {3.0, 1.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0e-20;
        double z[2] = {1.0, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double w[2] = {0.0, 0.0};
        double q2[2] = {-1.0, -1.0};
        int indx[2] = {0, 0};
        int indxc[2] = {0, 0};
        int indxp[2] = {0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        dlaed2_(&k, &n, &n1, d, q, &ldq, indxq, &rho, z, dlamda, w, q2, indx, indxc, indxp, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "dlaed2 tiny update info");
        ASSERT_EQ_INT(k, 0, "dlaed2 tiny update deflates all roots");
        ASSERT_EQ_DBL(dlamda[0], 1.0, 1.0e-12, "dlaed2 sorted first eigenvalue");
        ASSERT_EQ_DBL(dlamda[1], 3.0, 1.0e-12, "dlaed2 sorted second eigenvalue");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0e-12, "dlaed2 sorted first diagonal entry");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0e-12, "dlaed2 sorted second diagonal entry");
        ASSERT_EQ_INT(indx[0], 2, "dlaed2 reordered first source index");
        ASSERT_EQ_INT(indx[1], 1, "dlaed2 reordered second source index");
        ASSERT_EQ_INT(indxc[0], 1, "dlaed2 first compact index");
        ASSERT_EQ_INT(indxc[1], 2, "dlaed2 second compact index");
        ASSERT_EQ_INT(indxp[0], 1, "dlaed2 first packed index");
        ASSERT_EQ_INT(indxp[1], 2, "dlaed2 second packed index");
        ASSERT_EQ_DBL(q[0], 0.0, 1.0e-12, "dlaed2 reordered q(1,1)");
        ASSERT_EQ_DBL(q[1], 1.0, 1.0e-12, "dlaed2 reordered q(2,1)");
        ASSERT_EQ_DBL(q[2], 1.0, 1.0e-12, "dlaed2 reordered q(1,2)");
        ASSERT_EQ_DBL(q[3], 0.0, 1.0e-12, "dlaed2 reordered q(2,2)");
        ASSERT_EQ_INT(coltyp[0], 0, "dlaed2 summary type-1 count");
        ASSERT_EQ_INT(coltyp[1], 0, "dlaed2 summary type-2 count");
        ASSERT_EQ_INT(coltyp[2], 0, "dlaed2 summary type-3 count");
        ASSERT_EQ_INT(coltyp[3], 2, "dlaed2 summary type-4 count");
    }

    TEST_CASE("Retains separated eigenvalues and packs Q2 by column type");
    {
        const double root_half = 0.7071067811865475244;
        int k = 0;
        int n = 2;
        int n1 = 1;
        double d[2] = {1.0, 4.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0;
        double z[2] = {1.0, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double w[2] = {0.0, 0.0};
        double q2[2] = {0.0, 0.0};
        int indx[2] = {0, 0};
        int indxc[2] = {0, 0};
        int indxp[2] = {0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        dlaed2_(&k, &n, &n1, d, q, &ldq, indxq, &rho, z, dlamda, w, q2, indx, indxc, indxp, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "dlaed2 separated roots info");
        ASSERT_EQ_INT(k, 2, "dlaed2 separated roots keep both eigenvalues");
        ASSERT_EQ_DBL(rho, 2.0, 1.0e-12, "dlaed2 rescales rho");
        ASSERT_EQ_DBL(z[0], root_half, 1.0e-12, "dlaed2 normalizes first z entry");
        ASSERT_EQ_DBL(z[1], root_half, 1.0e-12, "dlaed2 normalizes second z entry");
        ASSERT_EQ_DBL(dlamda[0], 1.0, 1.0e-12, "dlaed2 first kept eigenvalue");
        ASSERT_EQ_DBL(dlamda[1], 4.0, 1.0e-12, "dlaed2 second kept eigenvalue");
        ASSERT_EQ_DBL(w[0], root_half, 1.0e-12, "dlaed2 first secular weight");
        ASSERT_EQ_DBL(w[1], root_half, 1.0e-12, "dlaed2 second secular weight");
        ASSERT_EQ_INT(indx[0], 1, "dlaed2 first grouped source index");
        ASSERT_EQ_INT(indx[1], 2, "dlaed2 second grouped source index");
        ASSERT_EQ_INT(indxc[0], 1, "dlaed2 first compacted column index");
        ASSERT_EQ_INT(indxc[1], 2, "dlaed2 second compacted column index");
        ASSERT_EQ_INT(indxp[0], 1, "dlaed2 first nondeflated source");
        ASSERT_EQ_INT(indxp[1], 2, "dlaed2 second nondeflated source");
        ASSERT_EQ_DBL(q2[0], 1.0, 1.0e-12, "dlaed2 packed top block vector");
        ASSERT_EQ_DBL(q2[1], 1.0, 1.0e-12, "dlaed2 packed bottom block vector");
        ASSERT_EQ_INT(coltyp[0], 1, "dlaed2 summary type-1 count after packing");
        ASSERT_EQ_INT(coltyp[1], 0, "dlaed2 summary type-2 count after packing");
        ASSERT_EQ_INT(coltyp[2], 1, "dlaed2 summary type-3 count after packing");
        ASSERT_EQ_INT(coltyp[3], 0, "dlaed2 summary type-4 count after packing");
    }
}

int main(void) {
    srand(42);
    test_dlaed2_basic();
    print_test_summary("dlaed2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
