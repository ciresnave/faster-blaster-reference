/* Focused tests for dlaed9_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlaed9_(int *k, int *kstart, int *kstop, int *n, double *d, double *q, int *ldq, double *rho,
                    double *dlamda, double *w, double *s, int *lds, int *info);

static double fb_test_dlaed9_vector_norm(const double *vector, int count) {
    double sum = 0.0;

    for (int index = 0; index < count; ++index) {
        sum += vector[index] * vector[index];
    }

    return sqrt(sum);
}

static double fb_test_dlaed9_residual_norm(const double *diagonal, double rho, const double *update,
                                           const double *vector, int count, double eigenvalue) {
    double residual[3] = {0.0, 0.0, 0.0};
    double projection = 0.0;

    for (int index = 0; index < count; ++index) {
        projection += update[index] * vector[index];
    }
    for (int index = 0; index < count; ++index) {
        residual[index] = ((diagonal[index] - eigenvalue) * vector[index]) + (rho * update[index] * projection);
    }

    return fb_test_dlaed9_vector_norm(residual, count);
}

static void test_dlaed9_basic(void) {
    TEST_SUITE("dlaed9_ basic");

    TEST_CASE("Rejects LDQ smaller than K");
    {
        int k = 2;
        int kstart = 1;
        int kstop = 2;
        int n = 2;
        double d[2] = {0.0, 0.0};
        double q[2] = {0.0, 0.0};
        int ldq = 1;
        double rho = 1.0;
        double dlamda[2] = {1.0, 2.0};
        double w[2] = {0.5, 0.25};
        double s[4] = {0.0, 0.0, 0.0, 0.0};
        int lds = 2;
        int info = 0;

        dlaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, -7, "dlaed9 invalid ldq");
    }

    TEST_CASE("Rejects LDS smaller than K");
    {
        int k = 2;
        int kstart = 1;
        int kstop = 2;
        int n = 2;
        double d[2] = {0.0, 0.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        double rho = 1.0;
        double dlamda[2] = {1.0, 2.0};
        double w[2] = {0.5, 0.25};
        double s[2] = {0.0, 0.0};
        int lds = 1;
        int info = 0;

        dlaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, -12, "dlaed9 invalid lds");
    }

    TEST_CASE("Solves the single-root case with the restored Q and S arguments");
    {
        int k = 1;
        int kstart = 1;
        int kstop = 1;
        int n = 1;
        double d[1] = {0.0};
        double q[1] = {0.0};
        int ldq = 1;
        double rho = 0.5;
        double dlamda[1] = {2.0};
        double w[1] = {3.0};
        double s[1] = {0.0};
        int lds = 1;
        int info = 0;

        dlaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, 0, "dlaed9 single-root info");
        ASSERT_EQ_DBL(d[0], 6.5, 1.0e-12, "dlaed9 single-root eigenvalue");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0e-12, "dlaed9 single-root q workspace");
        ASSERT_EQ_DBL(s[0], 1.0, 1.0e-12, "dlaed9 single-root eigenvector");
    }

    TEST_CASE("Returns normalized eigenvectors for a three-way secular update");
    {
        int k = 3;
        int kstart = 1;
        int kstop = 3;
        int n = 3;
        double d[3] = {0.0, 0.0, 0.0};
        double q[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int ldq = 3;
        double rho = 0.75;
        double dlamda[3] = {1.0, 2.5, 5.0};
        double w[3] = {0.6, -0.5, 0.3};
        double original_dlamda[3] = {1.0, 2.5, 5.0};
        double original_w[3] = {0.6, -0.5, 0.3};
        double s[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int lds = 3;
        int info = 0;

        dlaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, 0, "dlaed9 three-way info");
        ASSERT_TRUE(d[0] < d[1] && d[1] < d[2], "dlaed9 eigenvalues are ordered");
        for (int column = 0; column < k; ++column) {
            size_t base = (size_t)column * (size_t)lds;
            double vector[3] = {s[base], s[base + 1], s[base + 2]};
            double norm = fb_test_dlaed9_vector_norm(vector, k);
            double residual = fb_test_dlaed9_residual_norm(original_dlamda, rho, original_w, vector, k, d[column]);

            ASSERT_EQ_DBL(norm, 1.0, 1.0e-10, "dlaed9 eigenvector normalized");
            ASSERT_TRUE(residual < 1.0e-10, "dlaed9 eigenvector satisfies secular update");
        }
    }
}

int main(void) {
    srand(42);
    test_dlaed9_basic();
    print_test_summary("dlaed9_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
