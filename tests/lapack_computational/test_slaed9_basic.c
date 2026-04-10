/* Focused tests for slaed9_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slaed9_(int *k, int *kstart, int *kstop, int *n, float *d, float *q, int *ldq, float *rho, float *dlamda,
                    float *w, float *s, int *lds, int *info);

static float fb_test_slaed9_vector_norm(const float *vector, int count) {
    float sum = 0.0F;

    for (int index = 0; index < count; ++index) {
        sum += vector[index] * vector[index];
    }

    return sqrtf(sum);
}

static float fb_test_slaed9_residual_norm(const float *diagonal, float rho, const float *update, const float *vector,
                                          int count, float eigenvalue) {
    float residual[3] = {0.0F, 0.0F, 0.0F};
    float projection = 0.0F;

    for (int index = 0; index < count; ++index) {
        projection += update[index] * vector[index];
    }
    for (int index = 0; index < count; ++index) {
        residual[index] = ((diagonal[index] - eigenvalue) * vector[index]) + (rho * update[index] * projection);
    }

    return fb_test_slaed9_vector_norm(residual, count);
}

static void test_slaed9_basic(void) {
    TEST_SUITE("slaed9_ basic");

    TEST_CASE("Rejects LDQ smaller than K");
    {
        int k = 2;
        int kstart = 1;
        int kstop = 2;
        int n = 2;
        float d[2] = {0.0F, 0.0F};
        float q[2] = {0.0F, 0.0F};
        int ldq = 1;
        float rho = 1.0F;
        float dlamda[2] = {1.0F, 2.0F};
        float w[2] = {0.5F, 0.25F};
        float s[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int lds = 2;
        int info = 0;

        slaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, -7, "slaed9 invalid ldq");
    }

    TEST_CASE("Rejects LDS smaller than K");
    {
        int k = 2;
        int kstart = 1;
        int kstop = 2;
        int n = 2;
        float d[2] = {0.0F, 0.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        float rho = 1.0F;
        float dlamda[2] = {1.0F, 2.0F};
        float w[2] = {0.5F, 0.25F};
        float s[2] = {0.0F, 0.0F};
        int lds = 1;
        int info = 0;

        slaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, -12, "slaed9 invalid lds");
    }

    TEST_CASE("Solves the single-root case with the restored Q and S arguments");
    {
        int k = 1;
        int kstart = 1;
        int kstop = 1;
        int n = 1;
        float d[1] = {0.0F};
        float q[1] = {0.0F};
        int ldq = 1;
        float rho = 0.5F;
        float dlamda[1] = {2.0F};
        float w[1] = {3.0F};
        float s[1] = {0.0F};
        int lds = 1;
        int info = 0;

        slaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, 0, "slaed9 single-root info");
        ASSERT_EQ_FLT(d[0], 6.5F, 1.0e-6F, "slaed9 single-root eigenvalue");
        ASSERT_EQ_FLT(q[0], 1.0F, 1.0e-6F, "slaed9 single-root q workspace");
        ASSERT_EQ_FLT(s[0], 1.0F, 1.0e-6F, "slaed9 single-root eigenvector");
    }

    TEST_CASE("Returns normalized eigenvectors for a three-way secular update");
    {
        int k = 3;
        int kstart = 1;
        int kstop = 3;
        int n = 3;
        float d[3] = {0.0F, 0.0F, 0.0F};
        float q[9] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 3;
        float rho = 0.75F;
        float dlamda[3] = {1.0F, 2.5F, 5.0F};
        float w[3] = {0.6F, -0.5F, 0.3F};
        float original_dlamda[3] = {1.0F, 2.5F, 5.0F};
        float original_w[3] = {0.6F, -0.5F, 0.3F};
        float s[9] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int lds = 3;
        int info = 0;

        slaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, 0, "slaed9 three-way info");
        ASSERT_TRUE(d[0] < d[1] && d[1] < d[2], "slaed9 eigenvalues are ordered");
        for (int column = 0; column < k; ++column) {
            size_t base = (size_t)column * (size_t)lds;
            float vector[3] = {s[base], s[base + 1], s[base + 2]};
            float norm = fb_test_slaed9_vector_norm(vector, k);
            float residual = fb_test_slaed9_residual_norm(original_dlamda, rho, original_w, vector, k, d[column]);

            ASSERT_EQ_FLT(norm, 1.0F, 2.0e-4F, "slaed9 eigenvector normalized");
            ASSERT_TRUE(residual < 5.0e-4F, "slaed9 eigenvector satisfies secular update");
        }
    }
}

int main(void) {
    srand(42);
    test_slaed9_basic();
    print_test_summary("slaed9_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
