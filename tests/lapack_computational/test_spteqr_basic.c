/* Tests for spteqr_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void spteqr_(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info);

static void assert_column_normalized(const float *z, int ldz, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];

    for (int row = 0; row < 2; row++) {
        const float value = z[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 1.0E-4F, message);
}

static void assert_columns_orthogonal(const float *z, int ldz, const char *label) {
    float dot = 0.0F;

    for (int row = 0; row < 2; row++) {
        dot += z[row] * z[row + ldz];
    }

    ASSERT_EQ_FLT(dot, 0.0F, 1.0E-4F, label);
}

static void assert_eigenpair_residual_2x2(const float *matrix, const float *vector, float eigenvalue,
                                          const char *label) {
    const float residual0 = (matrix[0] * vector[0]) + (matrix[1] * vector[1]) - (eigenvalue * vector[0]);
    const float residual1 = (matrix[2] * vector[0]) + (matrix[3] * vector[1]) - (eigenvalue * vector[1]);
    char msg0[128];
    char msg1[128];

    snprintf(msg0, sizeof(msg0), "%s residual row 0", label);
    snprintf(msg1, sizeof(msg1), "%s residual row 1", label);
    ASSERT_EQ_FLT(residual0, 0.0F, 1.0E-4F, msg0);
    ASSERT_EQ_FLT(residual1, 0.0F, 1.0E-4F, msg1);
}

static void test_spteqr_basic(void) {
    TEST_SUITE("spteqr_ basic");

    TEST_CASE("Invalid compz returns argument error");
    {
        char compz = 'X';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        float work[8] = {0.0F};
        int info = 0;

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -1, "spteqr_ rejects invalid compz");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char compz = 'N';
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[4] = {0.0F};
        int info = 0;

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -2, "spteqr_ rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[2] = {0.0F, 0.0F};
        int ldz = 1;
        float work[8] = {0.0F};
        int info = 0;

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -6, "spteqr_ validates ldz");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char compz = 'N';
        int n = 0;
        float d[1] = {123.0F};
        float e[1] = {456.0F};
        float z[1] = {789.0F};
        int ldz = 1;
        float work[4] = {0.0F};
        int info = -9;

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "spteqr_ n=0 info");
    }

    TEST_CASE("Non positive definite input reports leading minor failure");
    {
        char compz = 'N';
        int n = 2;
        float d[2] = {1.0F, 1.0F};
        float e[1] = {2.0F};
        float z[4] = {0.0F};
        int ldz = 1;
        float work[8] = {0.0F};
        int info = 0;

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 2, "spteqr_ reports failing leading principal minor");
    }

    TEST_CASE("COMPZ N computes descending eigenvalues");
    {
        char compz = 'N';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[8] = {0.0F};
        int info = 0;

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "spteqr_ eigenvalue-only info");
        ASSERT_EQ_FLT(d[0], 3.0F, 1.0E-4F, "spteqr_ largest eigenvalue first");
        ASSERT_EQ_FLT(d[1], 1.0F, 1.0E-4F, "spteqr_ second eigenvalue");
        ASSERT_EQ_FLT(e[0], 0.0F, 1.0E-5F, "spteqr_ destroys offdiagonal on success");
    }

    TEST_CASE("COMPZ I returns orthonormal eigenvectors of tridiagonal matrix");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldz = 2;
        float work[8] = {0.0F};
        int info = 0;
        const float matrix[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        float vector0[2] = {0.0F, 0.0F};
        float vector1[2] = {0.0F, 0.0F};

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "spteqr_ compz I info");
        ASSERT_EQ_FLT(d[0], 3.0F, 1.0E-4F, "spteqr_ compz I lambda 0");
        ASSERT_EQ_FLT(d[1], 1.0F, 1.0E-4F, "spteqr_ compz I lambda 1");

        vector0[0] = z[0];
        vector0[1] = z[1];
        vector1[0] = z[2];
        vector1[1] = z[3];
        assert_column_normalized(z, ldz, 0, "spteqr_ compz I");
        assert_column_normalized(z, ldz, 1, "spteqr_ compz I");
        assert_columns_orthogonal(z, ldz, "spteqr_ compz I orthogonal columns");
        assert_eigenpair_residual_2x2(matrix, vector0, d[0], "spteqr_ compz I pair 0");
        assert_eigenpair_residual_2x2(matrix, vector1, d[1], "spteqr_ compz I pair 1");
    }

    TEST_CASE("COMPZ V propagates eigenvectors through input orthogonal basis");
    {
        char compz = 'V';
        int n = 2;
        float d[2] = {2.0F, 3.0F};
        float e[1] = {1.0F};
        float z[4] = {0.0F, 1.0F, 1.0F, 0.0F};
        int ldz = 2;
        float work[8] = {0.0F};
        int info = 0;
        const float original_matrix[4] = {3.0F, 1.0F, 1.0F, 2.0F};
        const float expected_large = 0.5F * (5.0F + sqrtf(5.0F));
        const float expected_small = 0.5F * (5.0F - sqrtf(5.0F));
        float vector0[2] = {0.0F, 0.0F};
        float vector1[2] = {0.0F, 0.0F};

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "spteqr_ compz V info");
        ASSERT_EQ_FLT(d[0], expected_large, 1.0E-4F, "spteqr_ compz V lambda 0");
        ASSERT_EQ_FLT(d[1], expected_small, 1.0E-4F, "spteqr_ compz V lambda 1");

        vector0[0] = z[0];
        vector0[1] = z[1];
        vector1[0] = z[2];
        vector1[1] = z[3];
        assert_column_normalized(z, ldz, 0, "spteqr_ compz V");
        assert_column_normalized(z, ldz, 1, "spteqr_ compz V");
        assert_columns_orthogonal(z, ldz, "spteqr_ compz V orthogonal columns");
        assert_eigenpair_residual_2x2(original_matrix, vector0, d[0], "spteqr_ compz V pair 0");
        assert_eigenpair_residual_2x2(original_matrix, vector1, d[1], "spteqr_ compz V pair 1");
    }
}

int main(void) {
    srand(42);
    test_spteqr_basic();
    print_test_summary("spteqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
