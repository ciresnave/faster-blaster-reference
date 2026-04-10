#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void csteqr_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float *work, int *info);

static float _Complex make_complex_f(float real, float imag) {
    float _Complex value = 0.0F;
    __real__ value = real;
    __imag__ value = imag;
    return value;
}

static void assert_complex_column_normalized(const float _Complex *z, int ldz, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];

    for (int row = 0; row < 2; row++) {
        const float real = __real__ z[row + (column * ldz)];
        const float imag = __imag__ z[row + (column * ldz)];
        norm_sq += (real * real) + (imag * imag);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 1.0E-4F, message);
}

static void assert_complex_columns_orthogonal(const float _Complex *z, int ldz, const char *label) {
    float dot_real = 0.0F;
    float dot_imag = 0.0F;

    for (int row = 0; row < 2; row++) {
        const float left_real = __real__ z[row];
        const float left_imag = __imag__ z[row];
        const float right_real = __real__ z[row + ldz];
        const float right_imag = __imag__ z[row + ldz];

        dot_real += (left_real * right_real) + (left_imag * right_imag);
        dot_imag += (left_real * right_imag) - (left_imag * right_real);
    }

    ASSERT_EQ_FLT(dot_real, 0.0F, 1.0E-4F, label);
    ASSERT_EQ_FLT(dot_imag, 0.0F, 1.0E-4F, "csteqr orthogonal imag");
}

static void assert_complex_eigenpair_residual_2x2(const float _Complex *matrix, const float _Complex *vector,
                                                  float eigenvalue, const char *label) {
    const float _Complex residual0 = (matrix[0] * vector[0]) + (matrix[1] * vector[1]) - (eigenvalue * vector[0]);
    const float _Complex residual1 = (matrix[2] * vector[0]) + (matrix[3] * vector[1]) - (eigenvalue * vector[1]);
    char message0[128];
    char message1[128];

    snprintf(message0, sizeof(message0), "%s residual row 0 real", label);
    snprintf(message1, sizeof(message1), "%s residual row 1 real", label);
    ASSERT_EQ_FLT(__real__ residual0, 0.0F, 1.0E-4F, message0);
    ASSERT_EQ_FLT(__imag__ residual0, 0.0F, 1.0E-4F, "csteqr residual row 0 imag");
    ASSERT_EQ_FLT(__real__ residual1, 0.0F, 1.0E-4F, message1);
    ASSERT_EQ_FLT(__imag__ residual1, 0.0F, 1.0E-4F, "csteqr residual row 1 imag");
}

static void test_csteqr_basic(void) {
    TEST_SUITE("csteqr_ basic");

    TEST_CASE("Invalid compz returns argument error");
    {
        char compz = 'X';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[4] = {0.0F};
        int ldz = 2;
        float work[8] = {0.0F};
        int info = 0;

        csteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -1, "csteqr rejects invalid compz");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char compz = 'N';
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex z[1] = {0.0F};
        int ldz = 1;
        float work[4] = {0.0F};
        int info = 0;

        csteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -2, "csteqr rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[2] = {0.0F};
        int ldz = 1;
        float work[8] = {0.0F};
        int info = 0;

        csteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -6, "csteqr validates ldz");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char compz = 'N';
        int n = 0;
        float d[1] = {123.0F};
        float e[1] = {456.0F};
        float _Complex z[1] = {789.0F};
        int ldz = 1;
        float work[4] = {0.0F};
        int info = -9;

        csteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "csteqr n=0 info");
    }

    TEST_CASE("COMPZ N computes ascending eigenvalues");
    {
        char compz = 'N';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[1] = {0.0F};
        int ldz = 1;
        float work[8] = {0.0F};
        int info = 0;

        csteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "csteqr eigenvalue-only info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-4F, "csteqr smallest eigenvalue first");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-4F, "csteqr second eigenvalue");
    }

    TEST_CASE("COMPZ I returns orthonormal complex eigenvectors of tridiagonal matrix");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[4] = {0.0F};
        int ldz = 2;
        float work[8] = {0.0F};
        int info = 0;
        const float _Complex matrix[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        float _Complex vector0[2] = {0.0F, 0.0F};
        float _Complex vector1[2] = {0.0F, 0.0F};

        csteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "csteqr compz I info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-4F, "csteqr compz I lambda 0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-4F, "csteqr compz I lambda 1");

        vector0[0] = z[0];
        vector0[1] = z[1];
        vector1[0] = z[2];
        vector1[1] = z[3];
        assert_complex_column_normalized(z, ldz, 0, "csteqr compz I");
        assert_complex_column_normalized(z, ldz, 1, "csteqr compz I");
        assert_complex_columns_orthogonal(z, ldz, "csteqr compz I orthogonal columns");
        ASSERT_EQ_FLT(__imag__ z[0], 0.0F, 1.0E-5F, "csteqr compz I imag 0");
        ASSERT_EQ_FLT(__imag__ z[3], 0.0F, 1.0E-5F, "csteqr compz I imag 1");
        assert_complex_eigenpair_residual_2x2(matrix, vector0, d[0], "csteqr compz I pair 0");
        assert_complex_eigenpair_residual_2x2(matrix, vector1, d[1], "csteqr compz I pair 1");
    }

    TEST_CASE("COMPZ V propagates eigenvectors through complex input basis");
    {
        char compz = 'V';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[4] = {0.0F};
        int ldz = 2;
        float work[8] = {0.0F};
        int info = 0;
        const float _Complex matrix[4] = {2.0F, make_complex_f(0.0F, 1.0F), make_complex_f(0.0F, -1.0F), 2.0F};
        float _Complex vector0[2] = {0.0F, 0.0F};
        float _Complex vector1[2] = {0.0F, 0.0F};

        z[0] = make_complex_f(0.0F, 1.0F);
        z[3] = 1.0F;

        csteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "csteqr compz V info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-4F, "csteqr compz V lambda 0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-4F, "csteqr compz V lambda 1");

        vector0[0] = z[0];
        vector0[1] = z[1];
        vector1[0] = z[2];
        vector1[1] = z[3];
        assert_complex_column_normalized(z, ldz, 0, "csteqr compz V");
        assert_complex_column_normalized(z, ldz, 1, "csteqr compz V");
        assert_complex_columns_orthogonal(z, ldz, "csteqr compz V orthogonal columns");
        assert_complex_eigenpair_residual_2x2(matrix, vector0, d[0], "csteqr compz V pair 0");
        assert_complex_eigenpair_residual_2x2(matrix, vector1, d[1], "csteqr compz V pair 1");
    }
}

int main(void) {
    srand(42);
    test_csteqr_basic();
    print_test_summary("csteqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
