/* Test for slarge_ */
#include "../test_common.h"

extern void slarge_(int *n, float *a, int *lda, int *iseed, float *work, int *info);
extern void slarnv_(int *idist, int *iseed, int *n, float *x);

static void copy_seed4(int dst[4], const int src[4]) {
    for (int index = 0; index < 4; ++index) {
        dst[index] = src[index];
    }
}

static float reference_nrm2_float(int n, const float *x) {
    float sum = 0.0F;

    for (int index = 0; index < n; ++index) {
        sum += x[index] * x[index];
    }

    return sqrtf(sum);
}

static void reference_slarge(int n, float *a, int lda, int *iseed, float *work) {
    int idist = 3;

    for (int row = n - 1; row >= 0; --row) {
        float tau = 0.0F;
        int rows = n - row;
        float *vector = work;
        float *temp = work + n;

        slarnv_(&idist, iseed, &rows, vector);

        {
            float wn = reference_nrm2_float(rows, vector);
            float wa = copysignf(wn, vector[0]);

            if (wn != 0.0F) {
                float wb = vector[0] + wa;

                for (int index = 1; index < rows; ++index) {
                    vector[index] /= wb;
                }

                vector[0] = 1.0F;
                tau = wb / wa;
            }
        }

        for (int column = 0; column < n; ++column) {
            float sum = 0.0F;

            for (int offset = 0; offset < rows; ++offset) {
                sum += a[row + offset + (column * lda)] * vector[offset];
            }

            temp[column] = sum;
        }

        for (int column = 0; column < n; ++column) {
            for (int offset = 0; offset < rows; ++offset) {
                a[row + offset + (column * lda)] -= tau * vector[offset] * temp[column];
            }
        }

        for (int current_row = 0; current_row < n; ++current_row) {
            float sum = 0.0F;

            for (int offset = 0; offset < rows; ++offset) {
                sum += a[current_row + ((row + offset) * lda)] * vector[offset];
            }

            temp[current_row] = sum;
        }

        for (int offset = 0; offset < rows; ++offset) {
            for (int current_row = 0; current_row < n; ++current_row) {
                a[current_row + ((row + offset) * lda)] -= tau * temp[current_row] * vector[offset];
            }
        }
    }
}

static void test_slarge_basic(void) {
    TEST_SUITE("slarge_ basic");

    TEST_CASE("Applies the seeded orthogonal similarity transform");
    {
        int n = 3;
        int lda = 4;
        int info = 0;
        int seed[4] = {1, 2, 3, 5};
        int expected_seed[4];
        float a[12] = {1.0F, 2.0F, 3.0F, 91.0F, 4.0F, 5.0F, 6.0F, 92.0F, 7.0F, 8.0F, 10.0F, 93.0F};
        float expected[12];
        float work[6] = {0.0F};
        float expected_work[6] = {0.0F};

        memcpy(expected, a, sizeof(a));
        copy_seed4(expected_seed, seed);
        reference_slarge(n, expected, lda, expected_seed, expected_work);

        slarge_(&n, a, &lda, seed, work, &info);

        ASSERT_EQ_INT(info, 0, "slarge info");

        for (int column = 0; column < n; ++column) {
            for (int row = 0; row < n; ++row) {
                char message[64];
                snprintf(message, sizeof(message), "slarge A(%d,%d)", row, column);
                ASSERT_EQ_FLT(a[row + (column * lda)], expected[row + (column * lda)], 1.0E-4F, message);
            }
        }

        ASSERT_EQ_FLT(a[3], 91.0F, 1.0E-6F, "padding col0 preserved");
        ASSERT_EQ_FLT(a[7], 92.0F, 1.0E-6F, "padding col1 preserved");
        ASSERT_EQ_FLT(a[11], 93.0F, 1.0E-6F, "padding col2 preserved");

        for (int index = 0; index < 4; ++index) {
            char message[64];
            snprintf(message, sizeof(message), "slarge seed[%d]", index);
            ASSERT_EQ_INT(seed[index], expected_seed[index], message);
        }
    }

    TEST_CASE("Quick return leaves matrix and seed unchanged when n=0");
    {
        int n = 0;
        int lda = 1;
        int info = -1;
        int seed[4] = {7, 9, 11, 13};
        int original_seed[4];
        float a[1] = {5.0F};
        float work[2] = {1.0F, 2.0F};

        copy_seed4(original_seed, seed);
        slarge_(&n, a, &lda, seed, work, &info);

        ASSERT_EQ_INT(info, 0, "slarge n=0 info");
        ASSERT_EQ_FLT(a[0], 5.0F, 1.0E-6F, "slarge n=0 matrix unchanged");

        for (int index = 0; index < 4; ++index) {
            char message[64];
            snprintf(message, sizeof(message), "slarge n=0 seed[%d]", index);
            ASSERT_EQ_INT(seed[index], original_seed[index], message);
        }
    }

    TEST_CASE("Rejects invalid dimensions");
    {
        int n = -1;
        int lda = 1;
        int info = 0;
        int seed[4] = {1, 3, 5, 7};
        int original_seed[4];
        float a[2] = {7.0F, 9.0F};
        float work[2] = {0.0F, 0.0F};

        copy_seed4(original_seed, seed);
        slarge_(&n, a, &lda, seed, work, &info);
        ASSERT_EQ_INT(info, -1, "slarge invalid n");
        ASSERT_EQ_FLT(a[0], 7.0F, 1.0E-6F, "invalid n leaves matrix unchanged");

        for (int index = 0; index < 4; ++index) {
            char message[64];
            snprintf(message, sizeof(message), "slarge invalid n seed[%d]", index);
            ASSERT_EQ_INT(seed[index], original_seed[index], message);
        }

        n = 2;
        lda = 1;
        info = 0;
        slarge_(&n, a, &lda, seed, work, &info);
        ASSERT_EQ_INT(info, -3, "slarge invalid lda");
    }
}

int main(void) {
    srand(42);
    test_slarge_basic();
    print_test_summary("slarge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
