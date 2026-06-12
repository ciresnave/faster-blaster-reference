/* Test for dlarge_ */
#include "../test_common.h"

extern void dlarge_(int *n, double *a, int *lda, int *iseed, double *work, int *info);
extern void dlarnv_(int *idist, int *iseed, int *n, double *x);

static void copy_seed4(int dst[4], const int src[4]) {
    for (int index = 0; index < 4; ++index) {
        dst[index] = src[index];
    }
}

static double reference_nrm2_double(int n, const double *x) {
    double sum = 0.0;

    for (int index = 0; index < n; ++index) {
        sum += x[index] * x[index];
    }

    return sqrt(sum);
}

static void reference_dlarge(int n, double *a, int lda, int *iseed, double *work) {
    int idist = 3;

    for (int row = n - 1; row >= 0; --row) {
        double tau = 0.0;
        int rows = n - row;
        double *vector = work;
        double *temp = work + n;

        dlarnv_(&idist, iseed, &rows, vector);

        {
            double wn = reference_nrm2_double(rows, vector);
            double wa = copysign(wn, vector[0]);

            if (wn != 0.0) {
                double wb = vector[0] + wa;

                for (int index = 1; index < rows; ++index) {
                    vector[index] /= wb;
                }

                vector[0] = 1.0;
                tau = wb / wa;
            }
        }

        for (int column = 0; column < n; ++column) {
            double sum = 0.0;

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
            double sum = 0.0;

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

static void test_dlarge_basic(void) {
    TEST_SUITE("dlarge_ basic");

    TEST_CASE("Applies the seeded orthogonal similarity transform");
    {
        int n = 3;
        int lda = 4;
        int info = 0;
        int seed[4] = {1, 2, 3, 5};
        int expected_seed[4];
        double a[12] = {1.0, 2.0, 3.0, 91.0, 4.0, 5.0, 6.0, 92.0, 7.0, 8.0, 10.0, 93.0};
        double expected[12];
        double work[6] = {0.0};
        double expected_work[6] = {0.0};

        memcpy(expected, a, sizeof(a));
        copy_seed4(expected_seed, seed);
        reference_dlarge(n, expected, lda, expected_seed, expected_work);

        dlarge_(&n, a, &lda, seed, work, &info);

        ASSERT_EQ_INT(info, 0, "dlarge info");

        for (int column = 0; column < n; ++column) {
            for (int row = 0; row < n; ++row) {
                char message[64];
                snprintf(message, sizeof(message), "dlarge A(%d,%d)", row, column);
                ASSERT_EQ_DBL(a[row + (column * lda)], expected[row + (column * lda)], 1.0E-12, message);
            }
        }

        ASSERT_EQ_DBL(a[3], 91.0, 1.0E-12, "padding col0 preserved");
        ASSERT_EQ_DBL(a[7], 92.0, 1.0E-12, "padding col1 preserved");
        ASSERT_EQ_DBL(a[11], 93.0, 1.0E-12, "padding col2 preserved");

        for (int index = 0; index < 4; ++index) {
            char message[64];
            snprintf(message, sizeof(message), "dlarge seed[%d]", index);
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
        double a[1] = {5.0};
        double work[2] = {1.0, 2.0};

        copy_seed4(original_seed, seed);
        dlarge_(&n, a, &lda, seed, work, &info);

        ASSERT_EQ_INT(info, 0, "dlarge n=0 info");
        ASSERT_EQ_DBL(a[0], 5.0, 1.0E-12, "dlarge n=0 matrix unchanged");

        for (int index = 0; index < 4; ++index) {
            char message[64];
            snprintf(message, sizeof(message), "dlarge n=0 seed[%d]", index);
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
        double a[2] = {7.0, 9.0};
        double work[2] = {0.0, 0.0};

        copy_seed4(original_seed, seed);
        dlarge_(&n, a, &lda, seed, work, &info);
        ASSERT_EQ_INT(info, -1, "dlarge invalid n");
        ASSERT_EQ_DBL(a[0], 7.0, 1.0E-12, "invalid n leaves matrix unchanged");

        for (int index = 0; index < 4; ++index) {
            char message[64];
            snprintf(message, sizeof(message), "dlarge invalid n seed[%d]", index);
            ASSERT_EQ_INT(seed[index], original_seed[index], message);
        }

        n = 2;
        lda = 1;
        info = 0;
        dlarge_(&n, a, &lda, seed, work, &info);
        ASSERT_EQ_INT(info, -3, "dlarge invalid lda");
    }
}

int main(void) {
    srand(42);
    test_dlarge_basic();
    print_test_summary("dlarge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
