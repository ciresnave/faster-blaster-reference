#include "../test_common.h"
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef GELSY_LABEL
#error "GELSY_LABEL must be defined before including gelsy_complex_test_template.h"
#endif

#ifndef GELSY_TYPE
#error "GELSY_TYPE must be defined before including gelsy_complex_test_template.h"
#endif

#ifndef GELSY_CALL
#error "GELSY_CALL must be defined before including gelsy_complex_test_template.h"
#endif

#ifndef GELSY_ASSERT_VALUE_EQ
#error "GELSY_ASSERT_VALUE_EQ must be defined before including gelsy_complex_test_template.h"
#endif

static double gelsy_complex_residual_threshold(void) {
    return (sizeof(GELSY_REAL_TYPE) == sizeof(float)) ? 1.0e-4 : 1.0e-11;
}

typedef struct {
    uint32_t state;
} gelsy_complex_lcg_t;

static void gelsy_complex_lcg_seed(gelsy_complex_lcg_t *rng, uint32_t seed) {
    rng->state = seed | 1u;
}

static uint32_t gelsy_complex_lcg_next(gelsy_complex_lcg_t *rng) {
    rng->state = rng->state * 1664525u + 1013904223u;
    return rng->state;
}

static double gelsy_complex_lcg_normal(gelsy_complex_lcg_t *rng, double mean, double stddev) {
    double u1 = ((double)(gelsy_complex_lcg_next(rng) + 1u)) / ((double)0x100000000ULL);
    double u2 = ((double)(gelsy_complex_lcg_next(rng))) / ((double)0xffffffffu);
    double z = sqrt(-2.0 * log(u1)) * cos(2.0 * 3.14159265358979323846 * u2);

    return mean + stddev * z;
}

static uint32_t gelsy_complex_seed(int case_index) {
    return 0x7b1dc6a1u ^ ((uint32_t)(case_index + 1) * 0x27d4eb2du) ^
           ((uint32_t)sizeof(GELSY_REAL_TYPE) * 0x10001u);
}

static double gelsy_complex_abs2(GELSY_TYPE value) {
    double real_part = (double)__real__ value;
    double imag_part = (double)__imag__ value;

    return real_part * real_part + imag_part * imag_part;
}

static void gelsy_complex_fill_random_square_case(GELSY_TYPE *a, size_t a_count,
                                                  GELSY_TYPE *b, size_t b_count,
                                                  uint32_t seed) {
    gelsy_complex_lcg_t rng;

    gelsy_complex_lcg_seed(&rng, seed);
    for (size_t index = 0; index < a_count; ++index) {
        a[index] = GELSY_VALUE(gelsy_complex_lcg_normal(&rng, 0.0, 1.0),
                               gelsy_complex_lcg_normal(&rng, 0.0, 1.0));
    }
    for (size_t index = 0; index < b_count; ++index) {
        b[index] = GELSY_VALUE(gelsy_complex_lcg_normal(&rng, 0.0, 1.0),
                               gelsy_complex_lcg_normal(&rng, 0.0, 1.0));
    }
}

static double gelsy_complex_compute_residual(const GELSY_TYPE *a, int m, int n, int lda,
                                             const GELSY_TYPE *b, int ldb,
                                             const GELSY_TYPE *x, int ldx, int nrhs) {
    double a_norm2 = 0.0;
    double b_norm2 = 0.0;
    double x_norm2 = 0.0;
    double residual_norm2 = 0.0;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            a_norm2 += gelsy_complex_abs2(a[(size_t)row + (size_t)col * (size_t)lda]);
        }
    }

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < m; ++row) {
            b_norm2 += gelsy_complex_abs2(b[(size_t)row + (size_t)rhs * (size_t)ldb]);
        }
    }

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x_norm2 += gelsy_complex_abs2(x[(size_t)row + (size_t)rhs * (size_t)ldx]);
        }
    }

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < m; ++row) {
            GELSY_TYPE residual_entry = b[(size_t)row + (size_t)rhs * (size_t)ldb];

            for (int col = 0; col < n; ++col) {
                residual_entry -= a[(size_t)row + (size_t)col * (size_t)lda] *
                                  x[(size_t)col + (size_t)rhs * (size_t)ldx];
            }
            residual_norm2 += gelsy_complex_abs2(residual_entry);
        }
    }

    double denom = sqrt(a_norm2) * sqrt(x_norm2) + sqrt(b_norm2);

    if (denom == 0.0) {
        denom = 1.0;
    }
    return sqrt(residual_norm2) / denom;
}

static void gelsy_complex_run_randomized_square_case(int case_index) {
    int m = 128;
    int n = 128;
    int nrhs = 8;
    int lda = 128;
    int ldb = 128;
    int rank = -1;
    int lwork = -1;
    int info = -1;
    size_t matrix_elems = (size_t)lda * (size_t)n;
    size_t rhs_elems = (size_t)ldb * (size_t)nrhs;
    uint32_t seed = gelsy_complex_seed(case_index);
    GELSY_TYPE *a_original = (GELSY_TYPE *)calloc(matrix_elems, sizeof(GELSY_TYPE));
    GELSY_TYPE *a_query = (GELSY_TYPE *)calloc(matrix_elems, sizeof(GELSY_TYPE));
    GELSY_TYPE *a = (GELSY_TYPE *)calloc(matrix_elems, sizeof(GELSY_TYPE));
    GELSY_TYPE *b_original = (GELSY_TYPE *)calloc(rhs_elems, sizeof(GELSY_TYPE));
    GELSY_TYPE *b_query = (GELSY_TYPE *)calloc(rhs_elems, sizeof(GELSY_TYPE));
    GELSY_TYPE *b = (GELSY_TYPE *)calloc(rhs_elems, sizeof(GELSY_TYPE));
    GELSY_TYPE work_query[1] = {GELSY_VALUE(0.0, 0.0)};
    GELSY_REAL_TYPE rwork_query[1] = {(GELSY_REAL_TYPE)0.0};
    GELSY_TYPE *work = NULL;
    GELSY_REAL_TYPE *rwork = NULL;
    int *jpvt = (int *)calloc((size_t)n, sizeof(int));
    char label[160];

    snprintf(label, sizeof(label), "%s randomized case %d A allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(a_original != NULL, label);
    snprintf(label, sizeof(label), "%s randomized case %d A query allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(a_query != NULL, label);
    snprintf(label, sizeof(label), "%s randomized case %d A work allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(a != NULL, label);
    snprintf(label, sizeof(label), "%s randomized case %d B allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(b_original != NULL, label);
    snprintf(label, sizeof(label), "%s randomized case %d B query allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(b_query != NULL, label);
    snprintf(label, sizeof(label), "%s randomized case %d B work allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(b != NULL, label);
    snprintf(label, sizeof(label), "%s randomized case %d jpvt allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(jpvt != NULL, label);
    if (a_original == NULL || a_query == NULL || a == NULL || b_original == NULL || b_query == NULL || b == NULL ||
        jpvt == NULL) {
        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(jpvt);
        return;
    }

    gelsy_complex_fill_random_square_case(a_original, matrix_elems, b_original, rhs_elems, seed);
    memcpy(a_query, a_original, matrix_elems * sizeof(GELSY_TYPE));
    memcpy(a, a_original, matrix_elems * sizeof(GELSY_TYPE));
    memcpy(b_query, b_original, rhs_elems * sizeof(GELSY_TYPE));
    memcpy(b, b_original, rhs_elems * sizeof(GELSY_TYPE));

    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    GELSY_CALL(&m, &n, &nrhs, a_query, &lda, b_query, &ldb, jpvt, &rcond, &rank, work_query, &lwork, rwork_query,
               &info);

    snprintf(label, sizeof(label), "%s randomized case %d query info", GELSY_LABEL, case_index);
    ASSERT_EQ_INT(info, 0, label);

    lwork = (int)ceil((double)GELSY_QUERY_VALUE(work_query));
    if (lwork < 1) {
        lwork = 1;
    }
    work = (GELSY_TYPE *)calloc((size_t)lwork, sizeof(GELSY_TYPE));

    int lrwork = ((double)rwork_query[0] > 1.0) ? (int)ceil((double)rwork_query[0]) : (2 * n);
    if (lrwork < 1) {
        lrwork = 1;
    }
    rwork = (GELSY_REAL_TYPE *)calloc((size_t)lrwork, sizeof(GELSY_REAL_TYPE));

    snprintf(label, sizeof(label), "%s randomized case %d work allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(work != NULL, label);
    snprintf(label, sizeof(label), "%s randomized case %d rwork allocation", GELSY_LABEL, case_index);
    ASSERT_TRUE(rwork != NULL, label);
    if (work == NULL || rwork == NULL) {
        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(work);
        free(rwork);
        free(jpvt);
        return;
    }

    memset(jpvt, 0, (size_t)n * sizeof(int));
    rank = -1;
    info = -1;
    rcond = (GELSY_REAL_TYPE)-1;
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);

    snprintf(label, sizeof(label), "%s randomized case %d info", GELSY_LABEL, case_index);
    ASSERT_EQ_INT(info, 0, label);
    snprintf(label, sizeof(label), "%s randomized case %d rank", GELSY_LABEL, case_index);
    ASSERT_EQ_INT(rank, n, label);

    double residual = gelsy_complex_compute_residual(a_original, m, n, lda, b_original, ldb, b, ldb, nrhs);

    snprintf(label, sizeof(label), "%s randomized case %d residual %.6e <= %.6e", GELSY_LABEL, case_index,
             residual, gelsy_complex_residual_threshold());
    ASSERT_TRUE(residual <= gelsy_complex_residual_threshold(), label);

    free(a_original);
    free(a_query);
    free(a);
    free(b_original);
    free(b_query);
    free(b);
    free(work);
    free(rwork);
    free(jpvt);
}

static void GELSY_TEST_INVALID_M(void) {
    int m = -1;
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int jpvt[1] = {0};
    GELSY_TYPE a[1] = {0};
    GELSY_TYPE b[1] = {0};
    GELSY_TYPE work[16] = {0};
    GELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 16;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": negative m is rejected");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -1, GELSY_LABEL " should reject negative m with info=-1");
}

static void GELSY_TEST_INVALID_N(void) {
    int m = 1;
    int n = -1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int jpvt[1] = {0};
    GELSY_TYPE a[1] = {0};
    GELSY_TYPE b[1] = {0};
    GELSY_TYPE work[16] = {0};
    GELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 16;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": negative n is rejected");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -2, GELSY_LABEL " should reject negative n with info=-2");
}

static void GELSY_TEST_INVALID_LDA(void) {
    int m = 2;
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 2;
    int jpvt[1] = {0};
    GELSY_TYPE a[2] = {0};
    GELSY_TYPE b[2] = {0};
    GELSY_TYPE work[16] = {0};
    GELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 16;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": short lda is rejected");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -5, GELSY_LABEL " should reject short lda with info=-5");
}

static void GELSY_TEST_INVALID_LDB(void) {
    int m = 1;
    int n = 2;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int jpvt[2] = {0, 0};
    GELSY_TYPE a[2] = {0};
    GELSY_TYPE b[2] = {0};
    GELSY_TYPE work[16] = {0};
    GELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 16;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": short ldb is rejected");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -7, GELSY_LABEL " should reject short ldb with info=-7");
}

static void GELSY_TEST_INVALID_LWORK(void) {
    int m = 1;
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int jpvt[1] = {0};
    GELSY_TYPE a[1] = {0};
    GELSY_TYPE b[1] = {0};
    GELSY_TYPE work[1] = {0};
    GELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 0;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": short lwork is rejected");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -12, GELSY_LABEL " should reject short lwork with info=-12");
}

static void GELSY_TEST_WORKSPACE_QUERY(void) {
    int m = 2;
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int jpvt[2] = {0, 0};
    GELSY_TYPE a[4] = {0};
    GELSY_TYPE b[2] = {0};
    GELSY_TYPE work[1] = {0};
    GELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = -1;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": workspace query reports positive sizes");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GELSY_LABEL " workspace query should succeed");
    ASSERT_TRUE(GELSY_QUERY_VALUE(work) > (GELSY_REAL_TYPE)0, "workspace query should return a positive size");
}

static void GELSY_TEST_ZERO_SIZE(void) {
    int m = 0;
    int n = 0;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int jpvt[1] = {0};
    GELSY_TYPE a[1] = {0};
    GELSY_TYPE b[1] = {GELSY_VALUE(7.0, 0.0)};
    GELSY_TYPE work[1] = {0};
    GELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 1;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": zero-size quick return preserves B");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GELSY_LABEL " zero-size case should succeed");
    ASSERT_EQ_INT(rank, 0, GELSY_LABEL " zero-size case should set rank=0");
    GELSY_ASSERT_VALUE_EQ(b[0], GELSY_VALUE(7.0, 0.0), 1e-6);
}

static void GELSY_TEST_EXACT_SOLVE(void) {
    int m = 2;
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int jpvt[2] = {0, 0};
    GELSY_TYPE a[4] = {
        GELSY_VALUE(2.0, 0.0), GELSY_VALUE(0.0, 0.0),
        GELSY_VALUE(0.0, 0.0), GELSY_VALUE(3.0, 0.0)
    };
    GELSY_TYPE b[2] = {GELSY_VALUE(2.0, 0.0), GELSY_VALUE(1.5, 0.0)};
    GELSY_TYPE work[64] = {0};
    GELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 64;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": exact 2x2 solve reports rank");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GELSY_LABEL " exact solve should succeed");
    ASSERT_EQ_INT(rank, 2, GELSY_LABEL " exact solve should report rank=2");
    GELSY_ASSERT_VALUE_EQ(b[0], GELSY_VALUE(1.0, 0.0), 1e-4);
    GELSY_ASSERT_VALUE_EQ(b[1], GELSY_VALUE(0.5, 0.0), 1e-4);
}

static void GELSY_TEST_COMPLEX_MULTI_RHS_EXACT_SOLVE(void) {
    int m = 2;
    int n = 2;
    int nrhs = 2;
    int lda = 2;
    int ldb = 2;
    int jpvt[2] = {0, 0};
    GELSY_TYPE a[4] = {
        GELSY_VALUE(1.0, 2.0), GELSY_VALUE(0.0, 0.0),
        GELSY_VALUE(0.0, 0.0), GELSY_VALUE(2.0, -1.0)
    };
    GELSY_TYPE b[4] = {
        GELSY_VALUE(3.0, 1.0), GELSY_VALUE(-3.5, 3.0),
        GELSY_VALUE(2.0, 4.0), GELSY_VALUE(-0.5, -3.5)
    };
    GELSY_TYPE work[64] = {0};
    GELSY_REAL_TYPE rwork[32] = {0};
    GELSY_REAL_TYPE tolerance = (GELSY_REAL_TYPE)((sizeof(GELSY_REAL_TYPE) == sizeof(float)) ? 1e-4 : 1e-10);
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 64;
    int info = 0;

    TEST_CASE(GELSY_LABEL ": complex multi-RHS exact solve preserves phase");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GELSY_LABEL " complex multi-RHS solve should succeed");
    ASSERT_EQ_INT(rank, 2, GELSY_LABEL " complex multi-RHS solve should report rank=2");
    GELSY_ASSERT_VALUE_EQ(b[0], GELSY_VALUE(1.0, -1.0), tolerance);
    GELSY_ASSERT_VALUE_EQ(b[1], GELSY_VALUE(-2.0, 0.5), tolerance);
    GELSY_ASSERT_VALUE_EQ(b[2], GELSY_VALUE(2.0, 0.0), tolerance);
    GELSY_ASSERT_VALUE_EQ(b[3], GELSY_VALUE(0.5, -1.5), tolerance);
}

static void GELSY_TEST_COMPLEX_RECTANGULAR_OVERDETERMINED_SOLVE(void) {
    int m = 3;
    int n = 2;
    int nrhs = 2;
    int lda = 3;
    int ldb = 3;
    int jpvt[2] = {0, 0};
    GELSY_TYPE a[6] = {
        GELSY_VALUE(1.0, 2.0), GELSY_VALUE(0.5, -1.0), GELSY_VALUE(-1.0, 0.25),
        GELSY_VALUE(2.0, -0.5), GELSY_VALUE(-1.0, 1.5), GELSY_VALUE(0.75, 0.5)
    };
    GELSY_TYPE b[6] = {0};
    GELSY_TYPE expected_x[4] = {
        GELSY_VALUE(1.0, -0.5), GELSY_VALUE(-0.75, 1.25),
        GELSY_VALUE(0.5, 1.0), GELSY_VALUE(-1.5, -0.25)
    };
    GELSY_TYPE work[128] = {0};
    GELSY_REAL_TYPE rwork[64] = {0};
    GELSY_REAL_TYPE tolerance = (GELSY_REAL_TYPE)((sizeof(GELSY_REAL_TYPE) == sizeof(float)) ? 2e-4 : 1e-10);
    int rank = -1;
    GELSY_REAL_TYPE rcond = (GELSY_REAL_TYPE)-1;
    int lwork = 128;
    int info = 0;

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < m; ++row) {
            GELSY_TYPE rhs_value = GELSY_VALUE(0.0, 0.0);

            for (int col = 0; col < n; ++col) {
                rhs_value += a[row + col * lda] * expected_x[col + rhs * n];
            }
            b[row + rhs * ldb] = rhs_value;
        }
    }

    TEST_CASE(GELSY_LABEL ": complex rectangular overdetermined solve preserves the exact solution");
    GELSY_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GELSY_LABEL " complex rectangular solve should succeed");
    ASSERT_EQ_INT(rank, 2, GELSY_LABEL " complex rectangular solve should report rank=2");
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            GELSY_ASSERT_VALUE_EQ(b[row + rhs * ldb], expected_x[row + rhs * n], tolerance);
        }
    }
}

static void GELSY_TEST_RANDOMIZED_SQUARE_REGRESSION(void) {
    TEST_CASE(GELSY_LABEL ": randomized 128x128 square cases keep a small residual");
    for (int case_index = 0; case_index < 3; ++case_index) {
        gelsy_complex_run_randomized_square_case(case_index);
    }
}

static void GELSY_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(GELSY_LABEL " basic");
    GELSY_TEST_INVALID_M();
    GELSY_TEST_INVALID_N();
    GELSY_TEST_INVALID_LDA();
    GELSY_TEST_INVALID_LDB();
    GELSY_TEST_INVALID_LWORK();
    GELSY_TEST_WORKSPACE_QUERY();
    GELSY_TEST_ZERO_SIZE();
    GELSY_TEST_EXACT_SOLVE();
    GELSY_TEST_COMPLEX_MULTI_RHS_EXACT_SOLVE();
    GELSY_TEST_COMPLEX_RECTANGULAR_OVERDETERMINED_SOLVE();
    GELSY_TEST_RANDOMIZED_SQUARE_REGRESSION();
}
