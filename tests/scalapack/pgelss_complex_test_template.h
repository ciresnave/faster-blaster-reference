#if defined(PGELSS_LABEL) && defined(PGELSS_TYPE) && defined(PGELSS_REAL_TYPE) && defined(PGELSS_CALL) && defined(PGELSS_VALUE) && defined(PGELSS_QUERY_VALUE) && defined(PGELSS_ASSERT_REAL_EQ) && defined(PGELSS_ASSERT_VALUE_EQ)

#include <math.h>
#include <stdlib.h>
#include <string.h>

static void pgelss_complex_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static double pgelss_complex_abs2(PGELSS_TYPE value) {
    double real_part = (double)value.real;
    double imag_part = (double)value.imag;

    return real_part * real_part + imag_part * imag_part;
}

static PGELSS_REAL_TYPE pgelss_complex_value_tolerance(void) {
    return (sizeof(PGELSS_REAL_TYPE) == sizeof(float)) ? (PGELSS_REAL_TYPE)2.0e-4F : (PGELSS_REAL_TYPE)1.0e-11;
}

static PGELSS_REAL_TYPE pgelss_complex_residual_tolerance(void) {
    return (sizeof(PGELSS_REAL_TYPE) == sizeof(float)) ? (PGELSS_REAL_TYPE)2.0e-5F : (PGELSS_REAL_TYPE)1.0e-12;
}

static void pgelss_complex_assert_vector_eq(const PGELSS_TYPE *actual, const PGELSS_TYPE *expected, int length) {
    PGELSS_REAL_TYPE tolerance = pgelss_complex_value_tolerance();

    for (int index = 0; index < length; ++index) {
        PGELSS_ASSERT_VALUE_EQ(actual[index], expected[index], tolerance);
    }
}

static void pgelss_complex_build_structured_matrix(PGELSS_TYPE *a, int n, int lda) {
    memset(a, 0, (size_t)lda * (size_t)n * sizeof(*a));

    for (int row = 0; row < n; ++row) {
        int col_begin = (row > 0) ? (row - 1) : 0;
        int col_end = (row + 1 < n) ? (row + 1) : (n - 1);

        for (int col = col_begin; col <= col_end; ++col) {
            if (col == row) {
                continue;
            }

            double scale = 0.125 / (double)abs(col - row);

            a[(size_t)row + (size_t)col * (size_t)lda] = PGELSS_VALUE((col > row) ? -scale : scale, 0.0);
        }
    }

    for (int row = 0; row < n; ++row) {
        double row_sum = 0.0;
        int col_begin = (row > 0) ? (row - 1) : 0;
        int col_end = (row + 1 < n) ? (row + 1) : (n - 1);

        for (int col = col_begin; col <= col_end; ++col) {
            if (col != row) {
                row_sum += sqrt(pgelss_complex_abs2(a[(size_t)row + (size_t)col * (size_t)lda]));
            }
        }

        a[(size_t)row + (size_t)row * (size_t)lda] = PGELSS_VALUE(row_sum + 8.0 + 0.0625 * (double)(row + 1), 0.0);
    }
}

static void pgelss_complex_build_expected_solution(PGELSS_TYPE *x, int n, int ldx, int nrhs) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[(size_t)row + (size_t)rhs * (size_t)ldx] =
                PGELSS_VALUE(0.25 * (double)(rhs + 1) + 0.03125 * (double)(row + 1),
                             0.125 * (double)(rhs + 1) - 0.015625 * (double)(row + 1));
        }
    }
}

static void pgelss_complex_build_rhs(const PGELSS_TYPE *a,
                                     int n,
                                     int lda,
                                     const PGELSS_TYPE *x,
                                     int ldx,
                                     int nrhs,
                                     PGELSS_TYPE *b,
                                     int ldb) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            double sum_real = 0.0;
            double sum_imag = 0.0;

            for (int col = 0; col < n; ++col) {
                PGELSS_TYPE a_value = a[(size_t)row + (size_t)col * (size_t)lda];
                PGELSS_TYPE x_value = x[(size_t)col + (size_t)rhs * (size_t)ldx];

                sum_real += (double)a_value.real * (double)x_value.real - (double)a_value.imag * (double)x_value.imag;
                sum_imag += (double)a_value.real * (double)x_value.imag + (double)a_value.imag * (double)x_value.real;
            }

            b[(size_t)row + (size_t)rhs * (size_t)ldb] = PGELSS_VALUE(sum_real, sum_imag);
        }
    }
}

static PGELSS_REAL_TYPE pgelss_complex_compute_residual(const PGELSS_TYPE *a,
                                                        int m,
                                                        int n,
                                                        int lda,
                                                        const PGELSS_TYPE *b,
                                                        int ldb,
                                                        const PGELSS_TYPE *x,
                                                        int ldx,
                                                        int nrhs) {
    double nr2 = 0.0;
    double nA2 = 0.0;
    double nx2 = 0.0;
    double nb2 = 0.0;

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < m; ++row) {
            double residual_real = (double)b[(size_t)row + (size_t)rhs * (size_t)ldb].real;
            double residual_imag = (double)b[(size_t)row + (size_t)rhs * (size_t)ldb].imag;

            for (int col = 0; col < n; ++col) {
                PGELSS_TYPE a_value = a[(size_t)row + (size_t)col * (size_t)lda];
                PGELSS_TYPE x_value = x[(size_t)col + (size_t)rhs * (size_t)ldx];

                residual_real -= (double)a_value.real * (double)x_value.real - (double)a_value.imag * (double)x_value.imag;
                residual_imag -= (double)a_value.real * (double)x_value.imag + (double)a_value.imag * (double)x_value.real;
            }

            nr2 += residual_real * residual_real + residual_imag * residual_imag;
            nb2 += pgelss_complex_abs2(b[(size_t)row + (size_t)rhs * (size_t)ldb]);
        }

        for (int row = 0; row < n; ++row) {
            nx2 += pgelss_complex_abs2(x[(size_t)row + (size_t)rhs * (size_t)ldx]);
        }
    }

    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            nA2 += pgelss_complex_abs2(a[(size_t)row + (size_t)col * (size_t)lda]);
        }
    }

    double denom = sqrt(nA2) * sqrt(nx2) + sqrt(nb2);

    if (denom == 0.0) {
        return (PGELSS_REAL_TYPE)0.0;
    }

    return (PGELSS_REAL_TYPE)(sqrt(nr2) / denom);
}

static void PGELSS_TEST_INVALID_M(void) {
    int m = -1;
    int n = 1;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int rank = -1;
    int lwork = 16;
    int info = 123;
    PGELSS_TYPE a[1] = {0};
    PGELSS_TYPE b[1] = {0};
    PGELSS_REAL_TYPE s[1] = {0};
    PGELSS_REAL_TYPE rcond = (PGELSS_REAL_TYPE)-1;
    PGELSS_TYPE work[16] = {0};
    PGELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(PGELSS_LABEL ": negative m is rejected");
    PGELSS_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, -1, PGELSS_LABEL " invalid m info");
}

static void PGELSS_TEST_INVALID_N(void) {
    int m = 1;
    int n = -1;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int rank = -1;
    int lwork = 16;
    int info = 123;
    PGELSS_TYPE a[1] = {0};
    PGELSS_TYPE b[1] = {0};
    PGELSS_REAL_TYPE s[1] = {0};
    PGELSS_REAL_TYPE rcond = (PGELSS_REAL_TYPE)-1;
    PGELSS_TYPE work[16] = {0};
    PGELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(PGELSS_LABEL ": negative n is rejected");
    PGELSS_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, -2, PGELSS_LABEL " invalid n info");
}

static void PGELSS_TEST_INVALID_LWORK(void) {
    int m = 1;
    int n = 1;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int rank = -1;
    int lwork = 0;
    int info = 123;
    PGELSS_TYPE a[1] = {0};
    PGELSS_TYPE b[1] = {0};
    PGELSS_REAL_TYPE s[1] = {0};
    PGELSS_REAL_TYPE rcond = (PGELSS_REAL_TYPE)-1;
    PGELSS_TYPE work[1] = {0};
    PGELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(PGELSS_LABEL ": short lwork is rejected");
    PGELSS_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, -12, PGELSS_LABEL " invalid lwork info");
}

static void PGELSS_TEST_WORKSPACE_QUERY(void) {
    int m = 2;
    int n = 2;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int rank = -1;
    int lwork = -1;
    int info = 123;
    PGELSS_TYPE a[4] = {0};
    PGELSS_TYPE b[2] = {0};
    PGELSS_REAL_TYPE s[2] = {0};
    PGELSS_REAL_TYPE rcond = (PGELSS_REAL_TYPE)-1;
    PGELSS_TYPE query_work[1] = {0};
    PGELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(PGELSS_LABEL ": workspace query reports positive size");
    PGELSS_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, query_work, &lwork,
                rwork, &info);
    ASSERT_EQ_INT(info, 0, PGELSS_LABEL " workspace query info");
    ASSERT_TRUE(PGELSS_QUERY_VALUE(query_work) > (PGELSS_REAL_TYPE)0, PGELSS_LABEL " workspace query size");
}

static void PGELSS_TEST_ZERO_SIZE(void) {
    int m = 0;
    int n = 0;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int rank = -1;
    int lwork = 1;
    int info = 123;
    PGELSS_TYPE a[1] = {0};
    PGELSS_TYPE b[1] = {PGELSS_VALUE(7.0, 0.0)};
    PGELSS_REAL_TYPE s[1] = {0};
    PGELSS_REAL_TYPE rcond = (PGELSS_REAL_TYPE)-1;
    PGELSS_TYPE work[1] = {0};
    PGELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(PGELSS_LABEL ": zero-size quick return preserves B");
    PGELSS_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, 0, PGELSS_LABEL " zero-size info");
    ASSERT_EQ_INT(rank, 0, PGELSS_LABEL " zero-size rank");
    PGELSS_ASSERT_VALUE_EQ(b[0], PGELSS_VALUE(7.0, 0.0), 1e-6);
}

static void PGELSS_TEST_EXACT_SOLVE(void) {
    int m = 2;
    int n = 2;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int rank = -1;
    int lwork = 64;
    int info = 123;
    PGELSS_TYPE a[4] = {
        PGELSS_VALUE(2.0, 0.0), PGELSS_VALUE(0.0, 0.0),
        PGELSS_VALUE(0.0, 0.0), PGELSS_VALUE(3.0, 0.0)
    };
    PGELSS_TYPE b[2] = {PGELSS_VALUE(2.0, 0.0), PGELSS_VALUE(1.5, 0.0)};
    PGELSS_REAL_TYPE s[2] = {0};
    PGELSS_REAL_TYPE rcond = (PGELSS_REAL_TYPE)-1;
    PGELSS_TYPE work[64] = {0};
    PGELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(PGELSS_LABEL ": exact 2x2 solve reports rank and singular values");
    PGELSS_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, 0, PGELSS_LABEL " exact solve info");
    ASSERT_EQ_INT(rank, 2, PGELSS_LABEL " exact solve rank");
    PGELSS_ASSERT_REAL_EQ(s[0], (PGELSS_REAL_TYPE)3.0, 1e-4);
    PGELSS_ASSERT_REAL_EQ(s[1], (PGELSS_REAL_TYPE)2.0, 1e-4);
    PGELSS_ASSERT_VALUE_EQ(b[0], PGELSS_VALUE(1.0, 0.0), 1e-4);
    PGELSS_ASSERT_VALUE_EQ(b[1], PGELSS_VALUE(0.5, 0.0), 1e-4);
}

static void PGELSS_TEST_STRUCTURED_MULTI_RHS_EXACT_SOLVE(void) {
    int m = 16;
    int n = 16;
    int nrhs = 16;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9];
    int descb[9];
    int rank = -1;
    int lwork = -1;
    int info = 123;
    size_t matrix_elems = (size_t)m * (size_t)n;
    size_t rhs_elems = (size_t)n * (size_t)nrhs;
    PGELSS_TYPE *a_original = (PGELSS_TYPE *)calloc(matrix_elems, sizeof(PGELSS_TYPE));
    PGELSS_TYPE *a_query = (PGELSS_TYPE *)calloc(matrix_elems, sizeof(PGELSS_TYPE));
    PGELSS_TYPE *a = (PGELSS_TYPE *)calloc(matrix_elems, sizeof(PGELSS_TYPE));
    PGELSS_TYPE *b_original = (PGELSS_TYPE *)calloc(rhs_elems, sizeof(PGELSS_TYPE));
    PGELSS_TYPE *b_query = (PGELSS_TYPE *)calloc(rhs_elems, sizeof(PGELSS_TYPE));
    PGELSS_TYPE *b = (PGELSS_TYPE *)calloc(rhs_elems, sizeof(PGELSS_TYPE));
    PGELSS_TYPE *expected_x = (PGELSS_TYPE *)calloc(rhs_elems, sizeof(PGELSS_TYPE));
    PGELSS_REAL_TYPE *s = (PGELSS_REAL_TYPE *)calloc((size_t)n, sizeof(PGELSS_REAL_TYPE));
    PGELSS_REAL_TYPE rcond = (PGELSS_REAL_TYPE)-1;
    PGELSS_TYPE query_work[1] = {PGELSS_VALUE(0.0, 0.0)};
    PGELSS_REAL_TYPE rwork_query[1] = {(PGELSS_REAL_TYPE)0.0};
    PGELSS_TYPE *work = NULL;
    PGELSS_REAL_TYPE *rwork = NULL;

    TEST_CASE(PGELSS_LABEL ": structured 16x16 multi-rhs exact solve preserves the known solution");
    pgelss_complex_fill_desc(desca, 900);
    pgelss_complex_fill_desc(descb, 1000);

    ASSERT_TRUE(a_original != NULL, PGELSS_LABEL " structured solve A allocation");
    ASSERT_TRUE(a_query != NULL, PGELSS_LABEL " structured solve A query allocation");
    ASSERT_TRUE(a != NULL, PGELSS_LABEL " structured solve A work allocation");
    ASSERT_TRUE(b_original != NULL, PGELSS_LABEL " structured solve B allocation");
    ASSERT_TRUE(b_query != NULL, PGELSS_LABEL " structured solve B query allocation");
    ASSERT_TRUE(b != NULL, PGELSS_LABEL " structured solve B work allocation");
    ASSERT_TRUE(expected_x != NULL, PGELSS_LABEL " structured solve X allocation");
    ASSERT_TRUE(s != NULL, PGELSS_LABEL " structured solve singular allocation");
    if (a_original == NULL || a_query == NULL || a == NULL || b_original == NULL || b_query == NULL || b == NULL ||
        expected_x == NULL || s == NULL) {
        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(expected_x);
        free(s);
        return;
    }

    pgelss_complex_build_structured_matrix(a_original, n, m);
    pgelss_complex_build_expected_solution(expected_x, n, n, nrhs);
    pgelss_complex_build_rhs(a_original, n, m, expected_x, n, nrhs, b_original, n);
    memcpy(a_query, a_original, matrix_elems * sizeof(PGELSS_TYPE));
    memcpy(a, a_original, matrix_elems * sizeof(PGELSS_TYPE));
    memcpy(b_query, b_original, rhs_elems * sizeof(PGELSS_TYPE));
    memcpy(b, b_original, rhs_elems * sizeof(PGELSS_TYPE));

    PGELSS_CALL(&m, &n, &nrhs, a_query, &ia, &ja, desca, b_query, &ib, &jb, descb, s, &rcond, &rank, query_work,
                &lwork, rwork_query, &info);

    ASSERT_EQ_INT(info, 0, PGELSS_LABEL " structured solve query info");

    lwork = (int)PGELSS_QUERY_VALUE(query_work);
    if (lwork < 1) {
        lwork = 4096;
    }
    work = (PGELSS_TYPE *)calloc((size_t)lwork, sizeof(PGELSS_TYPE));

    int lrwork = (int)rwork_query[0];
    if (lrwork < 4096) {
        lrwork = 4096;
    }
    rwork = (PGELSS_REAL_TYPE *)calloc((size_t)lrwork, sizeof(PGELSS_REAL_TYPE));

    ASSERT_TRUE(work != NULL, PGELSS_LABEL " structured solve work allocation");
    ASSERT_TRUE(rwork != NULL, PGELSS_LABEL " structured solve rwork allocation");
    if (work == NULL || rwork == NULL) {
        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(expected_x);
        free(s);
        free(work);
        free(rwork);
        return;
    }

    rank = -1;
    info = 123;
    PGELSS_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work, &lwork, rwork,
                &info);

    ASSERT_EQ_INT(info, 0, PGELSS_LABEL " structured solve info");
    ASSERT_EQ_INT(rank, 16, PGELSS_LABEL " structured solve rank");
    pgelss_complex_assert_vector_eq(b, expected_x, (int)rhs_elems);
    ASSERT_TRUE(pgelss_complex_compute_residual(a_original, m, n, m, b_original, n, b, n, nrhs) <=
                    pgelss_complex_residual_tolerance(),
                PGELSS_LABEL " structured solve residual");

    free(a_original);
    free(a_query);
    free(a);
    free(b_original);
    free(b_query);
    free(b);
    free(expected_x);
    free(s);
    free(work);
    free(rwork);
}

static void PGELSS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGELSS_LABEL " basic");
    PGELSS_TEST_INVALID_M();
    PGELSS_TEST_INVALID_N();
    PGELSS_TEST_INVALID_LWORK();
    PGELSS_TEST_WORKSPACE_QUERY();
    PGELSS_TEST_ZERO_SIZE();
    PGELSS_TEST_EXACT_SOLVE();
    PGELSS_TEST_STRUCTURED_MULTI_RHS_EXACT_SOLVE();
}

#endif
