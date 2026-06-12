#ifndef TRCON_LABEL
#error "TRCON_LABEL must be defined before including trcon_complex_test_template.h"
#endif

#ifndef TRCON_MATRIX_TYPE
#error "TRCON_MATRIX_TYPE must be defined before including trcon_complex_test_template.h"
#endif

#ifndef TRCON_REAL_TYPE
#error "TRCON_REAL_TYPE must be defined before including trcon_complex_test_template.h"
#endif

#ifndef TRCON_CALL
#error "TRCON_CALL must be defined before including trcon_complex_test_template.h"
#endif

#ifndef TRCON_COMPLEX_ZERO
#error "TRCON_COMPLEX_ZERO must be defined before including trcon_complex_test_template.h"
#endif

#ifndef TRCON_COMPLEX_TWO
#error "TRCON_COMPLEX_TWO must be defined before including trcon_complex_test_template.h"
#endif

#ifndef TRCON_REAL_ZERO
#error "TRCON_REAL_ZERO must be defined before including trcon_complex_test_template.h"
#endif

#ifndef TRCON_REAL_ONE
#error "TRCON_REAL_ONE must be defined before including trcon_complex_test_template.h"
#endif

#ifndef TRCON_ASSERT_REAL_EQ
#error "TRCON_ASSERT_REAL_EQ must be defined before including trcon_complex_test_template.h"
#endif

static void TRCON_TEST_INVALID_NORM(void) {
    char norm = 'X';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = 123;
    TRCON_MATRIX_TYPE a[1] = {TRCON_COMPLEX_TWO};
    TRCON_REAL_TYPE rcond = -1;
    TRCON_MATRIX_TYPE work[1] = {TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[1] = {TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": invalid norm sets info=-1");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -1, TRCON_LABEL " invalid norm info");
}

static void TRCON_TEST_INVALID_UPLO(void) {
    char norm = '1';
    char uplo = 'X';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = 123;
    TRCON_MATRIX_TYPE a[1] = {TRCON_COMPLEX_TWO};
    TRCON_REAL_TYPE rcond = -1;
    TRCON_MATRIX_TYPE work[1] = {TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[1] = {TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": invalid uplo sets info=-2");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -2, TRCON_LABEL " invalid uplo info");
}

static void TRCON_TEST_INVALID_DIAG(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'X';
    int n = 1;
    int lda = 1;
    int info = 123;
    TRCON_MATRIX_TYPE a[1] = {TRCON_COMPLEX_TWO};
    TRCON_REAL_TYPE rcond = -1;
    TRCON_MATRIX_TYPE work[1] = {TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[1] = {TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": invalid diag sets info=-3");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -3, TRCON_LABEL " invalid diag info");
}

static void TRCON_TEST_INVALID_N(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = -1;
    int lda = 1;
    int info = 123;
    TRCON_MATRIX_TYPE a[1] = {TRCON_COMPLEX_TWO};
    TRCON_REAL_TYPE rcond = -1;
    TRCON_MATRIX_TYPE work[1] = {TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[1] = {TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": invalid n sets info=-4");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -4, TRCON_LABEL " invalid n info");
}

static void TRCON_TEST_INVALID_LDA(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 2;
    int lda = 1;
    int info = 123;
    TRCON_MATRIX_TYPE a[2] = {TRCON_COMPLEX_TWO, TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rcond = -1;
    TRCON_MATRIX_TYPE work[2] = {TRCON_COMPLEX_ZERO, TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[2] = {TRCON_REAL_ZERO, TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": invalid lda sets info=-6");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -6, TRCON_LABEL " invalid lda info");
}

static void TRCON_TEST_ZERO_SIZE(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int lda = 1;
    int info = -77;
    TRCON_MATRIX_TYPE a[1] = {TRCON_COMPLEX_TWO};
    TRCON_REAL_TYPE rcond = TRCON_REAL_ZERO;
    TRCON_MATRIX_TYPE work[1] = {TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[1] = {TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": n=0 quick return sets rcond=1");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TRCON_LABEL " n=0 info");
    TRCON_ASSERT_REAL_EQ(rcond, TRCON_REAL_ONE, TRCON_LABEL " n=0 rcond");
}

static void TRCON_TEST_SINGULAR_ZERO_DIAGONAL(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = -77;
    TRCON_MATRIX_TYPE a[1] = {TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rcond = TRCON_REAL_ONE;
    TRCON_MATRIX_TYPE work[1] = {TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[1] = {TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": singular zero diagonal gives rcond=0");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TRCON_LABEL " singular info");
    TRCON_ASSERT_REAL_EQ(rcond, TRCON_REAL_ZERO, TRCON_LABEL " singular rcond");
}

static void TRCON_TEST_ONE_BY_ONE_NONSINGULAR(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = -77;
    TRCON_MATRIX_TYPE a[1] = {TRCON_COMPLEX_TWO};
    TRCON_REAL_TYPE rcond = TRCON_REAL_ZERO;
    TRCON_MATRIX_TYPE work[1] = {TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[1] = {TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": exact 1x1 nonsingular matrix gives rcond=1");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TRCON_LABEL " 1x1 info");
    TRCON_ASSERT_REAL_EQ(rcond, TRCON_REAL_ONE, TRCON_LABEL " 1x1 rcond");
}

static void TRCON_TEST_EXACT_UPPER_TWO_BY_TWO_ONE_NORM(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRCON_MATRIX_TYPE a[4] = {
        (TRCON_MATRIX_TYPE)2.0, TRCON_COMPLEX_ZERO,
        (TRCON_MATRIX_TYPE)1.0, (TRCON_MATRIX_TYPE)2.0,
    };
    TRCON_REAL_TYPE rcond = TRCON_REAL_ZERO;
    TRCON_MATRIX_TYPE work[2] = {TRCON_COMPLEX_ZERO, TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[2] = {TRCON_REAL_ZERO, TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": exact 2x2 upper triangular 1-norm reciprocal condition");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TRCON_LABEL " upper 2x2 1-norm info");
    TRCON_ASSERT_REAL_EQ(rcond, (TRCON_REAL_TYPE)(4.0 / 9.0), TRCON_LABEL " upper 2x2 1-norm rcond");
}

static void TRCON_TEST_EXACT_LOWER_TWO_BY_TWO_ONE_NORM(void) {
    char norm = '1';
    char uplo = 'L';
    char diag = 'N';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRCON_MATRIX_TYPE a[4] = {
        (TRCON_MATRIX_TYPE)2.0, (TRCON_MATRIX_TYPE)1.0,
        TRCON_COMPLEX_ZERO, (TRCON_MATRIX_TYPE)2.0,
    };
    TRCON_REAL_TYPE rcond = TRCON_REAL_ZERO;
    TRCON_MATRIX_TYPE work[2] = {TRCON_COMPLEX_ZERO, TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[2] = {TRCON_REAL_ZERO, TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": exact 2x2 lower triangular 1-norm reciprocal condition");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TRCON_LABEL " lower 2x2 1-norm info");
    TRCON_ASSERT_REAL_EQ(rcond, (TRCON_REAL_TYPE)(4.0 / 9.0), TRCON_LABEL " lower 2x2 1-norm rcond");
}

static void TRCON_TEST_EXACT_UPPER_THREE_BY_THREE_INFINITY_NORM(void) {
    char norm = 'I';
    char uplo = 'U';
    char diag = 'N';
    int n = 3;
    int lda = 3;
    int info = -77;
    TRCON_MATRIX_TYPE a[9] = {
        (TRCON_MATRIX_TYPE)2.0, TRCON_COMPLEX_ZERO, TRCON_COMPLEX_ZERO,
        (TRCON_MATRIX_TYPE)1.0, (TRCON_MATRIX_TYPE)2.0, TRCON_COMPLEX_ZERO,
        (TRCON_MATRIX_TYPE)1.0, TRCON_COMPLEX_ZERO, (TRCON_MATRIX_TYPE)1.0,
    };
    TRCON_REAL_TYPE rcond = TRCON_REAL_ZERO;
    TRCON_MATRIX_TYPE work[3] = {TRCON_COMPLEX_ZERO, TRCON_COMPLEX_ZERO, TRCON_COMPLEX_ZERO};
    TRCON_REAL_TYPE rwork[3] = {TRCON_REAL_ZERO, TRCON_REAL_ZERO, TRCON_REAL_ZERO};

    TEST_CASE(TRCON_LABEL ": exact 3x3 upper triangular infinity-norm reciprocal condition");
    TRCON_CALL(&norm, &uplo, &diag, &n, a, &lda, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TRCON_LABEL " upper 3x3 inf-norm info");
    TRCON_ASSERT_REAL_EQ(rcond, (TRCON_REAL_TYPE)0.2, TRCON_LABEL " upper 3x3 inf-norm rcond");
}

static void TRCON_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TRCON_LABEL " basic");
    TRCON_TEST_INVALID_NORM();
    TRCON_TEST_INVALID_UPLO();
    TRCON_TEST_INVALID_DIAG();
    TRCON_TEST_INVALID_N();
    TRCON_TEST_INVALID_LDA();
    TRCON_TEST_ZERO_SIZE();
    TRCON_TEST_SINGULAR_ZERO_DIAGONAL();
    TRCON_TEST_ONE_BY_ONE_NONSINGULAR();
    TRCON_TEST_EXACT_UPPER_TWO_BY_TWO_ONE_NORM();
    TRCON_TEST_EXACT_LOWER_TWO_BY_TWO_ONE_NORM();
    TRCON_TEST_EXACT_UPPER_THREE_BY_THREE_INFINITY_NORM();
}
