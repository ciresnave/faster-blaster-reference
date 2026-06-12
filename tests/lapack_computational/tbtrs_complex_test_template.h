#ifndef TBTRS_LABEL
#error "TBTRS_LABEL must be defined before including tbtrs_complex_test_template.h"
#endif

#ifndef TBTRS_COMPLEX_TYPE
#error "TBTRS_COMPLEX_TYPE must be defined before including tbtrs_complex_test_template.h"
#endif

#ifndef TBTRS_CALL
#error "TBTRS_CALL must be defined before including tbtrs_complex_test_template.h"
#endif

#ifndef TBTRS_COMPLEX_ZERO
#error "TBTRS_COMPLEX_ZERO must be defined before including tbtrs_complex_test_template.h"
#endif

#ifndef TBTRS_COMPLEX_TWO
#error "TBTRS_COMPLEX_TWO must be defined before including tbtrs_complex_test_template.h"
#endif

#ifndef TBTRS_COMPLEX_FOUR
#error "TBTRS_COMPLEX_FOUR must be defined before including tbtrs_complex_test_template.h"
#endif

#ifndef TBTRS_ASSERT_EQ
#error "TBTRS_ASSERT_EQ must be defined before including tbtrs_complex_test_template.h"
#endif

static void TBTRS_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = 123;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": invalid uplo sets info=-1");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, -1, TBTRS_LABEL " invalid uplo info");
}

static void TBTRS_TEST_INVALID_TRANS(void) {
    char uplo = 'U';
    char trans = 'X';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = 123;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": invalid trans sets info=-2");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, -2, TBTRS_LABEL " invalid trans info");
}

static void TBTRS_TEST_INVALID_DIAG(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'X';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = 123;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": invalid diag sets info=-3");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, -3, TBTRS_LABEL " invalid diag info");
}

static void TBTRS_TEST_INVALID_N(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = -1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = 123;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": invalid n sets info=-4");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, -4, TBTRS_LABEL " invalid n info");
}

static void TBTRS_TEST_INVALID_KD(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = -1;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = 123;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": invalid kd sets info=-5");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, -5, TBTRS_LABEL " invalid kd info");
}

static void TBTRS_TEST_INVALID_NRHS(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = -1;
    int ldab = 1;
    int ldb = 1;
    int info = 123;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": invalid nrhs sets info=-6");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, -6, TBTRS_LABEL " invalid nrhs info");
}

static void TBTRS_TEST_INVALID_LDAB(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 1;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = 123;
    TBTRS_COMPLEX_TYPE ab[2] = {TBTRS_COMPLEX_ZERO, TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": invalid ldab sets info=-8");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, -8, TBTRS_LABEL " invalid ldab info");
}

static void TBTRS_TEST_INVALID_LDB(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = 123;
    TBTRS_COMPLEX_TYPE ab[2] = {TBTRS_COMPLEX_TWO, TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[2] = {TBTRS_COMPLEX_FOUR, TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": invalid ldb sets info=-10");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, -10, TBTRS_LABEL " invalid ldb info");
}

static void TBTRS_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 0;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = -77;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": n=0 quick return preserves rhs");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TBTRS_LABEL " n=0 info");
    TBTRS_ASSERT_EQ(b[0], TBTRS_COMPLEX_FOUR, TBTRS_LABEL " n=0 rhs");
}

static void TBTRS_TEST_SINGULAR_DIAGONAL(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = -77;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_ZERO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": singular zero diagonal reports info=1");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, 1, TBTRS_LABEL " singular info");
}

static void TBTRS_TEST_ONE_BY_ONE_SOLVE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = -77;
    TBTRS_COMPLEX_TYPE ab[1] = {TBTRS_COMPLEX_TWO};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": 1x1 triangular band solve returns reciprocal-scaled rhs");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TBTRS_LABEL " 1x1 info");
    TBTRS_ASSERT_EQ(b[0], TBTRS_COMPLEX_TWO, TBTRS_LABEL " 1x1 solution");
}

static void TBTRS_TEST_ONE_BY_ONE_CONJ_TRANSPOSE(void) {
    char uplo = 'U';
    char trans = 'C';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int info = -77;
    TBTRS_COMPLEX_TYPE ab[1] = {(TBTRS_COMPLEX_TYPE)(1.0 + 1.0 * _Complex_I)};
    TBTRS_COMPLEX_TYPE b[1] = {TBTRS_COMPLEX_TWO};

    TEST_CASE(TBTRS_LABEL ": 1x1 conjugate-transpose solve conjugates diagonal");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TBTRS_LABEL " 1x1 conjugate-transpose info");
    TBTRS_ASSERT_EQ(b[0], (TBTRS_COMPLEX_TYPE)(1.0 + 1.0 * _Complex_I),
                    TBTRS_LABEL " 1x1 conjugate-transpose solution");
}

static void TBTRS_TEST_EXACT_UPPER_TWO_BY_TWO(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int kd = 1;
    int nrhs = 1;
    int ldab = 2;
    int ldb = 2;
    int info = -77;
    TBTRS_COMPLEX_TYPE ab[4] = {TBTRS_COMPLEX_ZERO, TBTRS_COMPLEX_TWO,
                                (TBTRS_COMPLEX_TYPE)(1.0 + 0.0 * _Complex_I), TBTRS_COMPLEX_FOUR};
    TBTRS_COMPLEX_TYPE b[2] = {TBTRS_COMPLEX_FOUR, TBTRS_COMPLEX_FOUR + TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": exact upper 2x2 complex band solve");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TBTRS_LABEL " upper 2x2 info");
    TBTRS_ASSERT_EQ(b[0], (TBTRS_COMPLEX_TYPE)(1.0 + 0.0 * _Complex_I), TBTRS_LABEL " upper 2x2 x0");
    TBTRS_ASSERT_EQ(b[1], TBTRS_COMPLEX_TWO, TBTRS_LABEL " upper 2x2 x1");
}

static void TBTRS_TEST_EXACT_LOWER_TRANSPOSE_TWO_BY_TWO(void) {
    char uplo = 'L';
    char trans = 'T';
    char diag = 'N';
    int n = 2;
    int kd = 1;
    int nrhs = 1;
    int ldab = 2;
    int ldb = 2;
    int info = -77;
    TBTRS_COMPLEX_TYPE ab[4] = {(TBTRS_COMPLEX_TYPE)(1.0 + 1.0 * _Complex_I),
                                (TBTRS_COMPLEX_TYPE)(1.0 + 0.0 * _Complex_I),
                                TBTRS_COMPLEX_TWO, TBTRS_COMPLEX_ZERO};
    TBTRS_COMPLEX_TYPE b[2] = {TBTRS_COMPLEX_FOUR, TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": exact lower 2x2 complex band transpose solve");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TBTRS_LABEL " lower transpose 2x2 info");
    TBTRS_ASSERT_EQ(b[0], (TBTRS_COMPLEX_TYPE)(1.0 - 1.0 * _Complex_I),
                    TBTRS_LABEL " lower transpose 2x2 x0");
    TBTRS_ASSERT_EQ(b[1], TBTRS_COMPLEX_TWO, TBTRS_LABEL " lower transpose 2x2 x1");
}

static void TBTRS_TEST_EXACT_LOWER_CONJ_TRANSPOSE_TWO_BY_TWO(void) {
    char uplo = 'L';
    char trans = 'C';
    char diag = 'N';
    int n = 2;
    int kd = 1;
    int nrhs = 1;
    int ldab = 2;
    int ldb = 2;
    int info = -77;
    TBTRS_COMPLEX_TYPE ab[4] = {(TBTRS_COMPLEX_TYPE)(1.0 + 1.0 * _Complex_I),
                                (TBTRS_COMPLEX_TYPE)(1.0 + 0.0 * _Complex_I),
                                TBTRS_COMPLEX_TWO, TBTRS_COMPLEX_ZERO};
    TBTRS_COMPLEX_TYPE b[2] = {TBTRS_COMPLEX_FOUR, TBTRS_COMPLEX_FOUR};

    TEST_CASE(TBTRS_LABEL ": exact lower 2x2 complex band conjugate-transpose solve");
    TBTRS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TBTRS_LABEL " lower conjugate-transpose 2x2 info");
    TBTRS_ASSERT_EQ(b[0], (TBTRS_COMPLEX_TYPE)(1.0 + 1.0 * _Complex_I),
                    TBTRS_LABEL " lower conjugate-transpose 2x2 x0");
    TBTRS_ASSERT_EQ(b[1], TBTRS_COMPLEX_TWO, TBTRS_LABEL " lower conjugate-transpose 2x2 x1");
}

static void TBTRS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TBTRS_LABEL " basic");
    TBTRS_TEST_INVALID_UPLO();
    TBTRS_TEST_INVALID_TRANS();
    TBTRS_TEST_INVALID_DIAG();
    TBTRS_TEST_INVALID_N();
    TBTRS_TEST_INVALID_KD();
    TBTRS_TEST_INVALID_NRHS();
    TBTRS_TEST_INVALID_LDAB();
    TBTRS_TEST_INVALID_LDB();
    TBTRS_TEST_ZERO_SIZE();
    TBTRS_TEST_SINGULAR_DIAGONAL();
    TBTRS_TEST_ONE_BY_ONE_SOLVE();
    TBTRS_TEST_ONE_BY_ONE_CONJ_TRANSPOSE();
    TBTRS_TEST_EXACT_UPPER_TWO_BY_TWO();
    TBTRS_TEST_EXACT_LOWER_TRANSPOSE_TWO_BY_TWO();
    TBTRS_TEST_EXACT_LOWER_CONJ_TRANSPOSE_TWO_BY_TWO();
}
