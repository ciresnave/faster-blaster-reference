#if defined(TPTRS_LABEL) && defined(TPTRS_MATRIX_TYPE) && defined(TPTRS_CALL) && defined(TPTRS_COMPLEX_ZERO) && defined(TPTRS_COMPLEX_ONE) && defined(TPTRS_COMPLEX_TWO) && defined(TPTRS_COMPLEX_FOUR) && defined(TPTRS_ASSERT_COMPLEX_EQ)

static void TPTRS_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int ldb = 1;
    int info = 123;
    TPTRS_MATRIX_TYPE ap[1] = {TPTRS_COMPLEX_TWO};
    TPTRS_MATRIX_TYPE b[1] = {TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": invalid uplo sets info=-1");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, -1, TPTRS_LABEL " invalid uplo info");
}

static void TPTRS_TEST_INVALID_TRANS(void) {
    char uplo = 'U';
    char trans = 'X';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int ldb = 1;
    int info = 123;
    TPTRS_MATRIX_TYPE ap[1] = {TPTRS_COMPLEX_TWO};
    TPTRS_MATRIX_TYPE b[1] = {TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": invalid trans sets info=-2");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, -2, TPTRS_LABEL " invalid trans info");
}

static void TPTRS_TEST_INVALID_DIAG(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'X';
    int n = 1;
    int nrhs = 1;
    int ldb = 1;
    int info = 123;
    TPTRS_MATRIX_TYPE ap[1] = {TPTRS_COMPLEX_TWO};
    TPTRS_MATRIX_TYPE b[1] = {TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": invalid diag sets info=-3");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, -3, TPTRS_LABEL " invalid diag info");
}

static void TPTRS_TEST_INVALID_N(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = -1;
    int nrhs = 1;
    int ldb = 1;
    int info = 123;
    TPTRS_MATRIX_TYPE ap[1] = {TPTRS_COMPLEX_TWO};
    TPTRS_MATRIX_TYPE b[1] = {TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": invalid n sets info=-4");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, -4, TPTRS_LABEL " invalid n info");
}

static void TPTRS_TEST_INVALID_NRHS(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = -1;
    int ldb = 1;
    int info = 123;
    TPTRS_MATRIX_TYPE ap[1] = {TPTRS_COMPLEX_TWO};
    TPTRS_MATRIX_TYPE b[1] = {TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": invalid nrhs sets info=-5");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, -5, TPTRS_LABEL " invalid nrhs info");
}

static void TPTRS_TEST_INVALID_LDB(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int ldb = 1;
    int info = 123;
    TPTRS_MATRIX_TYPE ap[3] = {TPTRS_COMPLEX_ONE, TPTRS_COMPLEX_ZERO, TPTRS_COMPLEX_ONE};
    TPTRS_MATRIX_TYPE b[2] = {TPTRS_COMPLEX_ONE, TPTRS_COMPLEX_ONE};

    TEST_CASE(TPTRS_LABEL ": invalid ldb sets info=-8");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, -8, TPTRS_LABEL " invalid ldb info");
}

static void TPTRS_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 0;
    int nrhs = 1;
    int ldb = 1;
    int info = -77;
    TPTRS_MATRIX_TYPE ap[1] = {TPTRS_COMPLEX_TWO};
    TPTRS_MATRIX_TYPE b[1] = {TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": n=0 quick return leaves info=0");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TPTRS_LABEL " n=0 info");
}

static void TPTRS_TEST_SINGULAR_DIAGONAL(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int ldb = 1;
    int info = -77;
    TPTRS_MATRIX_TYPE ap[1] = {TPTRS_COMPLEX_ZERO};
    TPTRS_MATRIX_TYPE b[1] = {TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": singular diagonal reports info=1");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, 1, TPTRS_LABEL " singular info");
}

static void TPTRS_TEST_EXACT_ONE_BY_ONE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int ldb = 1;
    int info = -77;
    TPTRS_MATRIX_TYPE ap[1] = {TPTRS_COMPLEX_TWO};
    TPTRS_MATRIX_TYPE b[1] = {TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": exact 1x1 packed triangular solve");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TPTRS_LABEL " 1x1 info");
    TPTRS_ASSERT_COMPLEX_EQ(b[0], TPTRS_COMPLEX_TWO, TPTRS_LABEL " 1x1 solution");
}

static void TPTRS_TEST_LOWER_CONJ_TRANSPOSE_TWO_BY_TWO(void) {
    char uplo = 'L';
    char trans = 'C';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int ldb = 2;
    int info = -77;
    TPTRS_MATRIX_TYPE ap[3] = {TPTRS_COMPLEX_TWO, TPTRS_COMPLEX_ONE + 1.0F * _Complex_I, TPTRS_COMPLEX_TWO};
    TPTRS_MATRIX_TYPE b[2] = {4.0F - 2.0F * _Complex_I, TPTRS_COMPLEX_FOUR};

    TEST_CASE(TPTRS_LABEL ": exact 2x2 lower packed conjugate-transpose solve");
    TPTRS_CALL(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, TPTRS_LABEL " lower conjugate-transpose info");
    TPTRS_ASSERT_COMPLEX_EQ(b[0], TPTRS_COMPLEX_ONE, TPTRS_LABEL " lower conjugate-transpose x0");
    TPTRS_ASSERT_COMPLEX_EQ(b[1], TPTRS_COMPLEX_TWO, TPTRS_LABEL " lower conjugate-transpose x1");
}

static void TPTRS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TPTRS_LABEL " basic");
    TPTRS_TEST_INVALID_UPLO();
    TPTRS_TEST_INVALID_TRANS();
    TPTRS_TEST_INVALID_DIAG();
    TPTRS_TEST_INVALID_N();
    TPTRS_TEST_INVALID_NRHS();
    TPTRS_TEST_INVALID_LDB();
    TPTRS_TEST_ZERO_SIZE();
    TPTRS_TEST_SINGULAR_DIAGONAL();
    TPTRS_TEST_EXACT_ONE_BY_ONE();
    TPTRS_TEST_LOWER_CONJ_TRANSPOSE_TWO_BY_TWO();
}

#endif