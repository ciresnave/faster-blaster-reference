#if defined(PGESDD_LABEL) && defined(PGESDD_REAL_TYPE) && defined(PGESDD_COMPLEX_TYPE) && defined(PGESDD_CALL) && defined(PGESDD_VALUE) && defined(PGESDD_QUERY_VALUE) && defined(PGESDD_ASSERT_REAL_EQ)

static void PGESDD_TEST_INVALID_JOBZ(void) {
    char jobz = 'X';
    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESDD_COMPLEX_TYPE a[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE s[1] = {0};
    PGESDD_COMPLEX_TYPE u[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE vt[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE work[8] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESDD_LABEL ": invalid jobz is rejected");
    PGESDD_CALL(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork,
                rwork, iwork, &info);
    ASSERT_EQ_INT(info, -1, PGESDD_LABEL " invalid jobz info");
}

static void PGESDD_TEST_INVALID_M(void) {
    char jobz = 'N';
    int m = -1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESDD_COMPLEX_TYPE a[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE s[1] = {0};
    PGESDD_COMPLEX_TYPE u[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE vt[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE work[8] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESDD_LABEL ": negative m is rejected");
    PGESDD_CALL(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork,
                rwork, iwork, &info);
    ASSERT_EQ_INT(info, -2, PGESDD_LABEL " negative m info");
}

static void PGESDD_TEST_INVALID_N(void) {
    char jobz = 'N';
    int m = 1;
    int n = -1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESDD_COMPLEX_TYPE a[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE s[1] = {0};
    PGESDD_COMPLEX_TYPE u[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE vt[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE work[8] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESDD_LABEL ": negative n is rejected");
    PGESDD_CALL(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork,
                rwork, iwork, &info);
    ASSERT_EQ_INT(info, -3, PGESDD_LABEL " negative n info");
}

static void PGESDD_TEST_INVALID_LWORK(void) {
    char jobz = 'N';
    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESDD_COMPLEX_TYPE a[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE s[1] = {0};
    PGESDD_COMPLEX_TYPE u[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE vt[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE work[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 0;
    int info = 0;

    TEST_CASE(PGESDD_LABEL ": short lwork is rejected");
    PGESDD_CALL(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork,
                rwork, iwork, &info);
    ASSERT_EQ_INT(info, -12, PGESDD_LABEL " invalid lwork info");
}

static void PGESDD_TEST_WORKSPACE_QUERY(void) {
    char jobz = 'N';
    int m = 2;
    int n = 2;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESDD_COMPLEX_TYPE a[4] = {
        PGESDD_VALUE(0.0, 0.0), PGESDD_VALUE(0.0, 0.0),
        PGESDD_VALUE(0.0, 0.0), PGESDD_VALUE(0.0, 0.0)
    };
    PGESDD_REAL_TYPE s[2] = {0};
    PGESDD_COMPLEX_TYPE u[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE vt[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE query_work[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = -1;
    int info = 0;

    TEST_CASE(PGESDD_LABEL ": workspace query reports positive size");
    PGESDD_CALL(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, query_work,
                &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, 0, PGESDD_LABEL " workspace query info");
    ASSERT_TRUE(PGESDD_QUERY_VALUE(query_work) > (PGESDD_REAL_TYPE)0, PGESDD_LABEL " workspace query size");
}

static void PGESDD_TEST_ZERO_SIZE(void) {
    char jobz = 'N';
    int m = 0;
    int n = 0;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESDD_COMPLEX_TYPE a[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE s[1] = {(PGESDD_REAL_TYPE)-1};
    PGESDD_COMPLEX_TYPE u[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE vt[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE work[8] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESDD_LABEL ": zero-size quick return succeeds");
    PGESDD_CALL(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork,
                rwork, iwork, &info);
    ASSERT_EQ_INT(info, 0, PGESDD_LABEL " zero-size info");
    PGESDD_ASSERT_REAL_EQ(s[0], (PGESDD_REAL_TYPE)-1, 1e-6);
}

static void PGESDD_TEST_DIAGONAL_SINGULAR_VALUES(void) {
    char jobz = 'N';
    int m = 2;
    int n = 2;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESDD_COMPLEX_TYPE a[4] = {
        PGESDD_VALUE(3.0, 0.0), PGESDD_VALUE(0.0, 0.0),
        PGESDD_VALUE(0.0, 0.0), PGESDD_VALUE(2.0, 0.0)
    };
    PGESDD_REAL_TYPE s[2] = {0, 0};
    PGESDD_COMPLEX_TYPE u[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE vt[1] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_COMPLEX_TYPE work[64] = {PGESDD_VALUE(0.0, 0.0)};
    PGESDD_REAL_TYPE rwork[16] = {0};
    int iwork[16] = {0};
    int lwork = 64;
    int info = 0;

    TEST_CASE(PGESDD_LABEL ": diagonal 2x2 matrix yields expected singular values");
    PGESDD_CALL(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork,
                rwork, iwork, &info);
    ASSERT_EQ_INT(info, 0, PGESDD_LABEL " diagonal 2x2 info");
    PGESDD_ASSERT_REAL_EQ(s[0], (PGESDD_REAL_TYPE)3.0, 1e-4);
    PGESDD_ASSERT_REAL_EQ(s[1], (PGESDD_REAL_TYPE)2.0, 1e-4);
}

static void PGESDD_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGESDD_LABEL " basic");
    PGESDD_TEST_INVALID_JOBZ();
    PGESDD_TEST_INVALID_M();
    PGESDD_TEST_INVALID_N();
    PGESDD_TEST_INVALID_LWORK();
    PGESDD_TEST_WORKSPACE_QUERY();
    PGESDD_TEST_ZERO_SIZE();
    PGESDD_TEST_DIAGONAL_SINGULAR_VALUES();
}

#endif