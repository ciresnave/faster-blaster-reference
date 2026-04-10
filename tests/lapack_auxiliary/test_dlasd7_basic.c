/* Focused tests for dlasd7_ */
#include "../test_common.h"

#include <stdlib.h>
#include <string.h>

extern void dlasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, double *d, double *z, double *zw, double *vf,
                    double *vfw, double *vl, double *vlw, double *alpha, double *beta, double *dsigma, int *idx,
                    int *idxp, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum,
                    double *c, double *s, int *info);

typedef struct {
    int icompq;
    int nl;
    int nr;
    int sqre;
    int k;
    double d[6];
    double z[6];
    double zw[6];
    double vf[6];
    double vfw[6];
    double vl[6];
    double vlw[6];
    double alpha;
    double beta;
    double dsigma[6];
    int idx[6];
    int idxp[6];
    int idxq[6];
    int perm[6];
    int givptr;
    int givcol[20];
    int ldgcol;
    double givnum[20];
    int ldgnum;
    double c;
    double s;
    int info;
} dlasd7_fixture_t;

static void init_dlasd7_fixture(dlasd7_fixture_t *fixture) {
    memset(fixture, 0, sizeof(*fixture));
    fixture->icompq = 0;
    fixture->nl = 1;
    fixture->nr = 1;
    fixture->sqre = 0;
    fixture->alpha = 1.0;
    fixture->beta = 0.5;
    fixture->ldgcol = 3;
    fixture->ldgnum = 3;
    fixture->d[1] = 1.0;
    fixture->d[2] = 2.0;
    fixture->d[3] = 3.0;
    fixture->vf[1] = 1.0;
    fixture->vl[1] = 1.0;
    fixture->idxq[1] = 1;
    fixture->idxq[2] = 2;
    fixture->idxq[3] = 3;
}

static void call_dlasd7(dlasd7_fixture_t *fixture) {
    dlasd7_(&fixture->icompq, &fixture->nl, &fixture->nr, &fixture->sqre, &fixture->k, &fixture->d[1], &fixture->z[1],
            &fixture->zw[1], &fixture->vf[1], &fixture->vfw[1], &fixture->vl[1], &fixture->vlw[1], &fixture->alpha,
            &fixture->beta, &fixture->dsigma[1], &fixture->idx[1], &fixture->idxp[1], &fixture->idxq[1],
            &fixture->perm[1], &fixture->givptr, &fixture->givcol[4], &fixture->ldgcol, &fixture->givnum[4],
            &fixture->ldgnum, &fixture->c, &fixture->s, &fixture->info);
}

static void test_dlasd7_basic(void) {
    TEST_SUITE("dlasd7_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        dlasd7_fixture_t fixture;
        init_dlasd7_fixture(&fixture);
        fixture.icompq = -1;
        call_dlasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -1, "dlasd7 invalid icompq");
    }

    TEST_CASE("Rejects NL smaller than one");
    {
        dlasd7_fixture_t fixture;
        init_dlasd7_fixture(&fixture);
        fixture.nl = 0;
        call_dlasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -2, "dlasd7 invalid nl");
    }

    TEST_CASE("Rejects NR smaller than one");
    {
        dlasd7_fixture_t fixture;
        init_dlasd7_fixture(&fixture);
        fixture.nr = 0;
        call_dlasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -3, "dlasd7 invalid nr");
    }

    TEST_CASE("Rejects SQRE outside the supported range");
    {
        dlasd7_fixture_t fixture;
        init_dlasd7_fixture(&fixture);
        fixture.sqre = 2;
        call_dlasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -4, "dlasd7 invalid sqre");
    }

    TEST_CASE("Rejects LDGCOL smaller than N");
    {
        dlasd7_fixture_t fixture;
        init_dlasd7_fixture(&fixture);
        fixture.ldgcol = 2;
        call_dlasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -22, "dlasd7 invalid ldgcol");
    }

    TEST_CASE("Rejects LDGNUM smaller than N");
    {
        dlasd7_fixture_t fixture;
        init_dlasd7_fixture(&fixture);
        fixture.ldgnum = 2;
        call_dlasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -24, "dlasd7 invalid ldgnum");
    }
}

int main(void) {
    srand(42);
    test_dlasd7_basic();
    print_test_summary("dlasd7_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
