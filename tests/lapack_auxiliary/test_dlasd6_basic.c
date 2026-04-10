/* Focused tests for dlasd6_ */
#include "../test_common.h"

#include <stdlib.h>
#include <string.h>

extern void dlasd6_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *vf, double *vl, double *alpha,
                    double *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum,
                    int *ldgnum, double *poles, double *difl, double *difr, double *z, int *k, double *c, double *s,
                    double *work, int *iwork, int *info);

typedef struct {
    int icompq;
    int nl;
    int nr;
    int sqre;
    double d[4];
    double vf[4];
    double vl[4];
    double alpha;
    double beta;
    int idxq[4];
    int perm[4];
    int givptr;
    int givcol[20];
    int ldgcol;
    double givnum[20];
    int ldgnum;
    double poles[20];
    double difl[4];
    double difr[4];
    double z[4];
    int k;
    double c;
    double s;
    double work[32];
    int iwork[32];
    int info;
} dlasd6_fixture_t;

static void init_dlasd6_fixture(dlasd6_fixture_t *fixture) {
    memset(fixture, 0, sizeof(*fixture));
    fixture->icompq = 0;
    fixture->nl = 1;
    fixture->nr = 1;
    fixture->sqre = 0;
    fixture->d[1] = 1.0;
    fixture->d[2] = 2.0;
    fixture->d[3] = 3.0;
    fixture->vf[1] = 1.0;
    fixture->vl[1] = 1.0;
    fixture->alpha = 1.0;
    fixture->beta = 0.5;
    fixture->idxq[1] = 1;
    fixture->idxq[2] = 2;
    fixture->idxq[3] = 3;
    fixture->perm[1] = 1;
    fixture->perm[2] = 2;
    fixture->perm[3] = 3;
    fixture->ldgcol = 3;
    fixture->ldgnum = 3;
    fixture->info = 0;
}

static void call_dlasd6(dlasd6_fixture_t *fixture) {
    dlasd6_(&fixture->icompq, &fixture->nl, &fixture->nr, &fixture->sqre, &fixture->d[1], &fixture->vf[1],
            &fixture->vl[1], &fixture->alpha, &fixture->beta, &fixture->idxq[1], &fixture->perm[1], &fixture->givptr,
            &fixture->givcol[4], &fixture->ldgcol, &fixture->givnum[4], &fixture->ldgnum, &fixture->poles[4],
            &fixture->difl[1], &fixture->difr[1], &fixture->z[1], &fixture->k, &fixture->c, &fixture->s,
            &fixture->work[1], &fixture->iwork[1], &fixture->info);
}

static void test_dlasd6_basic(void) {
    TEST_SUITE("dlasd6_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        dlasd6_fixture_t fixture;
        init_dlasd6_fixture(&fixture);
        fixture.icompq = -1;
        call_dlasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -1, "dlasd6 invalid icompq");
    }

    TEST_CASE("Rejects NL smaller than one");
    {
        dlasd6_fixture_t fixture;
        init_dlasd6_fixture(&fixture);
        fixture.nl = 0;
        call_dlasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -2, "dlasd6 invalid nl");
    }

    TEST_CASE("Rejects NR smaller than one");
    {
        dlasd6_fixture_t fixture;
        init_dlasd6_fixture(&fixture);
        fixture.nr = 0;
        call_dlasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -3, "dlasd6 invalid nr");
    }

    TEST_CASE("Rejects SQRE outside the supported range");
    {
        dlasd6_fixture_t fixture;
        init_dlasd6_fixture(&fixture);
        fixture.sqre = 2;
        call_dlasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -4, "dlasd6 invalid sqre");
    }

    TEST_CASE("Rejects LDGCOL smaller than N");
    {
        dlasd6_fixture_t fixture;
        init_dlasd6_fixture(&fixture);
        fixture.ldgcol = 2;
        call_dlasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -14, "dlasd6 invalid ldgcol");
    }

    TEST_CASE("Rejects LDGNUM smaller than N");
    {
        dlasd6_fixture_t fixture;
        init_dlasd6_fixture(&fixture);
        fixture.ldgnum = 2;
        call_dlasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -16, "dlasd6 invalid ldgnum");
    }
}

int main(void) {
    srand(42);
    test_dlasd6_basic();
    print_test_summary("dlasd6_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
