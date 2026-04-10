/* Focused tests for slasd7_ */
#include "../test_common.h"

#include <stdlib.h>
#include <string.h>

extern void slasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, float *d, float *z, float *zw, float *vf,
                    float *vfw, float *vl, float *vlw, float *alpha, float *beta, float *dsigma, int *idx, int *idxp,
                    int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *c,
                    float *s, int *info);

typedef struct {
    int icompq;
    int nl;
    int nr;
    int sqre;
    int k;
    float d[6];
    float z[6];
    float zw[6];
    float vf[6];
    float vfw[6];
    float vl[6];
    float vlw[6];
    float alpha;
    float beta;
    float dsigma[6];
    int idx[6];
    int idxp[6];
    int idxq[6];
    int perm[6];
    int givptr;
    int givcol[20];
    int ldgcol;
    float givnum[20];
    int ldgnum;
    float c;
    float s;
    int info;
} slasd7_fixture_t;

static void init_slasd7_fixture(slasd7_fixture_t *fixture) {
    memset(fixture, 0, sizeof(*fixture));
    fixture->icompq = 0;
    fixture->nl = 1;
    fixture->nr = 1;
    fixture->sqre = 0;
    fixture->alpha = 1.0F;
    fixture->beta = 0.5F;
    fixture->ldgcol = 3;
    fixture->ldgnum = 3;
    fixture->d[1] = 1.0F;
    fixture->d[2] = 2.0F;
    fixture->d[3] = 3.0F;
    fixture->vf[1] = 1.0F;
    fixture->vl[1] = 1.0F;
    fixture->idxq[1] = 1;
    fixture->idxq[2] = 2;
    fixture->idxq[3] = 3;
}

static void call_slasd7(slasd7_fixture_t *fixture) {
    slasd7_(&fixture->icompq, &fixture->nl, &fixture->nr, &fixture->sqre, &fixture->k, &fixture->d[1], &fixture->z[1],
            &fixture->zw[1], &fixture->vf[1], &fixture->vfw[1], &fixture->vl[1], &fixture->vlw[1], &fixture->alpha,
            &fixture->beta, &fixture->dsigma[1], &fixture->idx[1], &fixture->idxp[1], &fixture->idxq[1],
            &fixture->perm[1], &fixture->givptr, &fixture->givcol[4], &fixture->ldgcol, &fixture->givnum[4],
            &fixture->ldgnum, &fixture->c, &fixture->s, &fixture->info);
}

static void test_slasd7_basic(void) {
    TEST_SUITE("slasd7_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        slasd7_fixture_t fixture;
        init_slasd7_fixture(&fixture);
        fixture.icompq = -1;
        call_slasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -1, "slasd7 invalid icompq");
    }

    TEST_CASE("Rejects NL smaller than one");
    {
        slasd7_fixture_t fixture;
        init_slasd7_fixture(&fixture);
        fixture.nl = 0;
        call_slasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -2, "slasd7 invalid nl");
    }

    TEST_CASE("Rejects NR smaller than one");
    {
        slasd7_fixture_t fixture;
        init_slasd7_fixture(&fixture);
        fixture.nr = 0;
        call_slasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -3, "slasd7 invalid nr");
    }

    TEST_CASE("Rejects SQRE outside the supported range");
    {
        slasd7_fixture_t fixture;
        init_slasd7_fixture(&fixture);
        fixture.sqre = 2;
        call_slasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -4, "slasd7 invalid sqre");
    }

    TEST_CASE("Rejects LDGCOL smaller than N");
    {
        slasd7_fixture_t fixture;
        init_slasd7_fixture(&fixture);
        fixture.ldgcol = 2;
        call_slasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -22, "slasd7 invalid ldgcol");
    }

    TEST_CASE("Rejects LDGNUM smaller than N");
    {
        slasd7_fixture_t fixture;
        init_slasd7_fixture(&fixture);
        fixture.ldgnum = 2;
        call_slasd7(&fixture);
        ASSERT_EQ_INT(fixture.info, -24, "slasd7 invalid ldgnum");
    }
}

int main(void) {
    srand(42);
    test_slasd7_basic();
    print_test_summary("slasd7_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
