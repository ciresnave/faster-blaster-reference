/*
 * test_fb_chem_basic.c — Computational Chemistry (Section 18)
 *
 * Tests neighbor-list construction, Coulomb energy, and DFT-D3 dispersion.
 */
#include "fb_chem.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#include <string.h>

/* -------------------------------------------------------------------------
 * 18.1 Neighbor lists
 * ------------------------------------------------------------------------- */

static void test_allpairs_large_cutoff(void) {
    /* 3 atoms at (0,0,0), (1,0,0), (2,0,0) with cutoff=10 → 3 pairs */
    float pos[9] = {
        0.0f, 0.0f, 0.0f,
        1.0f, 0.0f, 0.0f,
        2.0f, 0.0f, 0.0f
    };
    int neighbors[20] = { 0 };
    int num_pairs = 0;
    fb_status_t st = fb_neighbor_list_allpairs(pos, 3, 10.0f,
                                               neighbors, &num_pairs, 10);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "allpairs large cutoff status");
    /* 3 atoms → 3 pairs (0-1, 0-2, 1-2) */
    ASSERT_EQ_INT(num_pairs, 3, "allpairs large cutoff: 3 pairs");
}

static void test_allpairs_small_cutoff(void) {
    /* Same 3 atoms, cutoff=1.1 → only adjacent pairs (0-1) and (1-2) = 2 pairs */
    float pos[9] = {
        0.0f, 0.0f, 0.0f,
        1.0f, 0.0f, 0.0f,
        2.0f, 0.0f, 0.0f
    };
    int neighbors[20] = { 0 };
    int num_pairs = 0;
    fb_status_t st = fb_neighbor_list_allpairs(pos, 3, 1.1f,
                                               neighbors, &num_pairs, 10);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "allpairs small cutoff status");
    ASSERT_EQ_INT(num_pairs, 2, "allpairs: only adjacent pairs within 1.1");
}

static void test_allpairs_single_atom(void) {
    /* Single atom: no pairs */
    float pos[3] = { 0.0f, 0.0f, 0.0f };
    int neighbors[10] = { 0 };
    int num_pairs = 0;
    fb_status_t st = fb_neighbor_list_allpairs(pos, 1, 100.0f,
                                               neighbors, &num_pairs, 5);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "allpairs single atom status");
    ASSERT_EQ_INT(num_pairs, 0, "single atom: 0 pairs");
}

/* -------------------------------------------------------------------------
 * 18.3 Coulomb direct energy
 * ------------------------------------------------------------------------- */

static void test_coulomb_opposite_charges(void) {
    /* Two unit charges ±1 at distance 1 → E = q1*q2/r = -1/1 = -1 (atomic units) */
    float pos[6]     = { 0.0f, 0.0f, 0.0f,  1.0f, 0.0f, 0.0f };
    float charges[2] = { 1.0f, -1.0f };
    float energy     = 0.0f;
    fb_status_t st = fb_coulomb_direct_energy(pos, charges, 2, &energy);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "coulomb energy status");
    ASSERT_EQ_FLT(energy, -1.0f, 1e-4f, "Coulomb E(+1,-1 at d=1) = -1");
}

static void test_coulomb_same_charges(void) {
    /* Two +1 charges at distance 2 → E = +1/2 = 0.5 */
    float pos[6]     = { 0.0f, 0.0f, 0.0f,  2.0f, 0.0f, 0.0f };
    float charges[2] = { 1.0f, 1.0f };
    float energy     = 0.0f;
    fb_status_t st = fb_coulomb_direct_energy(pos, charges, 2, &energy);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "coulomb same charges status");
    ASSERT_EQ_FLT(energy, 0.5f, 1e-4f, "Coulomb E(+1,+1 at d=2) = 0.5");
}

/* -------------------------------------------------------------------------
 * 18.2 Dispersion corrections (smoke tests — sign / status checks)
 * ------------------------------------------------------------------------- */

static void test_dftd3_energy_sign(void) {
    /* 2 carbon atoms (Z=6) at distance 3 Å — D3 dispersion is attractive (E<0) */
    float pos[6]     = { 0.0f, 0.0f, 0.0f,  3.0f, 0.0f, 0.0f };
    int   Z[2]       = { 6, 6 };
    /* Approximate C6(C-C) ≈ 18.0 a.u. */
    float c6[4]      = { 18.0f, 18.0f, 18.0f, 18.0f };
    float energy     = 0.0f;
    fb_status_t st = fb_dftd3_dispersion_energy(pos, Z, 2, c6, &energy);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "dftd3 energy status");
    ASSERT_TRUE(energy < 0.0f, "dftd3 dispersion energy < 0 (attractive)");
}

static void test_dftd3_forces_status(void) {
    float pos[6]  = { 0.0f, 0.0f, 0.0f,  3.0f, 0.0f, 0.0f };
    int   Z[2]    = { 6, 6 };
    float c6[4]   = { 18.0f, 18.0f, 18.0f, 18.0f };
    float forces[6] = { 0 };
    fb_status_t st = fb_dftd3_dispersion_forces(pos, Z, 2, c6, forces);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "dftd3 forces status");
    /* By Newton's third law, forces on atoms must be equal and opposite in x */
    ASSERT_EQ_FLT(forces[0] + forces[3], 0.0f, 1e-4f, "dftd3 fx: action-reaction");
}

/* =========================================================================
 * main
 * ========================================================================= */

int main(void) {
    printf("=== fb_chem tests (Section 18) ===\n");

    test_allpairs_large_cutoff();
    test_allpairs_small_cutoff();
    test_allpairs_single_atom();
    test_coulomb_opposite_charges();
    test_coulomb_same_charges();
    test_dftd3_energy_sign();
    test_dftd3_forces_status();

    printf("Results: %d/%d passed\n",
           global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
