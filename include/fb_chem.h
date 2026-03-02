/**
 * fb_chem.h — Computational Chemistry & Materials Science (Section 18)
 *
 * Sequential CPU reference for ALCHEMI Toolkit-Ops style operations.
 * Implements neighbor lists, dispersion corrections, Ewald/PME electrostatics.
 */
#ifndef FB_CHEM_H
#define FB_CHEM_H

#include "fbr_export.h"

#include "fb_rng.h" /* fb_status_t */
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * 18.1 Neighbor Lists
 * ========================================================================= */

/**
 * fb_neighbor_list_allpairs — O(N²) all-pairs neighbor list.
 * @param positions    atom positions, shape n_atoms * 3
 * @param n_atoms      number of atoms
 * @param cutoff       interaction cutoff radius
 * @param neighbors    output: neighbor pairs [i,j] pairs, length 2 * n_pairs
 * @param num_pairs    output: number of pairs found
 * @param max_pairs    capacity of neighbors array (pairs)
 */
FBR_EXPORT fb_status_t fb_neighbor_list_allpairs(const float *positions, int n_atoms,
                                       float cutoff,
                                       int *neighbors, int *num_pairs,
                                       int max_pairs);

/**
 * fb_neighbor_list_celllist — cell-list algorithm (~O(N)) neighbor list.
 */
FBR_EXPORT fb_status_t fb_neighbor_list_celllist(const float *positions, int n_atoms,
                                       float cutoff,
                                       const float *cell, /* 3x3 */
                                       int *neighbors, int *num_pairs,
                                       int max_pairs);

/**
 * fb_neighbor_list_verlet — Verlet list with skin distance.
 */
FBR_EXPORT fb_status_t fb_neighbor_list_verlet(const float *positions, int n_atoms,
                                     float cutoff, float skin,
                                     int *neighbors, int *num_pairs,
                                     int max_pairs);

/* =========================================================================
 * 18.2 Dispersion Corrections
 * ========================================================================= */

/**
 * fb_dftd3_dispersion_energy — Grimme's D3 dispersion correction.
 * @param positions      shape n_atoms * 3
 * @param atomic_numbers atomic number for each atom (length n_atoms)
 * @param n_atoms        number of atoms
 * @param c6_params      C6 coefficients, shape n_atoms * n_atoms
 * @param energy         output: dispersion energy (scalar)
 */
FBR_EXPORT fb_status_t fb_dftd3_dispersion_energy(const float *positions,
                                        const int *atomic_numbers, int n_atoms,
                                        const float *c6_params, float *energy);

FBR_EXPORT fb_status_t fb_dftd3_dispersion_forces(const float *positions,
                                        const int *atomic_numbers, int n_atoms,
                                        const float *c6_params,
                                        float *forces /* n_atoms * 3 */);

FBR_EXPORT fb_status_t fb_dftd4_dispersion_energy(const float *positions,
                                        const int *atomic_numbers, int n_atoms,
                                        const float *c6_params,
                                        const float *polarizabilities,
                                        float *energy);

FBR_EXPORT fb_status_t fb_dftd4_dispersion_forces(const float *positions,
                                        const int *atomic_numbers, int n_atoms,
                                        const float *c6_params,
                                        const float *polarizabilities,
                                        float *forces);

/* =========================================================================
 * 18.3 Electrostatics
 * ========================================================================= */

/**
 * fb_ewald_energy — Ewald summation energy for periodic systems.
 * @param positions   shape n_atoms * 3
 * @param charges     partial charges (length n_atoms)
 * @param n_atoms     number of atoms
 * @param cell        3×3 cell matrix (row-major)
 * @param alpha       Ewald splitting parameter
 * @param kmax        maximum reciprocal space wave vector
 * @param energy      output: total electrostatic energy
 */
FBR_EXPORT fb_status_t fb_ewald_energy(const float *positions, const float *charges,
                             int n_atoms, const float *cell,
                             float alpha, int kmax, float *energy);

FBR_EXPORT fb_status_t fb_ewald_forces(const float *positions, const float *charges,
                             int n_atoms, const float *cell,
                             float alpha, int kmax,
                             float *forces /* n_atoms * 3 */);

/**
 * fb_pme_energy — Particle-Mesh Ewald energy.
 * @param grid_size   array of 3 ints for the PME grid
 * @param spline_order order of charge spreading spline (typically 4-6)
 */
FBR_EXPORT fb_status_t fb_pme_energy(const float *positions, const float *charges,
                           int n_atoms, const float *cell,
                           const int *grid_size, int spline_order,
                           float alpha, float *energy);

FBR_EXPORT fb_status_t fb_pme_forces(const float *positions, const float *charges,
                           int n_atoms, const float *cell,
                           const int *grid_size, int spline_order,
                           float alpha, float *forces);

/**
 * fb_pme_auto_energy / fb_pme_auto_forces — PME with automatic parameter tuning.
 * @param accuracy  target relative energy accuracy (e.g. 1e-5)
 */
FBR_EXPORT fb_status_t fb_pme_auto_energy(const float *positions, const float *charges,
                                int n_atoms, const float *cell,
                                float accuracy, float *energy);

FBR_EXPORT fb_status_t fb_pme_auto_forces(const float *positions, const float *charges,
                                int n_atoms, const float *cell,
                                float accuracy, float *forces);

/**
 * fb_coulomb_direct_energy — direct Coulomb sum (for small/non-periodic systems).
 */
FBR_EXPORT fb_status_t fb_coulomb_direct_energy(const float *positions,
                                      const float *charges, int n_atoms,
                                      float *energy);

FBR_EXPORT fb_status_t fb_coulomb_direct_forces(const float *positions,
                                      const float *charges, int n_atoms,
                                      float *forces);

#ifdef __cplusplus
}
#endif

#endif /* FB_CHEM_H */
