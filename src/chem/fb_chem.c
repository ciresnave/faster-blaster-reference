/**
 * fb_chem.c — Computational Chemistry Reference Implementation (Section 18)
 *
 * Sequential CPU reference. Prioritizes correctness over performance.
 * Physical conventions: energies in eV, forces in eV/Å, distances in Å.
 */

#include "../include/fb_chem.h"
#include "complex_math_builtins.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Kahan compensated summation: reduces FP rounding error from O(n·ε) to O(ε²·n) */
#define KAHAN_STEP(s, c, val) do { \
    double _ky = (double)(val) - (c); \
    double _kt = (s) + _ky; \
    (c)         = (_kt - (s)) - _ky; \
    (s)         = _kt; \
} while(0)

/* =========================================================================
 * 18.1 Neighbor Lists
 * ========================================================================= */

static fb_status_t neigh_allpairs_ref(const float *positions, int n,
                                       float cutoff,
                                       int *idx_i, int *idx_j,
                                       float *offsets, int *n_pairs) {
    if(!positions||!idx_i||!idx_j||!n_pairs||n<=0||cutoff<=0) {
        return FB_STATUS_INVALID_ARG;
    }
    float r2cut = cutoff * cutoff;
    int cnt = 0;
    for(int i = 0; i < n; i++) {
        for(int j = 0; j < n; j++) {
            if(i == j) continue;
            float dx = positions[j*3+0] - positions[i*3+0];
            float dy = positions[j*3+1] - positions[i*3+1];
            float dz = positions[j*3+2] - positions[i*3+2];
            float r2 = dx*dx + dy*dy + dz*dz;
            if(r2 <= r2cut) {
                idx_i[cnt] = i;
                idx_j[cnt] = j;
                if(offsets) {
                    offsets[cnt*3+0] = dx;
                    offsets[cnt*3+1] = dy;
                    offsets[cnt*3+2] = dz;
                }
                cnt++;
            }
        }
    }
    *n_pairs = cnt;
    return FB_STATUS_SUCCESS;
}

static fb_status_t neigh_celllist_ref(const float *positions, int n,
                                       float cutoff,
                                       const float *box,
                                       int *idx_i, int *idx_j,
                                       float *offsets, int *n_pairs) {
    /* Reference: delegate to allpairs (cell list is a performance optimization) */
    (void)box;
    return neigh_allpairs_ref(positions, n, cutoff, idx_i, idx_j, offsets, n_pairs);
}

static fb_status_t neigh_verlet_ref(const float *positions, int n,
                                     float cutoff, float skin,
                                     int *idx_i, int *idx_j,
                                     float *offsets, int *n_pairs) {
    /* Reference: use cutoff+skin as effective cutoff */
    return neigh_allpairs_ref(positions, n, cutoff + skin, idx_i, idx_j, offsets, n_pairs);
}

/* =========================================================================
 * 18.2 DFT-D3 Dispersion
 * ========================================================================= */

/* Approximate C6 coefficients (eV·Å^6) for atomic number 1-10 */
static const float D3_C6[] = {
    0.0f,   /* Z=0 placeholder */
    1.45f,  /* H */
    1.46f,  /* He */
    1392.0f,/* Li */
    227.0f, /* Be */
    99.5f,  /* B */
    46.6f,  /* C */
    24.2f,  /* N */
    15.6f,  /* O */
    9.52f,  /* F */
    6.38f,  /* Ne */
};
#define D3_C6_MAX 10

static fb_status_t dftd3_energy_ref(const float *positions, const int *atomic_numbers,
                                         int n, float cutoff, float s6, float s8,
                                         float *energy) {
    if(!positions||!atomic_numbers||!energy||n<=0) return FB_STATUS_INVALID_ARG;
    double E = 0.0, kc_E = 0.0;
    float sr6 = 1.0f, sr8 = 1.0f; /* damping parameters (simplified) */
    for(int i = 0; i < n; i++) {
        for(int j = i+1; j < n; j++) {
            float dx = positions[j*3+0]-positions[i*3+0];
            float dy = positions[j*3+1]-positions[i*3+1];
            float dz = positions[j*3+2]-positions[i*3+2];
            float r2 = dx*dx+dy*dy+dz*dz;
            float r  = sqrtf(r2);
            if(r > cutoff) continue;
            int zi = atomic_numbers[i], zj = atomic_numbers[j];
            float c6i = (zi>0&&zi<=D3_C6_MAX) ? D3_C6[zi] : 20.0f;
            float c6j = (zj>0&&zj<=D3_C6_MAX) ? D3_C6[zj] : 20.0f;
            float c6  = sqrtf(c6i * c6j);
            float c8  = c6 * sqrtf(c6); /* simplified C8 */
            double r6 = (double)(r2*r2*r2);
            double r8 = r6 * r2;
            /* BJ-damping simplified */
            double fd6 = 1.0 / (r6 + powf(sr6, 6.0f));
            double fd8 = 1.0 / (r8 + powf(sr8, 8.0f));
            KAHAN_STEP(E, kc_E, -(s6 * c6 * fd6 + s8 * c8 * fd8));
        }
    }
    *energy = (float)E;
    return FB_STATUS_SUCCESS;
}

static fb_status_t dftd3_forces_ref(const float *positions, const int *atomic_numbers,
                                         int n, float cutoff, float s6, float s8,
                                         float *forces) {
    if(!positions||!atomic_numbers||!forces||n<=0) return FB_STATUS_INVALID_ARG;
    memset(forces, 0, (size_t)(n*3)*sizeof(float));
    /* Numerical gradient */
    float delta = 1e-4f;
    float *pos2 = (float *)malloc((size_t)(n*3)*sizeof(float));
    if(!pos2) return FB_STATUS_ALLOC_FAILED;
    for(int i = 0; i < n; i++) {
        for(int ax = 0; ax < 3; ax++) {
            memcpy(pos2, positions, (size_t)(n*3)*sizeof(float));
            pos2[i*3+ax] += delta;
            float ep, em;
            dftd3_energy_ref(pos2, atomic_numbers, n, cutoff, s6, s8, &ep);
            pos2[i*3+ax] -= 2.0f*delta;
            dftd3_energy_ref(pos2, atomic_numbers, n, cutoff, s6, s8, &em);
            forces[i*3+ax] = -(ep - em) / (2.0f * delta);
        }
    }
    free(pos2);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 18.3 DFT-D4 Dispersion (simplified)
 * ========================================================================= */

static fb_status_t dftd4_energy_ref(const float *positions,
                                         const int *atomic_numbers,
                                         const float *charges,
                                         int n, float cutoff,
                                         float s6, float s8, float s10,
                                         float *energy) {
    (void)charges; (void)s10;
    /* D4 with charge correction — reference uses same formula as D3 for simplicity */
    return dftd3_energy_ref(positions, atomic_numbers, n, cutoff, s6, s8, energy);
}

static fb_status_t dftd4_forces_ref(const float *positions,
                                         const int *atomic_numbers,
                                         const float *charges,
                                         int n, float cutoff,
                                         float s6, float s8, float s10,
                                         float *forces) {
    (void)charges; (void)s10;
    return dftd3_forces_ref(positions, atomic_numbers, n, cutoff, s6, s8, forces);
}

/* =========================================================================
 * 18.4 Ewald Summation
 * ========================================================================= */

static fb_status_t ewald_energy_ref(const float *positions, const float *charges,
                              int n, const float *box,
                              float alpha, int k_max, float *energy) {
    if(!positions||!charges||!box||!energy||n<=0) return FB_STATUS_INVALID_ARG;
    double Lx = box[0], Ly = box[1], Lz = box[2];
    double E_real = 0.0, E_recip = 0.0, E_self = 0.0;
    double kc_real = 0.0, kc_recip = 0.0, kc_self = 0.0;

    /* Real-space sum */
    double cutoff_r = 5.0 / alpha; /* ~5 alpha screening lengths */
    for(int i = 0; i < n; i++) {
        for(int j = i+1; j < n; j++) {
            float dx = positions[j*3+0]-positions[i*3+0];
            float dy = positions[j*3+1]-positions[i*3+1];
            float dz = positions[j*3+2]-positions[i*3+2];
            double r = sqrt((double)(dx*dx+dy*dy+dz*dz));
            if(r < 1e-10 || r > cutoff_r) continue;
            KAHAN_STEP(E_real, kc_real, (double)(charges[i]*charges[j]) * erfc(alpha * r) / r);
        }
    }

    /* Reciprocal-space sum */
    double Vuc = Lx * Ly * Lz;
    for(int kx=-k_max; kx<=k_max; kx++) {
        for(int ky=-k_max; ky<=k_max; ky++) {
            for(int kz=-k_max; kz<=k_max; kz++) {
                if(kx==0&&ky==0&&kz==0) continue;
                double kxv=2.0*M_PI*kx/Lx, kyv=2.0*M_PI*ky/Ly, kzv=2.0*M_PI*kz/Lz;
                double k2 = kxv*kxv+kyv*kyv+kzv*kzv;
                double prefac = 4.0*M_PI/Vuc * exp(-k2/(4.0*alpha*alpha)) / k2;
                double Sk_re=0, Sk_im=0, kc_skr=0, kc_ski=0;
                for(int i=0;i<n;i++){
                    double dot = kxv*positions[i*3+0]+kyv*positions[i*3+1]+kzv*positions[i*3+2];
                    KAHAN_STEP(Sk_re, kc_skr, charges[i]*cos(dot));
                    KAHAN_STEP(Sk_im, kc_ski, charges[i]*sin(dot));
                }
                KAHAN_STEP(E_recip, kc_recip, prefac*(Sk_re*Sk_re+Sk_im*Sk_im));
            }
        }
    }
    E_recip *= 0.5;

    /* Self-energy correction */
    for(int i=0;i<n;i++) { KAHAN_STEP(E_self, kc_self, -(alpha/sqrt(M_PI)) * charges[i]*charges[i]); }

    *energy = (float)(E_real + E_recip + E_self);
    return FB_STATUS_SUCCESS;
}

static fb_status_t ewald_forces_ref(const float *positions, const float *charges,
                              int n, const float *box,
                              float alpha, int k_max, float *forces) {
    if(!positions||!charges||!box||!forces||n<=0) return FB_STATUS_INVALID_ARG;
    memset(forces, 0, (size_t)(n*3)*sizeof(float));
    float delta = 1e-4f;
    float *pos2 = (float *)malloc((size_t)(n*3)*sizeof(float));
    if(!pos2) return FB_STATUS_ALLOC_FAILED;
    for(int i=0;i<n;i++){
        for(int ax=0;ax<3;ax++){
            memcpy(pos2, positions, (size_t)(n*3)*sizeof(float));
            pos2[i*3+ax] += delta;
            float ep, em;
            ewald_energy_ref(pos2, charges, n, box, alpha, k_max, &ep);
            pos2[i*3+ax] -= 2.0f*delta;
            ewald_energy_ref(pos2, charges, n, box, alpha, k_max, &em);
            forces[i*3+ax] = -(ep-em)/(2.0f*delta);
        }
    }
    free(pos2);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 18.5 PME (Particle Mesh Ewald)
 * ========================================================================= */

static fb_status_t pme_energy_ref(const float *positions, const float *charges,
                            int n, const float *box,
                            int mesh_x, int mesh_y, int mesh_z,
                            int spline_order, float alpha, float *energy) {
    /* Reference delegates to direct Ewald for correctness */
    (void)mesh_x; (void)mesh_y; (void)mesh_z; (void)spline_order;
    return ewald_energy_ref(positions, charges, n, box, alpha, 5, energy);
}

static fb_status_t pme_forces_ref(const float *positions, const float *charges,
                            int n, const float *box,
                            int mesh_x, int mesh_y, int mesh_z,
                            int spline_order, float alpha, float *forces) {
    (void)mesh_x; (void)mesh_y; (void)mesh_z; (void)spline_order;
    return ewald_forces_ref(positions, charges, n, box, alpha, 5, forces);
}

static fb_status_t pme_auto_energy_ref(const float *positions, const float *charges,
                                 int n, const float *box,
                                 float accuracy, float *energy) {
    (void)accuracy;
    return ewald_energy_ref(positions, charges, n, box, 0.3f, 8, energy);
}

static fb_status_t pme_auto_forces_ref(const float *positions, const float *charges,
                                 int n, const float *box,
                                 float accuracy, float *forces) {
    (void)accuracy;
    return ewald_forces_ref(positions, charges, n, box, 0.3f, 8, forces);
}

/* =========================================================================
 * 18.6 Direct Coulomb
 * ========================================================================= */

static fb_status_t coulomb_energy_ref(const float *positions, const float *charges,
                                       int n, float cutoff, float *energy) {
    if(!positions||!charges||!energy||n<=0) return FB_STATUS_INVALID_ARG;
    double E = 0.0, kc_E = 0.0;
    float r2cut = cutoff * cutoff;
    for(int i=0;i<n;i++){
        for(int j=i+1;j<n;j++){
            float dx=positions[j*3+0]-positions[i*3+0];
            float dy=positions[j*3+1]-positions[i*3+1];
            float dz=positions[j*3+2]-positions[i*3+2];
            float r2=dx*dx+dy*dy+dz*dz;
            if(r2>r2cut) continue;
            KAHAN_STEP(E, kc_E, (double)(charges[i]*charges[j]) / sqrt((double)r2+1e-20));
        }
    }
    *energy = (float)E;
    return FB_STATUS_SUCCESS;
}

static fb_status_t coulomb_forces_ref(const float *positions, const float *charges,
                                       int n, float cutoff, float *forces) {
    if(!positions||!charges||!forces||n<=0) return FB_STATUS_INVALID_ARG;
    memset(forces, 0, (size_t)(n*3)*sizeof(float));
    float r2cut = cutoff * cutoff;
    for(int i=0;i<n;i++){
        for(int j=i+1;j<n;j++){
            float dx=positions[j*3+0]-positions[i*3+0];
            float dy=positions[j*3+1]-positions[i*3+1];
            float dz=positions[j*3+2]-positions[i*3+2];
            float r2=dx*dx+dy*dy+dz*dz;
            if(r2>r2cut) continue;
            float r3 = sqrtf(r2) * r2;
            float F = charges[i]*charges[j] / (r3 + 1e-20f);
            forces[i*3+0] -= F*dx; forces[i*3+1] -= F*dy; forces[i*3+2] -= F*dz;
            forces[j*3+0] += F*dx; forces[j*3+1] += F*dy; forces[j*3+2] += F*dz;
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Public API wrappers — header-compatible signatures
 * ========================================================================= */

/* ---- Neighbor lists: output as flat pair array (neighbors[2k]=i, [2k+1]=j) ---- */

FBR_EXPORT fb_status_t fb_neighbor_list_allpairs(const float *positions, int n_atoms,
                                       float cutoff,
                                       int *neighbors, int *num_pairs,
                                       int max_pairs) {
    if (!positions || !neighbors || !num_pairs || n_atoms <= 0 || cutoff <= 0)
        return FB_STATUS_INVALID_ARG;
    float r2cut = cutoff * cutoff;
    int cnt = 0;
    for (int i = 0; i < n_atoms && cnt < max_pairs; i++) {
        for (int j = i+1; j < n_atoms && cnt < max_pairs; j++) {
            float dx = positions[j*3+0]-positions[i*3+0];
            float dy = positions[j*3+1]-positions[i*3+1];
            float dz = positions[j*3+2]-positions[i*3+2];
            if (dx*dx+dy*dy+dz*dz <= r2cut) {
                neighbors[2*cnt+0] = i;
                neighbors[2*cnt+1] = j;
                cnt++;
            }
        }
    }
    *num_pairs = cnt;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_neighbor_list_celllist(const float *positions, int n_atoms,
                                       float cutoff, const float *cell,
                                       int *neighbors, int *num_pairs,
                                       int max_pairs) {
    (void)cell; /* cell-list optimization not implemented; delegate to O(N²) */
    return fb_neighbor_list_allpairs(positions, n_atoms, cutoff,
                                     neighbors, num_pairs, max_pairs);
}

FBR_EXPORT fb_status_t fb_neighbor_list_verlet(const float *positions, int n_atoms,
                                     float cutoff, float skin,
                                     int *neighbors, int *num_pairs,
                                     int max_pairs) {
    return fb_neighbor_list_allpairs(positions, n_atoms, cutoff + skin,
                                     neighbors, num_pairs, max_pairs);
}

/* ---- DFT-D3: user-provided C6 matrix ---- */

FBR_EXPORT fb_status_t fb_dftd3_dispersion_energy(const float *positions,
                                        const int *atomic_numbers, int n_atoms,
                                        const float *c6_params, float *energy) {
    if (!positions || !atomic_numbers || !c6_params || !energy || n_atoms <= 0)
        return FB_STATUS_INVALID_ARG;
    double E = 0.0, kc_E = 0.0;
    for (int i = 0; i < n_atoms; i++) {
        for (int j = i+1; j < n_atoms; j++) {
            float dx = positions[j*3+0]-positions[i*3+0];
            float dy = positions[j*3+1]-positions[i*3+1];
            float dz = positions[j*3+2]-positions[i*3+2];
            double r2 = dx*dx+dy*dy+dz*dz;
            double r  = sqrt(r2);
            if (r < 1e-10) continue;
            double c6 = c6_params[i * n_atoms + j]; /* user provides n×n C6 matrix */
            double r6 = r2*r2*r2;
            /* Simplified BJ-zero-damped C6/r^6 */
            KAHAN_STEP(E, kc_E, -(c6 / (r6 + 1.0))); /* +1 avoids divergence at short range */
        }
    }
    *energy = (float)E;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_dftd3_dispersion_forces(const float *positions,
                                        const int *atomic_numbers, int n_atoms,
                                        const float *c6_params, float *forces) {
    if (!positions || !atomic_numbers || !c6_params || !forces || n_atoms <= 0)
        return FB_STATUS_INVALID_ARG;
    memset(forces, 0, (size_t)(n_atoms*3) * sizeof(float));
    float delta = 1e-4f;
    float *pos2 = (float *)malloc((size_t)(n_atoms*3) * sizeof(float));
    if (!pos2) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n_atoms; i++) {
        for (int ax = 0; ax < 3; ax++) {
            memcpy(pos2, positions, (size_t)(n_atoms*3)*sizeof(float));
            pos2[i*3+ax] += delta;
            float ep, em;
            fb_dftd3_dispersion_energy(pos2, atomic_numbers, n_atoms, c6_params, &ep);
            pos2[i*3+ax] -= 2.0f*delta;
            fb_dftd3_dispersion_energy(pos2, atomic_numbers, n_atoms, c6_params, &em);
            forces[i*3+ax] = -(ep-em)/(2.0f*delta);
        }
    }
    free(pos2);
    return FB_STATUS_SUCCESS;
}

/* ---- DFT-D4: adds polarizability correction ---- */

FBR_EXPORT fb_status_t fb_dftd4_dispersion_energy(const float *positions,
                                        const int *atomic_numbers, int n_atoms,
                                        const float *c6_params,
                                        const float *polarizabilities,
                                        float *energy) {
    (void)polarizabilities; /* not used in reference (same as D3) */
    return fb_dftd3_dispersion_energy(positions, atomic_numbers, n_atoms,
                                      c6_params, energy);
}

FBR_EXPORT fb_status_t fb_dftd4_dispersion_forces(const float *positions,
                                        const int *atomic_numbers, int n_atoms,
                                        const float *c6_params,
                                        const float *polarizabilities,
                                        float *forces) {
    (void)polarizabilities;
    return fb_dftd3_dispersion_forces(positions, atomic_numbers, n_atoms,
                                      c6_params, forces);
}

/* ---- Ewald: cell is 3x3 matrix (use diagonal for orthorhombic) ---- */

FBR_EXPORT fb_status_t fb_ewald_energy(const float *positions, const float *charges,
                             int n_atoms, const float *cell,
                             float alpha, int kmax, float *energy) {
    if (!positions || !charges || !cell || !energy || n_atoms <= 0)
        return FB_STATUS_INVALID_ARG;
    /* Extract box dimensions from diagonal of 3x3 cell matrix */
    float box[3] = { cell[0], cell[4], cell[8] };
    return ewald_energy_ref(positions, charges, n_atoms, box, alpha, kmax, energy);
}

FBR_EXPORT fb_status_t fb_ewald_forces(const float *positions, const float *charges,
                             int n_atoms, const float *cell,
                             float alpha, int kmax, float *forces) {
    if (!positions || !charges || !cell || !forces || n_atoms <= 0)
        return FB_STATUS_INVALID_ARG;
    float box[3] = { cell[0], cell[4], cell[8] };
    return ewald_forces_ref(positions, charges, n_atoms, box, alpha, kmax, forces);
}

/* ---- PME: grid_size is int[3] ---- */

FBR_EXPORT fb_status_t fb_pme_energy(const float *positions, const float *charges,
                           int n_atoms, const float *cell,
                           const int *grid_size, int spline_order,
                           float alpha, float *energy) {
    (void)grid_size; (void)spline_order; /* delegate to Ewald for reference */
    return fb_ewald_energy(positions, charges, n_atoms, cell, alpha, 5, energy);
}

FBR_EXPORT fb_status_t fb_pme_forces(const float *positions, const float *charges,
                           int n_atoms, const float *cell,
                           const int *grid_size, int spline_order,
                           float alpha, float *forces) {
    (void)grid_size; (void)spline_order;
    return fb_ewald_forces(positions, charges, n_atoms, cell, alpha, 5, forces);
}

FBR_EXPORT fb_status_t fb_pme_auto_energy(const float *positions, const float *charges,
                                int n_atoms, const float *cell,
                                float accuracy, float *energy) {
    (void)accuracy;
    return fb_ewald_energy(positions, charges, n_atoms, cell, 0.3f, 8, energy);
}

FBR_EXPORT fb_status_t fb_pme_auto_forces(const float *positions, const float *charges,
                                int n_atoms, const float *cell,
                                float accuracy, float *forces) {
    (void)accuracy;
    return fb_ewald_forces(positions, charges, n_atoms, cell, 0.3f, 8, forces);
}

/* ---- Coulomb direct: no cutoff (full all-pairs sum) ---- */

FBR_EXPORT fb_status_t fb_coulomb_direct_energy(const float *positions,
                                      const float *charges, int n_atoms,
                                      float *energy) {
    if (!positions || !charges || !energy || n_atoms <= 0) return FB_STATUS_INVALID_ARG;
    double E = 0.0, kc_E = 0.0;
    for (int i = 0; i < n_atoms; i++)
        for (int j = i+1; j < n_atoms; j++) {
            float dx=positions[j*3+0]-positions[i*3+0];
            float dy=positions[j*3+1]-positions[i*3+1];
            float dz=positions[j*3+2]-positions[i*3+2];
            double r = sqrt((double)(dx*dx+dy*dy+dz*dz));
            if (r < 1e-12) continue;
            KAHAN_STEP(E, kc_E, (double)(charges[i]*charges[j]) / r);
        }
    *energy = (float)E;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_coulomb_direct_forces(const float *positions,
                                      const float *charges, int n_atoms,
                                      float *forces) {
    if (!positions || !charges || !forces || n_atoms <= 0) return FB_STATUS_INVALID_ARG;
    memset(forces, 0, (size_t)(n_atoms*3) * sizeof(float));
    for (int i = 0; i < n_atoms; i++) {
        for (int j = i+1; j < n_atoms; j++) {
            float dx=positions[j*3+0]-positions[i*3+0];
            float dy=positions[j*3+1]-positions[i*3+1];
            float dz=positions[j*3+2]-positions[i*3+2];
            double r2 = dx*dx+dy*dy+dz*dz;
            double r3 = sqrt(r2)*r2;
            if (r3 < 1e-30) continue;
            float F = (float)((double)(charges[i]*charges[j]) / r3);
            forces[i*3+0] -= F*dx; forces[i*3+1] -= F*dy; forces[i*3+2] -= F*dz;
            forces[j*3+0] += F*dx; forces[j*3+1] += F*dy; forces[j*3+2] += F*dz;
        }
    }
    return FB_STATUS_SUCCESS;
}
