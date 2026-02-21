#include "../include/complex_math_builtins.h"
/* CTEQR - Compute eigenvalues/eigenvectors of a tridiagonal matrix (complex single precision) */
void cteqr_ref(char compz, int n, float *d, float *e, float _Complex *z, int ldz, float _Complex *work, int *info) {
    int i, j, k, m, l, jtot, nmaxit;
    float f, g, h, p, q, r, s, c;
    float anorm, bb, eps, safmin;
    int lend, lendm1, lstart, lsv, ltst;

    *info = 0;
    nmaxit = 30 * n;
    eps = 1.19209e-7f;
    safmin = 1.17550e-38f;

    /* Initialize Z matrix if requested */
    if (compz == 'I' || compz == 'i') {
        for (j = 0; j < n; j++) {
            for (i = 0; i < n; i++) {
                z[i + j * ldz] = (i == j) ? 1.0f : 0.0f;
            }
        }
    }

    /* Compute 1-norm of matrix for convergence testing */
    anorm = 0.0f;
    if (n > 1) {
        for (i = 0; i < n - 1; i++) {
            anorm = fmaxf(anorm, fabsf(d[i]) + fabsf(e[i]));
        }
    }
    anorm = fmaxf(anorm, fabsf(d[n - 1]));
    if (anorm == 0.0f) {
        anorm = 1.0f;
    }

    bb = anorm * eps;
    bb = fmaxf(bb, safmin);

    /* Start QR iteration */
    jtot = 0;

    for (l = 0; l < n; l++) {
        if (l > 0) {
            e[l - 1] = 0.0f;
        }

        lstart = l;
        lend = n;
        ltst = 1;

        while (ltst <= n) {
            if (l >= n - 1) {
                break;
            }

            lendm1 = lend - 1;
            if (lendm1 < lstart + 1) {
                break;
            }

            /* Test for convergence */
            if (fabsf(e[lendm1 - 1]) <= bb) {
                e[lendm1 - 1] = 0.0f;
                break;
            }

            /* Find split point */
            for (m = lendm1 - 1; m >= lstart; m--) {
                if (fabsf(e[m]) <= bb) {
                    break;
                }
            }

            lsv = lstart;
            lstart = m + 1;

            /* Wilkinson shift */
            if (lstart < lendm1) {
                g = d[lendm1 - 1];
                s = d[lendm1 - 2] - g;
                h = d[lendm1 - 1] - g;
                p = (s * h) / (2.0f * e[lendm1 - 2]);
                r = sqrtf(p * p + 1.0f);
                if (p < 0.0f) {
                    r = -r;
                }
                s = p + r;
                h = g - (e[lendm1 - 2] / s);
            } else {
                h = (d[lendm1 - 1] - d[lsv - 1]) / 2.0f;
            }

            /* QR transformation */
            p = d[lsv - 1] - h;
            q = e[lsv - 1];
            r = 0.0f;

            for (i = lsv; i < lendm1; i++) {
                /* Compute Givens rotation */
                f = sqrtf(p * p + q * q);
                if (f > fabsf(safmin)) {
                    c = p / f;
                    s = q / f;
                } else {
                    c = 1.0f;
                    s = 0.0f;
                }

                if (i > lsv) {
                    e[i - 2] = f;
                }

                p = c * d[i] - s * e[i];
                d[i] = c * e[i] + s * d[i];

                if (i < lendm1 - 1) {
                    q = e[i];
                    e[i] = c * q - s * r;
                    r = s * q + c * r;
                }

                /* Apply transformation to Z if requested */
                if (compz != 'N' && compz != 'n') {
                    for (j = 0; j < n; j++) {
                        float _Complex z_ij = z[i + j * ldz];
                        float _Complex z_ip1j = z[i + 1 + j * ldz];
                        float re_z = *(float *)&z_ij;
                        float im_z = *((float *)&z_ij + 1);
                        float re_z1 = *(float *)&z_ip1j;
                        float im_z1 = *((float *)&z_ip1j + 1);

                        float new_re = c * re_z - s * re_z1;
                        float new_im = c * im_z - s * im_z1;
                        float new_re1 = s * re_z + c * re_z1;
                        float new_im1 = s * im_z + c * im_z1;

                        *(float *)&z[i + j * ldz] = new_re;
                        *((float *)&z[i + j * ldz] + 1) = new_im;
                        *(float *)&z[i + 1 + j * ldz] = new_re1;
                        *((float *)&z[i + 1 + j * ldz] + 1) = new_im1;
                    }
                }

                if (i < lendm1 - 1) {
                    p = d[i + 1];
                }
            }

            e[lendm1 - 2] = p;

            jtot++;
            if (jtot > nmaxit) {
                *info = l + 1;
                return;
            }

            break;
        }
    }

    /* Sort eigenvalues in ascending order */
    for (i = 0; i < n - 1; i++) {
        k = i;
        p = d[i];
        for (j = i + 1; j < n; j++) {
            if (d[j] < p) {
                k = j;
                p = d[j];
            }
        }
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            if (compz != 'N' && compz != 'n') {
                for (j = 0; j < n; j++) {
                    float _Complex temp = z[i + j * ldz];
                    z[i + j * ldz] = z[k + j * ldz];
                    z[k + j * ldz] = temp;
                }
            }
        }
    }
}


