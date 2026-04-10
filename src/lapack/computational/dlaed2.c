/* dlaed2 - Merge eigenvalues and deflate secular equation */
#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static void fb_dlaed2_swap_int(int *a, int *b) {
    int tmp = *a;
    *a = *b;
    *b = tmp;
}

static void fb_dlaed2_rotate_columns(int n, double *q, int ldq, int first, int second, double c, double s) {
    for (int row = 0; row < n; ++row) {
        double left = q[row + (first * ldq)];
        double right = q[row + (second * ldq)];
        q[row + (first * ldq)] = (c * left) - (s * right);
        q[row + (second * ldq)] = (s * left) + (c * right);
    }
}

LAPACK_KERNEL FBR_EXPORT void dlaed2_(int *k, int *n, int *n1, double *d, double *q, int *ldq, int *indxq, double *rho,
                                      double *z, double *dlamda, double *w, double *q2, int *indx, int *indxc,
                                      int *indxp, int *coltyp, int *info) {
    const int n_value = *n;
    const int n1_value = *n1;
    const int n2_value = n_value - n1_value;
    const int ldq_value = *ldq;
    const double eps = 2.2204460492503131e-16;
    const double one_over_sqrt_two = 0.7071067811865475244;
    int *order = NULL;
    int *deflated = NULL;
    int *packed_order = NULL;
    int *ctot = NULL;
    double *q_copy = NULL;

    *info = 0;
    if (n_value < 0) {
        *info = -2;
        return;
    }
    if (((n_value > 1 ? 1 : 0) > n1_value) || ((n_value / 2) < n1_value)) {
        *info = -3;
        return;
    }
    if (ldq_value < (n_value > 1 ? n_value : 1)) {
        *info = -6;
        return;
    }
    if (n_value == 0) {
        *k = 0;
        return;
    }

    order = (int *)malloc(sizeof(int) * (size_t)n_value);
    deflated = (int *)malloc(sizeof(int) * (size_t)n_value);
    packed_order = (int *)malloc(sizeof(int) * (size_t)n_value);
    ctot = (int *)malloc(sizeof(int) * 4U);
    if (order == NULL || deflated == NULL || packed_order == NULL || ctot == NULL) {
        free(order);
        free(deflated);
        free(packed_order);
        free(ctot);
        *info = -100;
        return;
    }

    if (*rho < 0.0) {
        for (int i = n1_value; i < n_value; ++i) {
            z[i] = -z[i];
        }
    }

    for (int i = 0; i < n_value; ++i) {
        z[i] *= one_over_sqrt_two;
    }
    *rho = fabs(2.0 * (*rho));

    for (int i = 0; i < n_value; ++i) {
        int index = indxq[i];
        if (i >= n1_value) {
            index += n1_value;
            indxq[i] = index;
        }
        order[i] = index - 1;
    }

    for (int i = 0; i < n_value - 1; ++i) {
        for (int j = i + 1; j < n_value; ++j) {
            if (d[order[j]] < d[order[i]]) {
                fb_dlaed2_swap_int(&order[i], &order[j]);
            }
        }
    }

    double max_abs_d = 0.0;
    double max_abs_z = 0.0;
    for (int i = 0; i < n_value; ++i) {
        double d_abs = fabs(d[i]);
        double z_abs = fabs(z[i]);
        if (d_abs > max_abs_d) {
            max_abs_d = d_abs;
        }
        if (z_abs > max_abs_z) {
            max_abs_z = z_abs;
        }
    }
    const double tol = 8.0 * eps * ((max_abs_d > max_abs_z) ? max_abs_d : max_abs_z);

    if ((*rho * max_abs_z) <= tol) {
        q_copy = (double *)malloc(sizeof(double) * (size_t)ldq_value * (size_t)n_value);
        if (q_copy == NULL) {
            free(order);
            free(deflated);
            free(packed_order);
            free(ctot);
            *info = -100;
            return;
        }

        for (int col = 0; col < n_value; ++col) {
            for (int row = 0; row < ldq_value; ++row) {
                q_copy[row + (col * ldq_value)] = q[row + (col * ldq_value)];
            }
        }

        *k = 0;
        for (int i = 0; i < n_value; ++i) {
            int source = order[i];
            dlamda[i] = d[source];
            indx[i] = source + 1;
            indxc[i] = i + 1;
            indxp[i] = i + 1;
            for (int row = 0; row < n_value; ++row) {
                q[row + (i * ldq_value)] = q_copy[row + (source * ldq_value)];
            }
        }
        for (int i = 0; i < n_value; ++i) {
            d[i] = dlamda[i];
        }
        coltyp[0] = 0;
        coltyp[1] = 0;
        coltyp[2] = 0;
        coltyp[3] = n_value;
        free(order);
        free(deflated);
        free(packed_order);
        free(ctot);
        free(q_copy);
        return;
    }

    for (int i = 0; i < n_value; ++i) {
        coltyp[i] = (i < n1_value) ? 1 : 3;
    }

    int nondeflated_count = 0;
    int deflated_count = 0;
    int pending = -1;
    for (int sorted_pos = 0; sorted_pos < n_value; ++sorted_pos) {
        int current = order[sorted_pos];
        if ((*rho * fabs(z[current])) <= tol) {
            coltyp[current] = 4;
            deflated[deflated_count++] = current;
            continue;
        }

        if (pending < 0) {
            pending = current;
            continue;
        }

        double s_value = z[pending];
        double c_value = z[current];
        double tau = hypot(c_value, s_value);
        c_value /= tau;
        s_value = -s_value / tau;

        if (fabs((d[current] - d[pending]) * c_value * s_value) <= tol) {
            z[current] = tau;
            z[pending] = 0.0;
            if (coltyp[current] != coltyp[pending]) {
                coltyp[current] = 2;
            }
            coltyp[pending] = 4;
            fb_dlaed2_rotate_columns(n_value, q, ldq_value, pending, current, c_value, s_value);

            double merged = (d[pending] * c_value * c_value) + (d[current] * s_value * s_value);
            d[current] = (d[pending] * s_value * s_value) + (d[current] * c_value * c_value);
            d[pending] = merged;
            deflated[deflated_count++] = pending;
            pending = current;
        } else {
            dlamda[nondeflated_count] = d[pending];
            w[nondeflated_count] = z[pending];
            indxp[nondeflated_count] = pending + 1;
            packed_order[nondeflated_count] = pending;
            ++nondeflated_count;
            pending = current;
        }
    }

    if (pending >= 0) {
        dlamda[nondeflated_count] = d[pending];
        w[nondeflated_count] = z[pending];
        indxp[nondeflated_count] = pending + 1;
        packed_order[nondeflated_count] = pending;
        ++nondeflated_count;
    }

    for (int i = 0; i < deflated_count; ++i) {
        indxp[nondeflated_count + i] = deflated[i] + 1;
        packed_order[nondeflated_count + i] = deflated[i];
    }

    for (int i = 0; i < 4; ++i) {
        ctot[i] = 0;
    }
    for (int i = 0; i < n_value; ++i) {
        ctot[coltyp[i] - 1] += 1;
    }

    int positions[4];
    positions[0] = 0;
    positions[1] = ctot[0];
    positions[2] = ctot[0] + ctot[1];
    positions[3] = ctot[0] + ctot[1] + ctot[2];
    for (int i = 0; i < n_value; ++i) {
        int source = packed_order[i];
        int type = coltyp[source] - 1;
        int destination = positions[type]++;
        indx[destination] = source + 1;
        indxc[destination] = i + 1;
    }

    int iq1 = 0;
    int iq2_index = (ctot[0] + ctot[1]) * n1_value;
    for (int group_index = 0; group_index < n_value; ++group_index) {
        int source = indx[group_index] - 1;
        if (coltyp[source] == 1) {
            for (int row = 0; row < n1_value; ++row) {
                q2[iq1 + row] = q[row + (source * ldq_value)];
            }
            iq1 += n1_value;
        } else if (coltyp[source] == 2) {
            for (int row = 0; row < n1_value; ++row) {
                q2[iq1 + row] = q[row + (source * ldq_value)];
            }
            for (int row = 0; row < n2_value; ++row) {
                q2[iq2_index + row] = q[(n1_value + row) + (source * ldq_value)];
            }
            iq1 += n1_value;
            iq2_index += n2_value;
        } else if (coltyp[source] == 3) {
            for (int row = 0; row < n2_value; ++row) {
                q2[iq2_index + row] = q[(n1_value + row) + (source * ldq_value)];
            }
            iq2_index += n2_value;
        }
    }

    *k = nondeflated_count;
    if (*k < n_value) {
        for (int trailing = 0; trailing < deflated_count; ++trailing) {
            int source = packed_order[*k + trailing];
            for (int row = 0; row < n_value; ++row) {
                q[row + ((*k + trailing) * ldq_value)] = q[row + (source * ldq_value)];
            }
            d[*k + trailing] = d[source];
        }
    }

    coltyp[0] = ctot[0];
    coltyp[1] = ctot[1];
    coltyp[2] = ctot[2];
    coltyp[3] = ctot[3];

    free(order);
    free(deflated);
    free(packed_order);
    free(ctot);
}
