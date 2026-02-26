/* DTPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtpcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtpcon: no-underscore C alias for Fortran-convention dtpcon_ */
void dtpcon(int *info) {
    dtpcon_(info);
}
