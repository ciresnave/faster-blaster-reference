/* CTZRZF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctzrzf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctzrzf: no-underscore C alias for Fortran-convention ctzrzf_ */
void ctzrzf(int *info) {
    ctzrzf_(info);
}
