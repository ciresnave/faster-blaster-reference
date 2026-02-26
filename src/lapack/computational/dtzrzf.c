/* DTZRZF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtzrzf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtzrzf: no-underscore C alias for Fortran-convention dtzrzf_ */
void dtzrzf(int *info) {
    dtzrzf_(info);
}
