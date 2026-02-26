/* STZRZF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stzrzf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stzrzf: no-underscore C alias for Fortran-convention stzrzf_ */
void stzrzf(int *info) {
    stzrzf_(info);
}
