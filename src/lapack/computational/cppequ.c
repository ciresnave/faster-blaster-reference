/* CPPEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cppequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cppequ: no-underscore C alias for Fortran-convention cppequ_ */
void cppequ(int *info) {
    cppequ_(info);
}
