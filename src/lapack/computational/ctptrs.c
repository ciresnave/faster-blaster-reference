/* CTPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctptrs: no-underscore C alias for Fortran-convention ctptrs_ */
void ctptrs(int *info) {
    ctptrs_(info);
}
