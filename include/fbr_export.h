/**
 * @file fbr_export.h
 * @brief DLL export/import visibility macros for faster-blaster-reference.
 *
 * FBR_EXPORT marks functions as part of the public ABI:
 *   - On Windows (SHARED build)  : __declspec(dllexport)
 *   - On Windows (consumer)      : __declspec(dllimport)
 *   - On ELF platforms           : __attribute__((visibility("default")))
 *   - Otherwise                  : (empty)
 *
 * CMake sets -Dfaster_blaster_reference_EXPORTS when compiling the shared
 * library target, which is the standard CMake convention for SHARED libraries.
 */

#ifndef FBR_EXPORT_H
#define FBR_EXPORT_H

#if defined(_WIN32) || defined(__CYGWIN__)
#  if defined(faster_blaster_reference_EXPORTS)
     /* Building the DLL — export symbols */
#    define FBR_EXPORT __declspec(dllexport)
#  elif defined(FBR_STATIC_LIB)
     /* Linking against the static archive — no decoration needed */
#    define FBR_EXPORT
#  else
     /* Importing symbols from the DLL */
#    define FBR_EXPORT __declspec(dllimport)
#  endif
#elif defined(__GNUC__) || defined(__clang__)
   /* ELF shared objects: make sure the symbol lands in the dynamic symbol table */
#  define FBR_EXPORT __attribute__((visibility("default")))
#else
#  define FBR_EXPORT
#endif

#endif /* FBR_EXPORT_H */
