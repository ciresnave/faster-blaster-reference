
# build.ninja must be left intact so the shared library can keep its import library.
# Only rules.ninja is patched, and only for executable linker rules.
message(STATUS "ℹ️  build.ninja left unchanged; patch_ninja.py will patch executable linker rules only")
