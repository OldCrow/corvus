// Compiles the op facade with a planted Highway in the include search order
// (#140; the hwy_headers_* targets in tests/CMakeLists.txt). The check is
// src/ops-inl.h's #error, at compile time, so running it proves nothing more.
#include "src/ops-inl.h"

int main() { return 0; }
