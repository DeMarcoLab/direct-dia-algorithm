#pragma once
// Small operating-system helpers kept out of the engine files (windows.h defines many macros).
#include <string>

namespace fastdia {

// Folder that holds the running fastdia binary, without a trailing slash ("" if it cannot be found).
// The release packages (docs/install.md) put the AlphaPeptDeep model file relative to it.
std::string executable_dir();

}  // namespace fastdia
