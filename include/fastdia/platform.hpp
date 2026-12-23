#pragma once
// Small operating-system helpers kept out of the engine files (windows.h defines many macros).
#include <cstddef>
#include <string>
#include <vector>

namespace fastdia {

// Folder that holds the running fastdia binary, without a trailing slash ("" if it cannot be found).
// The release packages (docs/install.md) put the AlphaPeptDeep model file relative to it.
std::string executable_dir();

// Whether path is an existing file. On Windows, path may be UTF-8 (executable_dir) or in the system code page
// (command-line arguments).
bool is_file(const std::string& path);

// A program started with its standard output connected to this process (binary); standard error is shared.
class ChildProcess {
 public:
  explicit ChildProcess(const std::vector<std::string>& argv);  // argv[0]: the program's path. Throws if it cannot start.
  ~ChildProcess();                                              // closes the pipe and waits for the program to end
  ChildProcess(const ChildProcess&) = delete;
  ChildProcess& operator=(const ChildProcess&) = delete;

  bool read(void* buffer, size_t n);  // fills n bytes; false if the output ends first
  int wait();                         // closes the pipe, waits, returns the exit code (-1: killed)

 private:
#if defined(_WIN32)
  void* process_ = nullptr;
  void* out_ = nullptr;
#else
  int pid_ = -1;
  int out_ = -1;
#endif
  int code_ = -1;
};

}  // namespace fastdia
