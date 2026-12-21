#include "fastdia/platform.hpp"

#include <vector>

#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#elif defined(__APPLE__)
#include <mach-o/dyld.h>

#include <cstdint>
#elif defined(__linux__)
#include <unistd.h>
#endif

namespace fastdia {

std::string executable_dir() {
  std::string path;
#if defined(_WIN32)
  std::vector<wchar_t> buf(32768, 0);
  const DWORD n = GetModuleFileNameW(nullptr, buf.data(), static_cast<DWORD>(buf.size()));
  if (n > 0 && n < buf.size()) {
    const int len = WideCharToMultiByte(CP_UTF8, 0, buf.data(), static_cast<int>(n), nullptr, 0, nullptr, nullptr);
    if (len > 0) {
      path.resize(static_cast<size_t>(len));
      WideCharToMultiByte(CP_UTF8, 0, buf.data(), static_cast<int>(n), &path[0], len, nullptr, nullptr);
    }
  }
#elif defined(__APPLE__)
  uint32_t size = 0;
  _NSGetExecutablePath(nullptr, &size);
  std::vector<char> buf(size + 1, 0);
  if (_NSGetExecutablePath(buf.data(), &size) == 0) path = buf.data();
#elif defined(__linux__)
  std::vector<char> buf(4096, 0);
  const ssize_t n = readlink("/proc/self/exe", buf.data(), buf.size() - 1);
  if (n > 0) path.assign(buf.data(), static_cast<size_t>(n));
#endif
  const size_t slash = path.find_last_of("/\\");
  return slash == std::string::npos ? std::string() : path.substr(0, slash);
}

}  // namespace fastdia
