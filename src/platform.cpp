#include "fastdia/platform.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cerrno>
#include <cstdint>
#include <cstring>
#if defined(__APPLE__)
#include <mach-o/dyld.h>
#endif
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

#if defined(_WIN32)

namespace {

// UTF-8 if the text is valid UTF-8, otherwise the system code page (what main()'s arguments use).
std::wstring widen(const std::string& s) {
  if (s.empty()) return std::wstring();
  UINT cp = CP_UTF8;
  DWORD flags = MB_ERR_INVALID_CHARS;
  int n = MultiByteToWideChar(cp, flags, s.data(), static_cast<int>(s.size()), nullptr, 0);
  if (n <= 0) {
    cp = CP_ACP;
    flags = 0;
    n = MultiByteToWideChar(cp, flags, s.data(), static_cast<int>(s.size()), nullptr, 0);
  }
  std::wstring w(static_cast<size_t>(std::max(n, 0)), L'\0');
  if (n > 0) MultiByteToWideChar(cp, flags, s.data(), static_cast<int>(s.size()), &w[0], n);
  return w;
}

// Quotes one argument so that the started program sees it unchanged (the rules of CommandLineToArgvW).
std::wstring quoted(const std::wstring& a) {
  std::wstring q = L"\"";
  size_t slashes = 0;
  for (const wchar_t c : a) {
    if (c == L'\\') { ++slashes; continue; }
    q.append(c == L'"' ? 2 * slashes + 1 : slashes, L'\\');
    slashes = 0;
    q += c;
  }
  q.append(2 * slashes, L'\\');
  return q + L"\"";
}

}  // namespace

bool is_file(const std::string& path) {
  const DWORD a = GetFileAttributesW(widen(path).c_str());
  return a != INVALID_FILE_ATTRIBUTES && !(a & FILE_ATTRIBUTE_DIRECTORY);
}

ChildProcess::ChildProcess(const std::vector<std::string>& argv) {
  SECURITY_ATTRIBUTES sa = {sizeof(SECURITY_ATTRIBUTES), nullptr, TRUE};
  HANDLE r = nullptr, w = nullptr;
  if (!CreatePipe(&r, &w, &sa, 1 << 20)) throw std::runtime_error("cannot create a pipe");
  SetHandleInformation(r, HANDLE_FLAG_INHERIT, 0);
  std::wstring cmd;
  for (const auto& a : argv) cmd += (cmd.empty() ? L"" : L" ") + quoted(widen(a));
  STARTUPINFOW si = {};
  si.cb = sizeof si;
  si.dwFlags = STARTF_USESTDHANDLES;
  si.hStdInput = GetStdHandle(STD_INPUT_HANDLE);
  si.hStdOutput = w;
  si.hStdError = GetStdHandle(STD_ERROR_HANDLE);
  PROCESS_INFORMATION pi = {};
  const BOOL ok = CreateProcessW(widen(argv[0]).c_str(), &cmd[0], nullptr, nullptr, TRUE, 0, nullptr, nullptr, &si, &pi);
  CloseHandle(w);
  if (!ok) {
    CloseHandle(r);
    throw std::runtime_error("cannot start " + argv[0]);
  }
  CloseHandle(pi.hThread);
  process_ = pi.hProcess;
  out_ = r;
}

bool ChildProcess::read(void* buffer, size_t n) {
  char* p = static_cast<char*>(buffer);
  while (n > 0) {
    DWORD got = 0;
    const DWORD want = static_cast<DWORD>(std::min<size_t>(n, 1u << 30));
    if (!ReadFile(out_, p, want, &got, nullptr) || got == 0) return false;
    p += got;
    n -= got;
  }
  return true;
}

int ChildProcess::wait() {
  if (out_) CloseHandle(out_);
  out_ = nullptr;
  if (process_) {
    WaitForSingleObject(process_, INFINITE);
    DWORD code = 0;
    code_ = GetExitCodeProcess(process_, &code) ? static_cast<int>(code) : -1;
    CloseHandle(process_);
    process_ = nullptr;
  }
  return code_;
}

#else

bool is_file(const std::string& path) {
  struct stat st;
  return stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode);
}

ChildProcess::ChildProcess(const std::vector<std::string>& argv) {
  std::vector<char*> args;  // built before fork: only async-signal-safe calls are allowed after it
  for (const auto& a : argv) args.push_back(const_cast<char*>(a.c_str()));
  args.push_back(nullptr);
  int out[2], err[2];  // err: tells this process why exec failed (closed by a successful exec)
  if (pipe(out) != 0) throw std::runtime_error("cannot create a pipe");
  if (pipe(err) != 0) {
    close(out[0]);
    close(out[1]);
    throw std::runtime_error("cannot create a pipe");
  }
  for (const int fd : {out[0], out[1], err[0], err[1]}) fcntl(fd, F_SETFD, FD_CLOEXEC);
  pid_ = static_cast<int>(fork());
  if (pid_ == 0) {
    dup2(out[1], STDOUT_FILENO);
    execv(args[0], args.data());
    const int e = errno;
    const ssize_t ignored = write(err[1], &e, sizeof e);
    static_cast<void>(ignored);
    _exit(127);
  }
  int failed = pid_ < 0 ? errno : 0;
  close(out[1]);
  close(err[1]);
  out_ = out[0];
  if (pid_ > 0) {
    ssize_t n;
    do n = ::read(err[0], &failed, sizeof failed);
    while (n < 0 && errno == EINTR);
    if (n != static_cast<ssize_t>(sizeof failed)) failed = 0;
  }
  close(err[0]);
  if (failed != 0) {
    wait();
    throw std::runtime_error("cannot start " + argv[0] + ": " + std::strerror(failed));
  }
}

bool ChildProcess::read(void* buffer, size_t n) {
  char* p = static_cast<char*>(buffer);
  while (n > 0) {
    const ssize_t got = ::read(out_, p, std::min<size_t>(n, size_t{1} << 30));
    if (got < 0 && errno == EINTR) continue;
    if (got <= 0) return false;
    p += got;
    n -= static_cast<size_t>(got);
  }
  return true;
}

int ChildProcess::wait() {
  if (out_ >= 0) close(out_);
  out_ = -1;
  if (pid_ > 0) {
    int status = 0;
    pid_t r;
    do r = waitpid(pid_, &status, 0);
    while (r < 0 && errno == EINTR);
    code_ = r > 0 && WIFEXITED(status) ? WEXITSTATUS(status) : -1;
    pid_ = -1;
  }
  return code_;
}

#endif

ChildProcess::~ChildProcess() { wait(); }

}  // namespace fastdia
