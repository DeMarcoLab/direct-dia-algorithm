// Minimal test harness (no third-party dependency).
#pragma once
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

namespace check {
struct Test { std::string name; std::function<void()> fn; };
inline std::vector<Test>& registry() { static std::vector<Test> r; return r; }
inline int& failures() { static int f = 0; return f; }
struct Reg { Reg(const char* n, std::function<void()> f) { registry().push_back({n, std::move(f)}); } };
}  // namespace check

#define CHECK_CAT2(a, b) a##b
#define CHECK_CAT(a, b) CHECK_CAT2(a, b)
#define TEST(name)                                                      \
  static void name();                                                   \
  static check::Reg CHECK_CAT(reg_, name)(#name, name);                 \
  static void name()
#define CHECK(cond)                                                                       \
  do {                                                                                    \
    if (!(cond)) {                                                                        \
      std::cerr << "  FAIL " << __FILE__ << ":" << __LINE__ << ": " #cond "\n";            \
      ++check::failures();                                                                \
    }                                                                                     \
  } while (0)
#define CHECK_NEAR(a, b, tol)                                                             \
  do {                                                                                    \
    const double va_ = (a), vb_ = (b);                                                    \
    if (!(std::abs(va_ - vb_) <= (tol))) {                                                \
      std::cerr << "  FAIL " << __FILE__ << ":" << __LINE__ << ": " #a " = " << va_        \
                << ", expected " << vb_ << " +- " << (tol) << "\n";                       \
      ++check::failures();                                                                \
    }                                                                                     \
  } while (0)
