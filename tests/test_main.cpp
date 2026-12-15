#include <cstring>

#include "check.hpp"

int main(int argc, char** argv) {
  int ran = 0;
  for (auto& t : check::registry()) {
    if (argc > 1 && std::strstr(t.name.c_str(), argv[1]) == nullptr) continue;
    const int before = check::failures();
    std::cerr << "[ RUN  ] " << t.name << "\n";
    try {
      t.fn();
    } catch (const std::exception& e) {
      std::cerr << "  EXCEPTION: " << e.what() << "\n";
      ++check::failures();
    }
    std::cerr << (check::failures() == before ? "[  OK  ] " : "[ FAIL ] ") << t.name << "\n";
    ++ran;
  }
  std::cerr << ran << " tests, " << check::failures() << " failed checks\n";
  return check::failures() == 0 ? 0 : 1;
}
