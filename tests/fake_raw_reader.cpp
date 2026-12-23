// Test stand-in for fastdia-raw: fake_raw_reader [--full] --threads N FILE.raw copies FILE to standard output, so a test can
// put any stream (complete, cut short) in a ".raw" file. A file starting with "fail" makes it exit with code 3.
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>

#if defined(_WIN32)
#include <fcntl.h>
#include <io.h>
#endif

int main(int argc, char** argv) {
  const int at = argc > 1 && std::string(argv[1]) == "--full" ? 2 : 1;
  if (argc != at + 3 || std::string(argv[at]) != "--threads") return 2;
#if defined(_WIN32)
  _setmode(_fileno(stdout), _O_BINARY);
#endif
  std::ifstream f(argv[at + 2], std::ios::binary);
  const std::string data((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
  if (data.compare(0, 4, "fail") == 0) return 3;
  return std::fwrite(data.data(), 1, data.size(), stdout) == data.size() ? 0 : 1;
}
