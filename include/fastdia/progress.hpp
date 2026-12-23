#pragma once
// What a long command prints on stderr: a running log, one line per finished or started step with the time
// since the start ("[0:38] 4,536,924 target precursors generated"), and progress lines for the long steps.
// Progress lines are off unless the command line switches them on.
// One line per update, so tools/diann_library.py and tools/gui.py can read them:
//   progress: [12.3%] predicting spectra, targets: 340,000 of 2,771,627 precursors (1,915/s), about 21 min left
// The percentage is left out where the amount of work is not known. Results never depend on any of this.
#include <cstdint>
#include <sstream>
#include <string>

namespace fastdia {
namespace progress {

// Starts the clock of the running log. FASTDIA_CLOCK_START (seconds since 1970, set by tools/fastdia_run.py and
// tools/gui.py) starts it earlier, so that the programs of one job share a clock.
void start_clock();
// "[12:05] text", or "[1:02:05] text" after an hour.
void log(const std::string& text);
// log() for a line put together with <<: Log() << n << " proteins";
class Log {
 public:
  Log() = default;
  Log(const Log&) = delete;
  Log& operator=(const Log&) = delete;
  ~Log() { log(text_.str()); }
  template <class T>
  Log& operator<<(const T& v) { text_ << v; return *this; }

 private:
  std::ostringstream text_;
};

// Seconds between two updates of a counted step (the first comes sooner); 0 = no progress lines. With `steps`,
// a progress line also marks the start of every step (for the bar of tools/gui.py); the log has those anyway.
void enable(double interval_s, bool steps);

// Prefix of every following line, e.g. "run 3 of 130 (HeLa_03)"; empty = none. With `done` (0-1), stage lines
// also show how much of the whole job is finished, and with left_s >= 0 the time left.
void context(const std::string& text, double done = -1, double left_s = -1);

// A step without a count: a log line at once. `bar`: a shorter text for the progress line.
void stage(const std::string& text, const std::string& bar = "");

// A counted step: `total` items of `unit`, costing `work` in all (any scale; items may cost different amounts).
// The bar covers [from, to] of the whole job (0-1), and the time left is estimated from this step's own speed.
void start(const std::string& text, const std::string& unit, int64_t total, double work, double from = 0, double to = 1);
// Thread-safe; prints at most once per interval.
void add(int64_t items, double work);

// 65 -> "1:05", 3725 -> "1:02:05"
std::string clock(double seconds);
// "45 s", "12 min", "3 h 20 min"
std::string duration(double seconds);
// 2771627 -> "2,771,627"
std::string count(int64_t n);

}  // namespace progress
}  // namespace fastdia
