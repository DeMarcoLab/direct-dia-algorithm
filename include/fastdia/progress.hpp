#pragma once
// Progress lines on stderr for the long steps, off unless the command line switches them on.
// One line per update, so tools/diann_library.py and tools/gui.py can read them:
//   progress: [12.3%] predicting spectra, targets: 340,000 of 2,771,627 precursors (1,915/s), about 21 min left
// The percentage is left out where the amount of work is not known. Results never depend on any of this.
#include <cstdint>
#include <string>

namespace fastdia {
namespace progress {

// Seconds between two updates of a counted step (the first comes sooner); 0 = no progress lines.
void enable(double interval_s);

// Prefix of every following line, e.g. "run 3 of 130 (HeLa_03)"; empty = none. With `done` (0-1), stage lines
// also show how much of the whole job is finished, and with left_s >= 0 the time left.
void context(const std::string& text, double done = -1, double left_s = -1);

// A step without a count: printed at once.
void stage(const std::string& text);

// A counted step: `total` items of `unit`, costing `work` in all (any scale; items may cost different amounts).
// The bar covers [from, to] of the whole job (0-1), and the time left is estimated from this step's own speed.
void start(const std::string& text, const std::string& unit, int64_t total, double work, double from = 0, double to = 1);
// Thread-safe; prints at most once per interval.
void add(int64_t items, double work);

// "45 s", "12 min", "3 h 20 min"
std::string duration(double seconds);
// 2771627 -> "2,771,627"
std::string count(int64_t n);

}  // namespace progress
}  // namespace fastdia
