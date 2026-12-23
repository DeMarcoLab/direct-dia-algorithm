#include "fastdia/progress.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>

namespace fastdia {
namespace progress {
namespace {

using Clock = std::chrono::steady_clock;
constexpr int64_t kFirstMs = 3000;  // the first estimate comes early

struct State {
  bool on = false;
  int64_t interval_ms = 30000;
  double done = -1, left_s = -1;  // of the whole job, for stage lines
  std::string context, text, unit;
  int64_t total = 0;
  double work = 0, from = 0, to = 1;
  Clock::time_point t0;
  std::atomic<int64_t> items{0}, work_done{0}, next_ms{0};  // work_done in 1/1000 units
};

State& st() {
  static State s;
  return s;
}

void print(const std::string& body) {
  const std::string line = "progress: " + body + "\n";
  std::fputs(line.c_str(), stderr);  // one call, so lines from the program do not mix
  std::fflush(stderr);
}

std::string with_context(const std::string& text) {
  return st().context.empty() ? text : st().context + ": " + text;
}

}  // namespace

std::string count(int64_t n) {
  std::string s = std::to_string(n);
  for (int i = static_cast<int>(s.size()) - 3; i > (n < 0 ? 1 : 0); i -= 3) s.insert(static_cast<size_t>(i), ",");
  return s;
}

std::string duration(double seconds) {
  const int64_t s = static_cast<int64_t>(std::max(0.0, seconds) + 0.5);
  if (s < 60) return std::to_string(s) + " s";
  const int64_t m = (s + 30) / 60;
  if (m < 60) return std::to_string(m) + " min";
  return std::to_string(m / 60) + " h " + std::to_string(m % 60) + " min";
}

void enable(double interval_s) {
  st().on = interval_s > 0;
  st().interval_ms = static_cast<int64_t>(interval_s * 1000);
}

void context(const std::string& text, double done, double left_s) {
  st().context = text;
  st().done = done;
  st().left_s = left_s;
}

void stage(const std::string& text) {
  const State& s = st();
  if (!s.on) return;
  char pct[32] = "";
  if (s.done >= 0) std::snprintf(pct, sizeof pct, "[%.1f%%] ", 100 * s.done);
  print(pct + with_context(text) + (s.left_s >= 0 ? ", about " + duration(s.left_s) + " left" : std::string()));
}

void start(const std::string& text, const std::string& unit, int64_t total, double work, double from, double to) {
  State& s = st();
  if (!s.on) return;
  s.text = text; s.unit = unit; s.total = total; s.work = work; s.from = from; s.to = to;
  s.t0 = Clock::now();
  s.items = 0; s.work_done = 0; s.next_ms = std::min(kFirstMs, s.interval_ms);
  char pct[32];
  std::snprintf(pct, sizeof pct, "[%.1f%%] ", 100 * from);
  print(pct + with_context(text) + ": " + count(total) + " " + unit);
}

void add(int64_t items, double work) {
  State& s = st();
  if (!s.on) return;
  const int64_t n = s.items.fetch_add(items) + items;
  const double w = static_cast<double>(s.work_done.fetch_add(static_cast<int64_t>(work * 1000))) / 1000 + work;
  const double sec = std::chrono::duration<double>(Clock::now() - s.t0).count();
  int64_t due = s.next_ms.load();
  const int64_t now = static_cast<int64_t>(sec * 1000);
  if (now < due || !s.next_ms.compare_exchange_strong(due, now + s.interval_ms)) return;  // one thread prints
  const double f = s.work > 0 ? std::min(1.0, w / s.work) : 0;
  if (f <= 0) return;
  const double span = s.to - s.from, done = s.from + span * f;
  const double left = span > 0 ? sec * (1 - done) / (span * f) : 0;
  char pct[32];
  std::snprintf(pct, sizeof pct, "[%.1f%%] ", 100 * done);
  print(pct + with_context(s.text) + ": " + count(n) + " of " + count(s.total) + " " + s.unit + " (" +
        count(static_cast<int64_t>(n / sec)) + "/s), about " + duration(left) + " left");
}

}  // namespace progress
}  // namespace fastdia
