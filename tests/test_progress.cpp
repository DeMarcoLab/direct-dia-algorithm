#include "check.hpp"
#include "fastdia/progress.hpp"

using namespace fastdia;

TEST(progress_numbers_and_durations) {
  CHECK(progress::count(0) == "0");
  CHECK(progress::count(999) == "999");
  CHECK(progress::count(1000) == "1,000");
  CHECK(progress::count(2771627) == "2,771,627");
  CHECK(progress::clock(0) == "0:00");
  CHECK(progress::clock(65.9) == "1:05");
  CHECK(progress::clock(3725) == "1:02:05");
  CHECK(progress::duration(45) == "45 s");
  CHECK(progress::duration(59.6) == "1 min");
  CHECK(progress::duration(12 * 60) == "12 min");
  CHECK(progress::duration(3 * 3600 + 20 * 60) == "3 h 20 min");
}
