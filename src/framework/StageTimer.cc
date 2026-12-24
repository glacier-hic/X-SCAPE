/*******************************************************************************
 * StageTimer: see StageTimer.h.
 ******************************************************************************/
#include "StageTimer.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace Jetscape {

namespace {

struct Registry {
  std::mutex mutex;
  std::map<std::string, std::pair<double, long>> rows;
  bool on = false;
  Registry() {
    const char *e = std::getenv("XSCAPE_STAGE_TIMERS");
    on = e != nullptr && e[0] == '1';
  }
  ~Registry() {
    if (!on || rows.empty())
      return;
    std::vector<std::pair<std::string, std::pair<double, long>>> v(rows.begin(),
                                                                   rows.end());
    std::sort(v.begin(), v.end(), [](const auto &a, const auto &b) {
      return a.second.first > b.second.first;
    });
    fprintf(stderr, "[XSCAPE-STAGE-TIMERS] %-44s %10s %8s %10s\n", "stage",
            "total s", "calls", "ms/call");
    for (const auto &r : v)
      fprintf(stderr, "[XSCAPE-STAGE-TIMERS] %-44s %10.3f %8ld %10.2f\n",
              r.first.c_str(), r.second.first, r.second.second,
              1e3 * r.second.first / std::max(1L, r.second.second));
  }
};

Registry &registry() {
  static Registry r;
  return r;
}

}  // namespace

bool stage_timers_on() { return registry().on; }

void stage_time_add(const char *label, double seconds) {
  Registry &r = registry();
  if (!r.on)
    return;
  std::lock_guard<std::mutex> lock(r.mutex);
  auto &row = r.rows[label];
  row.first += seconds;
  row.second += 1;
}

}  // namespace Jetscape
