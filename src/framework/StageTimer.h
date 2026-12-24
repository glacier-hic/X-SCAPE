/*******************************************************************************
 * StageTimer: seconds and calls per label of the stages around the hydro and
 * the particlization (surface hand-over, sampling), for the framework, the
 * modules and the Python bindings alike.
 *
 *   XSCAPE_STAGE_TIMERS=1   print the table on stderr when the process ends
 *
 * Off (the default) a StageTimer costs one test of a cached flag.
 ******************************************************************************/
#ifndef STAGETIMER_H
#define STAGETIMER_H

#include <chrono>

namespace Jetscape {

//! Whether XSCAPE_STAGE_TIMERS=1 is set (read once).
bool stage_timers_on();
//! Add `seconds` and one call to `label` (a string literal).
void stage_time_add(const char *label, double seconds);

//! Times its scope into `label`.
class StageTimer {
 public:
  explicit StageTimer(const char *label)
      : label_(label), on_(stage_timers_on()) {
    if (on_)
      t0_ = std::chrono::steady_clock::now();
  }
  ~StageTimer() {
    if (on_)
      stage_time_add(label_, std::chrono::duration<double>(
                                 std::chrono::steady_clock::now() - t0_)
                                 .count());
  }
  StageTimer(const StageTimer &) = delete;
  StageTimer &operator=(const StageTimer &) = delete;

 private:
  const char *label_;
  bool on_;
  std::chrono::steady_clock::time_point t0_;
};

}  // namespace Jetscape

#endif  // STAGETIMER_H
