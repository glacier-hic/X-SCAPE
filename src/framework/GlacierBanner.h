/*******************************************************************************
 * GLACIER's start-up banner, in place of X-SCAPE's (ShowXscapeBannerModern in
 * XscapeBanner.h): the GLACIER logo (glacier_logo.h), then what it is based on
 * and how to cite it. Part of GLACIER's X-SCAPE (branch glacier), not of
 * X-SCAPE contrib.
 *
 * Distributed under the GNU General Public License 3.0 (GPLv3 or later).
 * See COPYING for details.
 ******************************************************************************/

#ifndef GLACIER_BANNER_H
#define GLACIER_BANNER_H

#include "JetScapeLogger.h"
#include "Version.h"
#include "glacier_logo.h"

namespace Jetscape {

/// GLACIER's release (glacier's tag vX.Y.Z): set by hand at each GLACIER release.
const std::string GlacierVersion = "1.3.0";

/**
 * @brief Displays the GLACIER banner: the logo, GLACIER's version, the X-SCAPE / JETSCAPE version
 * it is based on, the citation and the license.
 *
 * Like X-SCAPE's banner it is shown only when the logger's info messages are on.
 * The logo is printed directly: coloured on a UTF-8 terminal, plain Unicode in a log
 * file, a pipe or with NO_COLOR, ASCII only when the locale is not UTF-8.
 * GLACIER_BANNER=color|plain|ascii|off chooses it (off: no logo). The lines below it,
 * the version and the citation, go through INFO_NICE and always show.
 */
inline void ShowGlacierBanner() {
  if (!JetScapeLogger::Instance()->GetInfo()) return;
  GLACIER_LOGO::display_logo();
  INFO_NICE;
  INFO_NICE << " GLACIER version = " << GlacierVersion;
  // The glacier branch is X-SCAPE 2.1.1 with the bug fixes and features of the X-SCAPE
  // 3.0 release candidate (contrib) back-ported, as the README says.
  INFO_NICE << " based on X-SCAPE 2.1.1 with the back-ported fixes and features of the X-SCAPE "
            << XscapeVersion << " release candidate (includes JETSCAPE " << JetScapeVersion
            << ") by the JETSCAPE Collaboration, http://jetscape.org";
  INFO_NICE << " GLACIER: https://glacier-hic.github.io/glacier";
  INFO_NICE << " Please cite arXiv:1903.07706 (JETSCAPE) if you use this package for"
               " scientific work.";
  INFO_NICE << " Provided without warranty under the terms of the GNU GPLv3; see COPYING.";
  INFO_NICE;
}

}  // end namespace Jetscape

#endif  // GLACIER_BANNER_H
