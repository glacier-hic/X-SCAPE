/*******************************************************************************
 * GLACIER's start-up logo (glacier_logo.h): the style chosen from GLACIER_BANNER,
 * NO_COLOR, the terminal and the locale, and an ASCII logo without escape codes.
 *
 * Distributed under the GNU General Public License 3.0 (GPLv3 or later).
 * See COPYING for details.
 ******************************************************************************/

#include <cstdlib>
#include <sstream>
#include <string>

#include "glacier_logo.h"
#include "gtest/gtest.h"

using GLACIER_LOGO::Style;
using GLACIER_LOGO::choose_style;

namespace {
std::string logo(Style style) {
  std::ostringstream out;
  GLACIER_LOGO::display_logo(style, out);
  return out.str();
}

bool ascii_only(const std::string& s) {
  for (unsigned char c : s)
    if (c >= 0x80) return false;
  return true;
}

void clear_locale() {
  unsetenv("LC_ALL");
  unsetenv("LC_CTYPE");
  unsetenv("LANG");
}
}  // namespace

TEST(GlacierBanner, StyleByTerminalAndLocale) {
  EXPECT_EQ(choose_style(nullptr, false, true, true), Style::Color);
  EXPECT_EQ(choose_style("auto", false, false, true), Style::Plain);  // log file, pipe
  EXPECT_EQ(choose_style("", true, true, true), Style::Plain);        // NO_COLOR
  EXPECT_EQ(choose_style(nullptr, false, true, false), Style::Ascii);  // LANG=C
  EXPECT_EQ(choose_style("bogus", false, false, false), Style::Ascii);
}

TEST(GlacierBanner, StyleFromGlacierBanner) {
  EXPECT_EQ(choose_style("off", false, true, true), Style::Off);
  EXPECT_EQ(choose_style("ascii", false, true, true), Style::Ascii);
  EXPECT_EQ(choose_style("plain", false, true, false), Style::Plain);
  EXPECT_EQ(choose_style("color", false, true, true), Style::Color);
  EXPECT_EQ(choose_style("color", true, true, true), Style::Plain);   // NO_COLOR wins
  EXPECT_EQ(choose_style("color", false, false, true), Style::Plain);  // no escapes in a pipe
}

TEST(GlacierBanner, LocaleIsUtf8) {
  clear_locale();
  EXPECT_FALSE(GLACIER_LOGO::locale_is_utf8());  // nothing set: the C locale
  setenv("LANG", "en_US.UTF-8", 1);
  EXPECT_TRUE(GLACIER_LOGO::locale_is_utf8());
  setenv("LC_CTYPE", "C.utf8", 1);
  EXPECT_TRUE(GLACIER_LOGO::locale_is_utf8());
  setenv("LC_ALL", "C", 1);  // LC_ALL overrides the others
  EXPECT_FALSE(GLACIER_LOGO::locale_is_utf8());
  setenv("LC_ALL", "", 1);   // empty counts as unset
  EXPECT_TRUE(GLACIER_LOGO::locale_is_utf8());
  clear_locale();
}

TEST(GlacierBanner, AsciiLogoUnderCLocale) {
  // LANG=C, NO_COLOR=1 and stdout not a terminal (ctest captures it): ASCII, no escapes
  clear_locale();
  setenv("LANG", "C", 1);
  setenv("NO_COLOR", "1", 1);
  unsetenv("GLACIER_BANNER");
  const Style style = GLACIER_LOGO::style_from_environment();
  EXPECT_EQ(style, Style::Ascii);
  const std::string text = logo(style);
  EXPECT_TRUE(ascii_only(text));
  EXPECT_EQ(text.find('\033'), std::string::npos);
  EXPECT_NE(text.find("GPU-accelerated Liquefier And Coupled"), std::string::npos);
  unsetenv("NO_COLOR");
  clear_locale();
}

TEST(GlacierBanner, LogoContents) {
  EXPECT_TRUE(logo(Style::Off).empty());
  EXPECT_FALSE(ascii_only(logo(Style::Plain)));
  EXPECT_EQ(logo(Style::Plain).find('\033'), std::string::npos);
  EXPECT_NE(logo(Style::Color).find('\033'), std::string::npos);
  EXPECT_NE(logo(Style::Ascii).find("####"), std::string::npos);
}
