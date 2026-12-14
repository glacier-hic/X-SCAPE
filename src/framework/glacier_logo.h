#ifndef GLACIER_LOGO_H
#define GLACIER_LOGO_H

#include <iosfwd>

namespace GLACIER_LOGO {

//! How the logo is drawn: coloured or plain Unicode, ASCII only, or not at all
enum class Style { Color, Plain, Ascii, Off };

//! The style for these settings.  banner_env is GLACIER_BANNER (null, "" or "auto": by
//! the terminal; "color", "plain", "ascii", "off"), no_color whether NO_COLOR is set,
//! is_tty whether stdout is a terminal, utf8 whether the locale is UTF-8.  By the
//! terminal: coloured on a UTF-8 terminal without NO_COLOR, plain Unicode in a UTF-8
//! log or pipe, ASCII when the locale is not UTF-8.  "color" still honours NO_COLOR and
//! a pipe; an unknown value counts as "auto".
Style choose_style(const char* banner_env, bool no_color, bool is_tty, bool utf8);

//! Whether the locale is UTF-8: the first set of LC_ALL, LC_CTYPE and LANG names UTF-8
//! (none set: the C locale, not UTF-8)
bool locale_is_utf8();

//! The style from the environment (GLACIER_BANNER, NO_COLOR, the locale) and stdout
Style style_from_environment();

//! Prints the logo in this style to out (Off prints nothing)
void display_logo(Style style, std::ostream& out);

//! Prints the logo to stdout in the style the environment asks for
void display_logo();

//! Prints the Unicode logo with colours forced on (true) or off (false)
void display_logo(bool color);

}  // namespace GLACIER_LOGO

#endif  // GLACIER_LOGO_H
