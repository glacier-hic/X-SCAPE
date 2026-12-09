#ifndef GLACIER_LOGO_H
#define GLACIER_LOGO_H

namespace GLACIER_LOGO {

//! Prints the banner, colored only if stdout is a terminal and NO_COLOR is unset
void display_logo();

//! Prints the banner with colors forced on (true) or off (false)
void display_logo(bool color);

}  // namespace GLACIER_LOGO

#endif  // GLACIER_LOGO_H
