// GLACIER start-up banner: GPU-accelerated Liquefier And Coupled In-medium Energy-loss Routines
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unistd.h>
#include "glacier_logo.h"

namespace GLACIER_LOGO {

namespace {
const char* const kPlain[] = {
    "                 ╱╲",
    "                ╱░░╲",
    "               ╱░░░░╲",
    "              ╱  ~~  ╲         ╱╲     ╱╲",
    "             ╱  ~~~~  ╲       ╱~~╲   ╱~~╲",
    "            ╱  ~~~~~~  ╲     ╱ ~~ ╲▁╱ ~~ ╲",
    "      ▁▁▁▁▁╱  ~~~~~~~~  ╲▁▁▁╱ ~~~~   ~~~~ ╲▁▁▁▁▁",
    "",
    " ██████╗ ██╗      █████╗  ██████╗██╗███████╗██████╗",
    "██╔════╝ ██║     ██╔══██╗██╔════╝██║██╔════╝██╔══██╗",
    "██║  ███╗██║     ███████║██║     ██║█████╗  ██████╔╝",
    "██║   ██║██║     ██╔══██║██║     ██║██╔══╝  ██╔══██╗",
    "╚██████╔╝███████╗██║  ██║╚██████╗██║███████╗██║  ██║",
    " ╚═════╝ ╚══════╝╚═╝  ╚═╝ ╚═════╝╚═╝╚══════╝╚═╝  ╚═╝",
    "",
    "       GPU-accelerated Liquefier And Coupled",
    "           In-medium Energy-loss Routines"
};

// ASCII only, for a locale that is not UTF-8 or GLACIER_BANNER=ascii: kPlain with /\ _ : #
const char* const kAscii[] = {
    "                 /\\",
    "                /::\\",
    "               /::::\\",
    "              /  ~~  \\         /\\     /\\",
    "             /  ~~~~  \\       /~~\\   /~~\\",
    "            /  ~~~~~~  \\     / ~~ \\_/ ~~ \\",
    "      _____/  ~~~~~~~~  \\___/ ~~~~   ~~~~ \\_____",
    "",
    "   ####   #        ###    ####  #  #####  ####",
    "  #       #       #   #  #      #  #      #   #",
    "  #  ###  #       #####  #      #  ####   ####",
    "  #    #  #       #   #  #      #  #      #  #",
    "   ####   ######  #   #   ####  #  #####  #   #",
    "",
    "       GPU-accelerated Liquefier And Coupled",
    "           In-medium Energy-loss Routines"
};

// 24-bit ANSI colors: white summit, cyan glacier flow, blue rock, gradient letters, grey tagline
const char* const kColored[] = {
    "                 \033[38;2;255;255;255m╱╲\033[0m",
    "                \033[38;2;255;255;255m╱░░╲\033[0m",
    "               \033[38;2;255;255;255m╱░░░░╲\033[0m",
    "              \033[38;2;175;205;235m╱  \033[38;2;110;225;255m~~  \033[38;2;175;205;235m╲         ╱╲     ╱╲\033[0m",
    "             \033[38;2;140;177;220m╱  \033[38;2;110;225;255m~~~~  \033[38;2;140;177;220m╲       ╱\033[38;2;110;225;255m~~\033[38;2;140;177;220m╲   ╱\033[38;2;110;225;255m~~\033[38;2;140;177;220m╲\033[0m",
    "            \033[38;2;105;148;205m╱  \033[38;2;110;225;255m~~~~~~  \033[38;2;105;148;205m╲     ╱ \033[38;2;110;225;255m~~ \033[38;2;105;148;205m╲▁╱ \033[38;2;110;225;255m~~ \033[38;2;105;148;205m╲\033[0m",
    "      \033[38;2;70;120;190m▁▁▁▁▁╱  \033[38;2;110;225;255m~~~~~~~~  \033[38;2;70;120;190m╲▁▁▁╱ \033[38;2;110;225;255m~~~~   ~~~~ \033[38;2;70;120;190m╲▁▁▁▁▁\033[0m",
    "",
    " \033[38;2;90;180;255m██████\033[38;2;55;75;125m╗ \033[38;2;90;180;255m██\033[38;2;55;75;125m╗      \033[38;2;90;180;255m█████\033[38;2;55;75;125m╗  \033[38;2;90;180;255m██████\033[38;2;55;75;125m╗\033[38;2;90;180;255m██\033[38;2;55;75;125m╗\033[38;2;90;180;255m███████\033[38;2;55;75;125m╗\033[38;2;90;180;255m██████\033[38;2;55;75;125m╗\033[0m",
    "\033[38;2;77;161;244m██\033[38;2;55;75;125m╔════╝ \033[38;2;77;161;244m██\033[38;2;55;75;125m║     \033[38;2;77;161;244m██\033[38;2;55;75;125m╔══\033[38;2;77;161;244m██\033[38;2;55;75;125m╗\033[38;2;77;161;244m██\033[38;2;55;75;125m╔════╝\033[38;2;77;161;244m██\033[38;2;55;75;125m║\033[38;2;77;161;244m██\033[38;2;55;75;125m╔════╝\033[38;2;77;161;244m██\033[38;2;55;75;125m╔══\033[38;2;77;161;244m██\033[38;2;55;75;125m╗\033[0m",
    "\033[38;2;64;142;233m██\033[38;2;55;75;125m║  \033[38;2;64;142;233m███\033[38;2;55;75;125m╗\033[38;2;64;142;233m██\033[38;2;55;75;125m║     \033[38;2;64;142;233m███████\033[38;2;55;75;125m║\033[38;2;64;142;233m██\033[38;2;55;75;125m║     \033[38;2;64;142;233m██\033[38;2;55;75;125m║\033[38;2;64;142;233m█████\033[38;2;55;75;125m╗  \033[38;2;64;142;233m██████\033[38;2;55;75;125m╔╝\033[0m",
    "\033[38;2;51;123;222m██\033[38;2;55;75;125m║   \033[38;2;51;123;222m██\033[38;2;55;75;125m║\033[38;2;51;123;222m██\033[38;2;55;75;125m║     \033[38;2;51;123;222m██\033[38;2;55;75;125m╔══\033[38;2;51;123;222m██\033[38;2;55;75;125m║\033[38;2;51;123;222m██\033[38;2;55;75;125m║     \033[38;2;51;123;222m██\033[38;2;55;75;125m║\033[38;2;51;123;222m██\033[38;2;55;75;125m╔══╝  \033[38;2;51;123;222m██\033[38;2;55;75;125m╔══\033[38;2;51;123;222m██\033[38;2;55;75;125m╗\033[0m",
    "\033[38;2;55;75;125m╚\033[38;2;38;104;211m██████\033[38;2;55;75;125m╔╝\033[38;2;38;104;211m███████\033[38;2;55;75;125m╗\033[38;2;38;104;211m██\033[38;2;55;75;125m║  \033[38;2;38;104;211m██\033[38;2;55;75;125m║╚\033[38;2;38;104;211m██████\033[38;2;55;75;125m╗\033[38;2;38;104;211m██\033[38;2;55;75;125m║\033[38;2;38;104;211m███████\033[38;2;55;75;125m╗\033[38;2;38;104;211m██\033[38;2;55;75;125m║  \033[38;2;38;104;211m██\033[38;2;55;75;125m║\033[0m",
    " \033[38;2;55;75;125m╚═════╝ ╚══════╝╚═╝  ╚═╝ ╚═════╝╚═╝╚══════╝╚═╝  ╚═╝\033[0m",
    "",
    "       \033[38;2;190;195;205mGPU-accelerated Liquefier And Coupled\033[0m",
    "           \033[38;2;190;195;205mIn-medium Energy-loss Routines\033[0m"
};

template <std::size_t N>
void print_lines(const char* const (&lines)[N], std::ostream& out) {
    for (const char* line : lines) out << line << "\n";
    out << std::flush;
}

bool contains_utf8(const char* value) {
    std::string v;
    for (const char* c = value; *c; ++c) v += static_cast<char>(std::tolower(static_cast<unsigned char>(*c)));
    return v.find("utf-8") != std::string::npos || v.find("utf8") != std::string::npos;
}
}  // namespace

Style choose_style(const char* banner_env, bool no_color, bool is_tty, bool utf8) {
    const std::string want = banner_env ? banner_env : "";
    if (want == "off") return Style::Off;
    if (want == "ascii") return Style::Ascii;
    if (want == "plain") return Style::Plain;
    if (want == "color") return (no_color || !is_tty) ? Style::Plain : Style::Color;
    if (!utf8) return Style::Ascii;                            // "", "auto" or unknown
    return (no_color || !is_tty) ? Style::Plain : Style::Color;
}

bool locale_is_utf8() {
    for (const char* name : {"LC_ALL", "LC_CTYPE", "LANG"}) {  // POSIX precedence
        const char* value = std::getenv(name);
        if (value && *value) return contains_utf8(value);
    }
    return false;                                               // nothing set: C locale
}

Style style_from_environment() {
    return choose_style(std::getenv("GLACIER_BANNER"),
                        std::getenv("NO_COLOR") != nullptr,     // https://no-color.org
                        isatty(fileno(stdout)) != 0,            // no escape codes in logs
                        locale_is_utf8());
}

void display_logo(Style style, std::ostream& out) {
    switch (style) {
        case Style::Color: print_lines(kColored, out); break;
        case Style::Plain: print_lines(kPlain, out); break;
        case Style::Ascii: print_lines(kAscii, out); break;
        case Style::Off: break;
    }
}

//! Prints the Unicode logo, coloured or plain
void display_logo(bool color) { display_logo(color ? Style::Color : Style::Plain, std::cout); }

//! Prints the GLACIER start-up banner in the style the environment asks for
void display_logo() { display_logo(style_from_environment(), std::cout); }

}  // namespace GLACIER_LOGO
