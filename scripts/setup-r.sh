#!/usr/bin/env bash
# Reproducible R toolchain setup for this project.
#
# Installs R 4.3.3 via asdf, built from source. The recipe below is what it took
# to get R to compile on an Apple-Silicon Mac with Homebrew + an active conda env;
# see CLAUDE.md "Build recipe" for the full backstory.
#
# Prerequisites: asdf (with the `r` plugin), Homebrew. On Linux/CI you likely do
# NOT need most of these env vars — they fix macOS/Homebrew header & curl discovery.
#
# Usage:  ./scripts/setup-r.sh
set -euo pipefail

R_VERSION="4.3.3"   # keep in sync with .tool-versions (plugin name is lowercase `r`)

command -v asdf >/dev/null || { echo "ERROR: asdf not found"; exit 1; }
asdf plugin list 2>/dev/null | grep -qx r || asdf plugin add r

if asdf list r 2>/dev/null | tr -d ' *' | grep -qx "$R_VERSION"; then
  echo "R $R_VERSION already installed via asdf."
else
  if [[ "$(uname -s)" == "Darwin" ]] && command -v brew >/dev/null; then
    echo "macOS: configuring Homebrew curl + build flags for the source build..."
    brew list curl >/dev/null 2>&1 || brew install curl       # conda's curl-config fails R's https test
    CURL_PREFIX="$(brew --prefix curl)"
    export PATH="$CURL_PREFIX/bin:$PATH"                       # prefer Homebrew curl over miniforge's
    export R_EXTRA_CONFIGURE_OPTIONS="--without-x"             # no X11 on macOS; use quartz/cairo
    export CPPFLAGS="-I$CURL_PREFIX/include -I/opt/homebrew/include -I/opt/homebrew/opt/xz/include -I/opt/homebrew/opt/readline/include -I/opt/homebrew/opt/pcre2/include"
    export LDFLAGS="-L$CURL_PREFIX/lib -L/opt/homebrew/lib -L/opt/homebrew/opt/xz/lib -L/opt/homebrew/opt/readline/lib -L/opt/homebrew/opt/pcre2/lib"
    export PKG_CONFIG_PATH="$CURL_PREFIX/lib/pkgconfig:/opt/homebrew/lib/pkgconfig:/opt/homebrew/share/pkgconfig:/opt/homebrew/opt/xz/lib/pkgconfig:/opt/homebrew/opt/libtiff/lib/pkgconfig"
  fi
  echo "Building R $R_VERSION (this takes ~20-40 min from source)..."
  asdf install r "$R_VERSION"
fi

asdf reshim r
echo
echo "R is ready:"; R --version | head -2
echo "Verifying https-capable libcurl inside R..."
Rscript -e 'stopifnot(capabilities("libcurl")); cat("libcurl", libcurlVersion(), "OK\n")'
echo
echo "Next: install R packages with  ./scripts/setup-r-packages.R"
